"""
CanSNPer2 module: A toolkit for SNP-typing using NGS data.
Copyright (C) 2019 David Sundell @ FOI bioinformatics group
"""

import gzip
import sys
from concurrent.futures import ProcessPoolExecutor
import os
import re
import zlib
import shutil
import hashlib
import datetime
import json
from dataclasses import dataclass, field
import tempfile
import logging
import statistics

logger = logging.getLogger(__name__)

## import CanSNPer2 specific modules
from CanSNPer2.modules.Aligners import Aligner, ReadMapper, get_aligner, threads_per_mapping, write_sites_bed
from CanSNPer2.modules.ParsePileup import AUTO, DEFAULT_PLATFORM, read_site_counts, SITE_COUNT_COLUMNS
from CanSNPer2.modules.ReadInput import (
    ReadInputError,
    ReadSample,
    alignment_sample_name,
    input_kind,
    pair_read_files,
    read_samplesheet,
)
from CanSNPer2.modules.ReadPlatform import NO_BASEQ, describe, detect_platform, reads_line_fields
from CanSNPer2.modules.LiftOver import lift
from CanSNPer2.DownloadGenomes import LocalFetcher
from CanSNPer2.modules.LocalReferences import (
    unsettled_splits,
    candidates,
    descend,
    open_canSNPs,
    screen,
    merge_counts,
    states_from_rows,
    node_path,
    LOCAL_FOLDER,
)
from CanSNPer2.modules.ParsePileup import PLATFORMS
import subprocess
from CanSNPer2.modules.NewickTree import NewickTree, database_provenance, provenance_lines, path_details
from CanSNPer2.modules import ResultJSON
from CanSNPer2.modules import LogSetup
from CanSNPer2.modules.DatabaseConnection import CanSNPdbFunctions
from CanSNPer2.modules.ReferenceCheck import (
    check_reference,
    duplicate_names,
    reference_snps,
    listing,
    read_sequences,
)
from CanSNPer2 import __version__


## import standard python libraries for subprocess and multiprocess
from subprocess import Popen, STDOUT
import multiprocessing
from queue import Empty
from time import sleep, time
import signal

# the workers are forked and inherit the parent's memory, which is what the fork start method
# gives. Python 3.14 made forkserver the default on linux, where the worker target has to be
# pickled and "cannot pickle sqlite3.Connection" killed every run, so the context is requested
# explicitly (issue #186). Queues must come from the same context as the processes. The database
# connection is opened inside the worker now, from the path ParseXMFA carries, so no cursor is
# shared between processes (issue #49).
_MP_CTX = multiprocessing.get_context("fork")

"""column header of the per sample SNP tables, both <sample>_snps.txt and
	<sample>_not_called.txt. Sequence is the reference sequence the SNP lies on and Pos the
	1-based position on that sequence, as the database stores them; the last column carries
	the "edge" flag for SNPs that sit near an alignment edge (issue #48)"""
SNP_FILE_COLUMNS = [
    "Name",
    "Reference",
    "Sequence",
    "Pos",
    "QuerySeq",
    "QueryPosition",
    "Ancestral base",
    "Derived base",
    "Target base",
    "Edge flag",
]
"""index of the edge flag in a result row"""
EDGE_COLUMN = SNP_FILE_COLUMNS.index("Edge flag")

"""file that marks a private run directory created by CanSNPer2 below --tmpdir; cleanup()
	only removes a directory it created itself, and the command line uses a marked
	directory as it is so a kept run can be reused with --skip_alignment"""
RUN_MARKER = ".cansnper2_run"


class Error(Exception):
    """docstring for Error"""

    def __init__(self, value):
        self.value = value

    def __str__(self):
        return str(self.value)  ## repr() printed the message in quotes


class AlignmentError(Error):
    """an alignment process failed"""

    pass


"""the name from the time progressiveMauve was the only aligner"""
MauveError = AlignmentError


class CanSNPer2Error(Error):
    """docstring for CanSNPer2Error"""

    pass


SEQUENCE_LINE = re.compile(r"^[ACGTUNRYSWKMBDHVacgtunryswkmbdhv*-]+$")  ## a line of nucleotide sequence


def ensure_directory(path, option):
    """Create the folder when it is missing and check that it can be written to. A path that is a file,
    or a folder without write permission, used to be found only after the alignments were made.
    makedirs with exist_ok is safe when another run creates the same folder at the same time.
    Raises CanSNPer2Error naming the option."""
    if os.path.exists(path) and not os.path.isdir(path):
        raise CanSNPer2Error(
            "{option} {path} is not a directory; give another path".format(option=option, path=path)
        )
    try:
        os.makedirs(path, exist_ok=True)
    except FileExistsError:
        raise CanSNPer2Error(
            "{option} {path} is not a directory; give another path".format(option=option, path=path)
        )
    except OSError as e:
        raise CanSNPer2Error(
            "{option} {path} cannot be created: {error}; give another path".format(
                option=option, path=path, error=e.strerror or e
            )
        )
    if not os.access(path, os.W_OK | os.X_OK):
        raise CanSNPer2Error(
            "{option} {path} is not writable; change its permissions or give another path".format(
                option=option, path=path
            )
        )


def drain_queue(queue, batch=1000):
    """take everything the queue holds right now instead of one item per round: a custom
    database with thousands of SNPs per reference sends tens of thousands of items per
    alignment through these queues, and picking a single item per check let the queue pipes
    fill up until the workers blocked in put() (issue #41)"""
    items = []
    while len(items) < batch:
        try:
            items.append(queue.get_nowait())
        except Empty:
            break
    return items


def competing_line(competing):
    """the "Competing paths:" line of a sample left NA by confirmed paths at the same depth,
    None when there were none (#91)"""
    if not competing:
        return None
    return "Competing paths: " + "; ".join(
        "{node} found/expected: {found}/{expected}".format(**path) for path in competing
    )


## the run, the database and the reader that the workers of --jobs type with; set before the
## workers are forked, so that each worker has its own copy (#100)
_WORKER = None


def _type_in_worker(q):
    """type one query in a worker of --jobs and return the entries of its sample"""
    obj, database, alignment_reader = _WORKER
    before = LogSetup.quiet_warning_count()
    error = None
    try:
        obj.type_query(q, database, alignment_reader)
    except CanSNPer2Error as e:
        error = str(e)
    finally:
        sys.stdout.flush()
        sys.stderr.flush()
    name = obj.sample_name(q)
    return {
        "name": name,
        "state": obj.sample_state(name),
        "error": error,
        "hidden": LogSetup.quiet_warning_count() - before,
    }


def _row_order(row):
    """the sort key of a result row: its reference genome, the sequence of that genome, the
    position on it as a number, and the node. A position that is not a number sorts first; the
    rows of the canSNPs without alignment data carry one, and they are written after the table"""
    position = row[3] if len(row) > 3 else ""
    return (
        row[1],
        row[2],
        0 if not str(position).isdigit() else 1,
        int(position) if str(position).isdigit() else 0,
        row[0],
    )


def sort_site_rows(rows):
    """The result rows in a fixed order, by reference genome, sequence, position and node.

    The rows arrive from one worker process per alignment, in the order the workers happen to
    report them, which follows how the machine is loaded: two runs of the same input wrote the
    rows of <sample>_not_called.txt, the derived_cansnps of the sample JSON and the data of
    summary.html in different orders, and were not comparable byte for byte (#126). The set of
    canSNPs, the call and every site state were the same."""
    return sorted(rows, key=_row_order)


def _is_cram(path):
    """a CRAM file starts with the bytes CRAM"""
    with open(path, "rb") as handle:
        return handle.read(4) == b"CRAM"


@dataclass
class Alignment:
    """one running alignment: the subprocess, the log file it writes to, the (reference, query)
    of its command for the messages, the path of that log file, and when it started"""

    process: object
    logfile: object
    names: tuple
    logpath: str
    started: float


@dataclass
class SampleCall:
    """the call of one sample, as CanSNPer2.call_sample makes it: the final SNP (NA without a
    call), the reason when there is none, what create_tree returned for the final SNP and the
    positions without data, the SNP path and the derived canSNPs outside it, the support, and
    the "Final SNP:" line, the path text and the called rows of the result file"""

    snp: str
    message: str
    final_snp: object
    no_data_snps: list
    path_names: list
    off_chain: list
    support: str
    final_line: str
    path_text: str
    called_rows: list
    competing: list = field(default_factory=list)


class CanSNPer2(object):
    """docstring for CanSNPer2"""

    def __init__(
        self,
        query,
        mauve_path="",
        tmpdir=".tmp",
        refdir="references",
        database="CanSNPer.fdb",
        verbose=False,
        keep_going=False,
        **kwargs,
    ):
        super(CanSNPer2, self).__init__()
        self.query = query
        self.verbose = verbose
        self.refdir = refdir
        """a reference genome of the database without its file in refdir stops the run,
			unless this is set: the run then continues with one warning"""
        self.allow_missing_references = kwargs.get("allow_missing_references", False)
        """the aligner is a name from Aligners.ALIGNERS or an Aligner object; aligner_path is
			the program or the folder that holds it (mauve_path is its old name)"""
        aligner = kwargs.get("aligner")
        if isinstance(aligner, Aligner):
            self.aligner = aligner
        else:
            self.aligner = get_aligner(aligner, kwargs.get("aligner_path") or mauve_path)
        self.mauve_path = mauve_path
        self.alignment_files = []  ## alignment of the current query against each reference
        self.alignment_references = []  ## reference genome name of each file in alignment_files
        self.export = kwargs.get("export", False)  ## export is optional, defaults to False (issue #51)
        self.database = database
        self.min_required_hits = kwargs.get("min_required_hits", 3)
        self.strictness = kwargs.get("strictness", 0.7)
        """how many derived canSNPs the best of several confirmed paths at the same depth must
			have over every other one for it to be called; 0 leaves the sample NA (#91)"""
        self.competing_margin = kwargs.get("competing_margin", 0)
        self.rerun = kwargs.get("rerun", False)

        """what each sample ended up as, so the command can tell a typed run from an
			all NA run instead of always claiming success (issue #191)"""
        self.typed = {}
        self.not_typed = {}
        self.skipped = {}
        """per sample outcome for the summary.html dashboard: severity, reasons and the SNP
			states the embedded tree paints when the sample is selected"""
        self.sample_reports = {}
        self.sample_competing = {}  ## the competing paths of each sample left NA by them (#91)
        self.sample_json = {}  ## samples/<sample>.json of each sample, relative to --outdir (#97)
        """the SNP path per sample, so the summary can print it for every sample (issue #24)"""
        self.result_paths = {}
        """the support of the call per sample, found/n SNPs on the SNP path, NA when not called"""
        self.sample_supports = {}
        """samples whose result file from an earlier run was used again; only these are read
			back for the summary: a sample skipped because its alignment failed used to show
			the call of whatever result file an earlier run had left under its name"""
        self.reused = set()
        self.query_sha256 = None
        """how long the queue loop may sit without a single item before it calls the run
			stuck; a worker that keeps delivering is never cut off (issue #190)"""
        self.queue_idle_timeout = kwargs.get("queue_idle_timeout", 5 * 60)
        """how long a worker may stay alive after the collection loop ended before it is
			stopped: joining forever is what turned a stalled worker into a run that never
			returned (issue #41)"""
        self.worker_join_timeout = kwargs.get("worker_join_timeout", 2 * 60)
        """SNPs closer to an alignment edge than this are not evaluated (issue #175)"""
        self.mask = int(kwargs.get("mask", 0) or 0)
        """read typing (ReadInput, Aligners.ReadMapper). A read sample stands in self.query for
			its first read file; read_samples gives the sample of that file. Each platform has
			its own mapper, with the thresholds given here or the defaults of the platform"""
        self.read_samples = {}
        self.read_mappers = {}
        self.alignment_mappers = {}  ## the mapper of each platform for BAM and CRAM input (#96)
        self.alignment_input = set()  ## the read samples given as a BAM or CRAM file (#96)
        self.platform = kwargs.get("platform") or DEFAULT_PLATFORM
        """the platform the reads of each file look like, read from the input and kept for the
			warning and the "Reads:" line; with --platform auto it is the platform used (#119)"""
        self.platform_detections = {}
        self.samplesheet = kwargs.get("samplesheet")
        """threads per sample, divided between the references a sample is mapped to at the same time"""
        self.threads = int(kwargs.get("threads") or 4)
        """max_reads: reads (read pairs) mapped per sample, None for the default of the platform"""
        self.read_options = {
            key: kwargs.get(key)
            for key in ("min_mapq", "min_baseq", "min_depth", "min_allele_fraction", "max_reads")
        }
        """a second round of read typing against the genome of the scheme closest to the sample
			(LocalReferences): off unless asked for"""
        self.local_references = bool(kwargs.get("local_references", False))
        self.local_rounds = int(kwargs.get("local_rounds") or 2)
        self.screen_reads = int(kwargs.get("screen_reads") or 100000)
        self.warned_missing_local = False
        self.fetch_local = bool(kwargs.get("fetch_local", False))
        self.sample_fetched = 0
        mixed_sites = kwargs.get("mixed_sites")
        self.mixed_sites = 3 if mixed_sites is None else int(mixed_sites)
        """how long one round of alignments (the query against all references, in parallel) may
			take before the aligners are stopped, in minutes; 0 means no limit. progressiveMauve
			never returns on some inputs, which used to hang the run"""
        self.alignment_timeout = float(kwargs.get("alignment_timeout", 60) or 0) * 60
        self.checked_references = {}  ## reference file -> problem or None, checked once per run

        """Create log and tmpdir if they do not exist"""
        self.workdir = kwargs.get("workdir", "./")
        if not os.path.exists(self.workdir):
            logger.info("Creating working directory {workdir}".format(workdir=self.workdir))
        ensure_directory(self.workdir, "--workdir")

        """Resolve the working paths against workdir instead of changing the
			process working directory, which is global state (issue #2)"""
        self.tmpdir = os.path.join(self.workdir, tmpdir)
        if not os.path.exists(self.tmpdir):
            logger.info("Creating tmp directory {tmpdir}".format(tmpdir=self.tmpdir))
        ensure_directory(self.tmpdir, "--tmp-dir")
        self.logdir = os.path.join(self.workdir, kwargs.get("logdir", "logs"))
        if not os.path.exists(self.logdir):
            logger.info("Creating logs directory {logdir}".format(logdir=self.logdir))
        ensure_directory(self.logdir, "--log-dir")

        self.outdir = os.path.join(self.workdir, kwargs.get("outdir", "results"))
        if not os.path.exists(self.outdir):
            logger.info("Creating output directory {outdir}".format(outdir=self.outdir))
        ensure_directory(self.outdir, "--outdir")

        """An aligning run works in its own run_* directory below the shared tmpdir. All runs
			used to write their staged genomes and alignments straight into the shared folder
			(by default /tmp/CanSNPer2), and cleanup() removed every file in it, so two runs on
			the same machine deleted each other's files. With --skip_alignment the given folder is
			where existing alignments are read from, it is used as it is and never removed."""
        self.own_tmpdir = False
        """skip_mauve is the old name of skip_alignment"""
        self.skip_alignment = bool(kwargs.get("skip_alignment", False) or kwargs.get("skip_mauve", False))
        self.references = None  ## the reference files, listed once by check_start
        if not self.skip_alignment:
            self.tmpdir = tempfile.mkdtemp(prefix="run_", dir=self.tmpdir)
            with open(os.path.join(self.tmpdir, RUN_MARKER), "w"):
                pass
            self.own_tmpdir = True
            logger.info("Temporary files of this run are written to {tmpdir}".format(tmpdir=self.tmpdir))

        self.refdir = os.path.join(self.workdir, self.refdir)
        """--fetch_local: representative genomes without a file are downloaded while typing, only the
			ones the choice of the local reference needs"""
        self.local_fetcher = LocalFetcher(self.refdir) if self.local_references and self.fetch_local else None

        """Fetch other key word arguments"""
        """the per-sample tree page is off by default since the results overview (summary.html)
			carries the tree of every sample; --save_tree writes them again on request"""
        self.save_tree = kwargs.get("save_tree", False)
        """per-sample files (result tables, tree pages) go into a samples subfolder so that
			summary.html is the one file that greets you in --outdir (the default --outdir is
			itself called results, so the folder under it is not); the folder is created
			lazily, a run whose samples all fail leaves no empty folder behind"""
        self.results_dir = "{outdir}/samples".format(outdir=self.outdir)
        """tree annotations for the html views: a file path (load_annotations parses it) or
			an already built list of {node, kind, rank, label} dicts. A file that cannot be read
			must not leave the run directory made above behind."""
        annotations = kwargs.get("annotations", None)
        if isinstance(annotations, str):
            from CanSNPer2.modules.NewickTree import load_annotations

            try:
                annotations = load_annotations(annotations)
            except BaseException:
                self.cleanup()
                raise
        self.annotations = annotations or []
        self.keep_temp = kwargs.get("keep_temp", False)
        self.keep_going = keep_going
        self.jobs = max(1, int(kwargs.get("jobs") or 1))  ## samples typed at the same time (#100)

        if kwargs.get("summary", False):
            self.summary = True
        else:
            self.summary = False

    """old attribute names, from the time progressiveMauve was the only aligner"""

    @property
    def skip_mauve(self):
        return self.skip_alignment

    @property
    def xmfa_files(self):
        return self.alignment_files

    @xmfa_files.setter
    def xmfa_files(self, files):
        self.alignment_files = files

    """CanSNPer2 get functions"""

    def get_alignments(self):
        """Return the paths of the alignment files of the current query"""
        return self.alignment_files

    get_xmfa = get_alignments

    def read_database(self):
        """The checks of the database before any sample is typed. Each of these used to show up
        once per sample, or not at all: a database without SNPs failed with a ValueError for
        every sample, SNPs that could not be read skipped the reference check with a
        warning, and a SNP on a node missing from the tree was never reported. Raises
        CanSNPer2Error; stores the SNPs of each reference genome in self.reference_snps"""
        database = self.database
        self.check_database_file()
        try:
            db = CanSNPdbFunctions(database, verbose=self.verbose)
            try:
                n_references = db.query("SELECT count(*) FROM snp_references").fetchone()[0]
                n_snps = db.query("SELECT count(*) FROM snp_annotation").fetchone()[0]
                n_typed = db.query("SELECT count(*) FROM snp_annotation WHERE typed = 1").fetchone()[0]
                orphans = db.query("""SELECT snp_id, node_id FROM snp_annotation
						WHERE node_id NOT IN (SELECT id FROM nodes) OR node_id NOT IN (SELECT child FROM tree)
						ORDER BY node_id""").fetchall()
            finally:
                db.disconnect()
        except Exception as e:
            raise CanSNPer2Error("The database {db} could not be read: {e}".format(db=database, e=e))
        if n_references == 0:
            raise CanSNPer2Error(
                "The database {db} lists no reference genomes, nothing can be typed against it; build it "
                "again with its references file".format(db=database)
            )
        if n_snps == 0:
            raise CanSNPer2Error(
                "The database {db} has no canSNPs, nothing can be typed against it; build it again with "
                "its canSNP file".format(db=database)
            )
        if n_typed == 0:
            raise CanSNPer2Error(
                "The database {db} has {n} canSNP(s) but none of them is marked typed, nothing can be "
                "called against it; build it again from a canSNP file that marks one canSNP of each node typed".format(
                    db=database, n=n_snps
                )
            )
        if orphans:
            raise CanSNPer2Error(
                "The database {db} has {n} SNP(s) on node ids that are not in the nodes or tree table: "
                "{snps}; export it with cansnper2 db export, correct the files and build it again".format(
                    db=database,
                    n=len(orphans),
                    snps=listing("{snp} (node {id})".format(snp=snp, id=node_id) for snp, node_id in orphans),
                )
            )
        return self.read_reference_snps()

    def check_database_file(self):
        """sqlite creates an empty file for a path that does not exist"""
        if not self.database or not os.path.isfile(self.database):
            raise CanSNPer2Error("The database {database} is not a file".format(database=self.database))

    def read_reference_snps(self):
        """The SNPs of each reference genome, which the reference files are checked against and
        which give the genomes that need a reference file. SNPs that cannot be read stop the
        run: the reference check used to be skipped with a warning"""
        self.check_database_file()
        try:
            db = CanSNPdbFunctions(self.database, verbose=self.verbose)
            try:
                self.reference_snps = reference_snps(db)
            finally:
                db.disconnect()
        except Exception as e:
            raise CanSNPer2Error(
                "The SNP positions of {db} could not be read ({e}), so the references cannot be checked "
                "against them; export it with cansnper2 db export, correct the files and build it again".format(
                    db=self.database, e=e
                )
            )
        return self.reference_snps

    def check_aligner(self):
        """Stop before the first sample when the aligner program cannot be found: this used to show
        up after the run had started, once for every sample, as a raw "No such file" error.
        --skip_alignment reads alignments that exist and needs no aligner."""
        if self.skip_alignment:
            return
        if self.read_samples:
            missing = [mapper for mapper in self.read_mappers.values() if not mapper.available()]
            if missing:
                raise CanSNPer2Error(
                    "Read typing needs minimap2 and samtools; {m} was not found. Install both (for example "
                    "conda install -c bioconda minimap2 samtools) and make sure they are in PATH".format(
                        m=" or ".join(
                            sorted(
                                {
                                    p
                                    for mapper in missing
                                    for p in (mapper.executable(), mapper.samtools)
                                    if not shutil.which(p)
                                }
                            )
                        )
                        or "one of them"
                    )
                )
            if self.local_fetcher is not None:
                folder = self.local_fetcher.directory
                try:
                    os.makedirs(folder, exist_ok=True)
                except OSError as e:
                    raise CanSNPer2Error(
                        "--fetch-local cannot create {folder}: {e}".format(folder=folder, e=e.strerror or e)
                    )
                if not os.access(folder, os.W_OK):
                    raise CanSNPer2Error(
                        "--fetch-local needs to write to {folder}, which is not writable; fetch the genomes "
                        "beforehand with cansnper2 ref get --local-references instead".format(folder=folder)
                    )
            return
        if self.aligner.available():
            return
        raise CanSNPer2Error(
            "The aligner {name} was not found (looked for {program}); install it, give its location with "
            "--aligner-path, or choose another --aligner. cansnper2 selftest lists the aligners that are installed".format(
                name=self.aligner.name, program=self.aligner.executable()
            )
        )

    def check_start(self):
        """Check the database, and the reference folder when the query is aligned, before any
        sample is typed. Returns the reference files that are aligned against"""
        self.read_database()
        if self.skip_alignment:
            return []
        self.references = None
        self.references = self.get_references()
        return self.references

    def get_references(self, selected=False):
        """The reference files in refdir, <genome>.fna, of the reference genomes of the database
        that carry SNPs. Only these are aligned against: a shared reference folder otherwise
        makes mauve align a genome against unrelated species, which wastes hours and fails
        with a non zero exitcode (issue #124). A genome of the database without its file
        stops the run: its SNPs were silently never compared, and when no file matched
        the database every file in the folder was used. With allow_missing_references
        the run continues against the genomes that have a file, with one warning that
        names the others; it still stops when no genome has a file.
        """
        if getattr(self, "references", None):
            return self.references
        if not hasattr(self, "reference_snps"):
            self.read_reference_snps()
        try:
            refs = sorted(ref for ref in os.listdir(self.refdir) if ref.endswith(".fna"))
        except OSError:
            refs = []
        download = "cansnper2 ref get -d {database} -o {refdir}".format(
            database=self.database, refdir=self.refdir
        )
        if not refs:
            """without references there is nothing to align against, say so instead of failing later
				as "Mauve error skip" for every sample (issue #124)"""
            raise CanSNPer2Error(
                "No reference .fna files were found in {refdir}, run {download} first".format(
                    refdir=self.refdir, download=download
                )
            )
        genomes = sorted(self.reference_snps)
        missing = [genome for genome in genomes if genome + ".fna" not in refs]
        if missing and (not self.allow_missing_references or len(missing) == len(genomes)):
            raise CanSNPer2Error(
                "{n} reference genome(s) of {database} have no file <genome>.fna in {refdir}: {names}; "
                "the SNPs on them would not be compared. Fetch them with {download}{option}".format(
                    n=len(missing),
                    database=self.database,
                    refdir=self.refdir,
                    names=listing(missing),
                    download=download,
                    option=""
                    if self.allow_missing_references
                    else ", or give --allow-missing-references to type without them",
                )
            )
        if missing:
            logger.warning(
                "{n} reference genome(s) of {database} have no file <genome>.fna in {refdir}: {names}; "
                "the SNPs on them are not compared (--allow-missing-references)".format(
                    n=len(missing), database=self.database, refdir=self.refdir, names=listing(missing)
                )
            )
        matched = [genome + ".fna" for genome in genomes if genome not in missing]
        skipped = [ref.rsplit(".", 1)[0] for ref in refs if ref not in matched]
        if skipped:
            logger.warning(
                "Skipping {n} reference file(s) in {refdir} that are not reference genomes with SNPs in the database: {names}".format(
                    n=len(skipped), refdir=self.refdir, names=", ".join(skipped)
                )
            )
        return matched

    def get_tempfiles(self):
        """List all files in the tmp directory"""
        return [ref for ref in os.listdir(self.tmpdir)]

    """Alignment functions"""

    def start_alignment(self, command, log, names):
        """Start one alignment as a subprocess that writes to the log file log; returns the
        Alignment. names is the (reference, query) of the command, used in the messages."""
        logger.debug(command)  ## In verbose mode print the actual command
        ## stdout/stderr go straight to the log file: a pipe buffer would fill up and
        ## block the aligner while this loop only polls for exitcodes, hanging the run (issue #68)
        handle = open(log, "w")
        process = Popen(
            command, stdout=handle, stderr=STDOUT
        )  ##command is an argument list, no shell and no fragile splitting (issue #3)
        return Alignment(process, handle, names, log, time())

    def stop_alignments(self, running):
        """Stop the alignments in running and close their log files: they are terminated, and
        killed when they do not end within ten seconds."""
        for job in running:
            if job.process.poll() is None:
                job.process.terminate()
        for job in running:
            try:
                job.process.wait(timeout=10)
            except Exception:
                job.process.kill()
            job.logfile.close()

    def timed_out(self, running):
        """whether an alignment of running has been running longer than --alignment-timeout"""
        return bool(self.alignment_timeout) and any(
            time() - job.started > self.alignment_timeout for job in running
        )

    def stop_timed_out_alignments(self, running):
        """--alignment-timeout: an aligner that never returns used to hang the whole run. Every
        alignment of the round is stopped and reported, since which of them did not finish
        within the limit is not known."""
        for job in running:
            ref_name, query_name = job.names
            logger.error(
                "{program} did not finish within {minutes:g} minutes for genome {query} against reference {ref}, it was stopped (--alignment-timeout)".format(
                    program=self.aligner.name,
                    minutes=self.alignment_timeout / 60,
                    query=query_name,
                    ref=ref_name,
                )
            )
        self.stop_alignments(running)

    def collect_alignments(self, running):
        """Take the alignments that have finished out of running and report how each ended.
        Returns (the retry code of the aligner when one of them failed in a way it retries and
        0 otherwise, how many failed, whether any of them had finished)."""
        program = self.aligner.name
        retvalue, error, finished = 0, 0, False
        for idx in range(
            len(running) - 1, -1, -1
        ):  ## Loop through processes, walking backwards so removals are safe
            job = running[idx]
            exitcode = job.process.poll()  # get exitcode for each process
            if exitcode is None:  ## if there is no exitcode the program is still running
                continue
            finished = True
            ## When a process is finished close its log file
            job.logfile.close()
            ref_name, query_name = job.names
            status, code = self.aligner.exit_status(exitcode)
            if status == "retry":
                logger.warning(
                    "{message} for genome {query} against reference {ref}".format(
                        message=self.aligner.retry_message(code), query=query_name, ref=ref_name
                    )
                )
                retvalue = code
            elif status == "error":
                if not self.keep_going:
                    logger.error(
                        "{program} failed with exitcode {exitcode} for {log}".format(
                            program=program, exitcode=exitcode, log=job.logpath
                        )
                    )
                error += 1
                logger.warning(
                    "WARNING {program} finished with a non zero exitcode: {exitcode} for genome {query} against reference {ref}\nThe script will terminate when all processes are finished read {log} for more info".format(
                        program=program,
                        log=job.logpath,
                        exitcode=exitcode,
                        query=query_name,
                        ref=ref_name,
                    )
                )
            running.pop(idx)
        return retvalue, error, finished

    def alignment_round_result(self, retvalue, error):
        """What run_alignments returns when the round is over: the retry code of the aligner,
        or, without --keep_going, AlignmentError when an alignment failed. With --keep_going a
        failure is 1: it only means that a failing sample is skipped instead of stopping the
        run, a run where every process succeeded must still report success (issue #126)"""
        if retvalue in self.aligner.retry_codes:
            return retvalue
        if not self.keep_going:
            if error:  ## stop the run if any of the alignments failed
                message = "Error: {errors} {program} processes did not run correctly check log files for more information".format(
                    errors=error, program=self.aligner.name
                )
                logger.error(message)
                raise AlignmentError(message)
            return retvalue
        return 1 if error else retvalue

    def run_alignments(self, commands, logs, names=None):
        """Run the alignment commands as parallel subprocesses

        To run subprocesses securely this function uses Popen with an argument list; stderr
        is passed to the stdout of the process, which goes to one log file per alignment.

        For assemblies, at most --threads alignments run at the same time (each aligner runs
        with one thread); the others wait and start as alignments finish (#100). Read mappings
        all run at the same time, since the threads of the sample are divided between them.
        --alignment-timeout counts from the start of each alignment.

        names holds (reference, query) for each command, used in the messages. Returns 0
        when every process succeeded, a code of self.aligner.retry_codes when a process
        failed in a way the aligner retries, and 1 when a process failed with --keep_going;
        without --keep_going a failure raises AlignmentError.

        One running alignment is an Alignment; the steps are the methods above.
        """
        program = self.aligner.name
        if names is None:
            names = [self._names_from_command(command) for command in commands]
        retvalue = 0
        error = 0  # Variable for errors
        logger.info("Starting {program} on {n} references".format(program=program, n=len(commands)))
        running = []  # the alignments that are running
        pending = list(zip(commands, logs, names))  # the alignments that have not started yet, in order
        limit = len(commands) if isinstance(self.aligner, ReadMapper) else max(1, int(self.threads))

        def start_waiting():
            """the next alignments take the free places"""
            while pending and len(running) < limit:
                running.append(self.start_alignment(*pending.pop(0)))

        start_waiting()

        ## SIGTERM (timeout, cluster schedulers, kill) ends the process at once and would leave every
        ## aligner child running unattended, so route it through the cleanup below (issue #151)
        def stop_on_sigterm(signum, frame):
            raise KeyboardInterrupt()

        old_sigterm = None
        try:
            old_sigterm = signal.signal(signal.SIGTERM, stop_on_sigterm)
        except ValueError:
            logger.debug("SIGTERM handling is only possible in the main thread, no child cleanup installed")
        try:
            while running:
                if self.timed_out(running):
                    self.stop_timed_out_alignments(running)
                    error += len(running) + len(pending)  ## the waiting alignments are not started
                    running, pending = [], []
                    break
                code, failed, finished = self.collect_alignments(running)
                retvalue = code or retvalue
                error += failed
                start_waiting()
                if (
                    not finished
                ):  ## the poll loop would otherwise run flat out while the aligner works (issue #152)
                    sleep(0.5)
        except KeyboardInterrupt:
            """a cancelled CanSNPer2 left every aligner child running unattended, one of them
				was still aligning sixteen hours after its parent had been stopped (issue #151)"""
            logger.warning(
                "CanSNPer2 was interrupted, stopping {n} running {program} processes".format(
                    n=len(running), program=program
                )
            )
            self.stop_alignments(running)
            raise
        finally:
            """the SIGTERM handler belongs to this alignment round only, put the previous one back"""
            if old_sigterm is not None:
                signal.signal(signal.SIGTERM, old_sigterm)
        return self.alignment_round_result(retvalue, error)

    def _names_from_command(self, command):
        """(reference, query) from a progressiveMauve command [program, --output, xmfa, ref_file,
        query_file]: the staged input names carry "ref_"/"query_" prefixes, and a pre-cleaned
        copy (issues #26, #28) adds a "cleaned_<kind>_" layer in between. Only used when the
        caller gives no names (issue #12)"""

        def staged_name(arg, kind):
            base = os.path.basename(arg).rsplit(".", 1)[0]
            for prefix in ("{0}_".format(kind), "cleaned_", "{0}_".format(kind)):
                if base.startswith(prefix):
                    base = base[len(prefix) :]
            return base

        try:
            return staged_name(command[3], "ref"), staged_name(command[4], "query")
        except IndexError:
            return "unknown reference", "unknown genome"

    def run_mauve(self, commands, logs):
        """the name from the time progressiveMauve was the only aligner"""
        return self.run_alignments(commands, logs)

    def stage_input(self, path, prefix):
        """link an input genome into the run directory, for aligners that write files next to
        their inputs (progressiveMauve, issue #148); other aligners read the file where it is"""
        if not self.aligner.stage_inputs:
            return path
        source = os.path.abspath(path)
        staged = os.path.join(
            self.tmpdir, "{prefix}_{name}".format(prefix=prefix, name=os.path.basename(source))
        )
        if not os.path.lexists(staged):
            try:
                os.symlink(source, staged)
            except (OSError, NotImplementedError, AttributeError):
                """a tmpdir on a filesystem without symlinks, fall back to a copy"""
                logger.debug(
                    "Could not symlink {source} into {tmpdir}, copying the genome instead".format(
                        source=source, tmpdir=self.tmpdir
                    )
                )
                shutil.copyfile(source, staged)
        return staged

    stage_for_mauve = stage_input

    @staticmethod
    def _read_fasta_lines(opener, path, keep):
        """the header and sequence lines of a FASTA file as clean_input_fasta writes them, the
        first word of every header, and whether a line was changed"""
        dirty = False
        lines = []
        names = []
        with opener(path, "rt", encoding="utf-8-sig", errors="replace") as seq_in:
            for line in seq_in:
                if "\ufffd" in line:
                    dirty = True
                if line.startswith(">"):
                    lines.append(line)
                    words = line[1:].split()
                    names.append(words[0] if words else "")
                    continue
                body = line.rstrip("\n")
                bases = "".join(body.split())
                if bases != body or not bases:  ## an empty line is unchanged by the split but is dropped
                    dirty = True
                if not bases:
                    continue
                cleaned = "".join(ch if ch in keep or ch in "Nn" else "N" for ch in bases)
                if cleaned != bases:
                    dirty = True
                lines.append(cleaned + "\n")
        return lines, names, dirty

    def clean_input_fasta(self, path, kind):
        """Replace every sequence character that is not A/C/G/T (or their lowercase) with N before
        anything is aligned: gaps ('-', '.', '*') made progressiveMauve fail with exitcode 6/11
        (the gap retry used to replace dashes only after a failure, and could not see dashes it
        could not "see", issue #28), and the ambiguous IUPAC codes (R,Y,M,K,S,W,B,D,H,V) can never
        match the target base of a SNP, so replacing them with N is the honest call (issue #26).
        Every replacement keeps the exact position of the base, so database SNP positions still
        match, and an already clean file is returned unchanged.
        Whitespace is not sequence: blank lines are dropped (progressiveMauve never returns on a
        file that starts with one) and spaces or tabs inside a sequence line are removed. They
        used to become N, which added bases and shifted every position after them.
        A gzip-compressed query is read decompressed and always written to the temporary folder,
        since the aligners read plain FASTA; reference genomes are refused compressed (#95).
        """
        keep = set("ACGTacgtn")
        dirty = False
        lines = []
        names = []
        with open(path, "rb") as raw:
            compressed = raw.read(2) == b"\x1f\x8b"
        if compressed and kind != "query":
            raise CanSNPer2Error("{path} is gzip-compressed, decompress it first".format(path=path))
        opener = gzip.open if compressed else open
        try:
            with opener(path, "rb") as raw:
                start = raw.read(3)
            if compressed or start == b"\xef\xbb\xbf":
                dirty = True  ## a byte order mark is removed, aligners read it as part of the first header
            """utf-8-sig drops a byte order mark, and bytes that are not UTF-8 (a latin-1 character in a header)
				become U+FFFD instead of stopping the run with a decoding error; sequence characters
				that are not ACGT become N below in any case"""
            lines, names, changed = self._read_fasta_lines(opener, path, keep)
        except (EOFError, zlib.error, gzip.BadGzipFile) as e:
            raise CanSNPer2Error(
                "{path} is a damaged or truncated gzip file ({e}); download or compress it again".format(
                    path=path, e=e
                )
            )
        dirty = dirty or changed
        """sequences are identified by the first word of their header (aligners, result files);
			a query with two sequences of the same name gave bases and positions of the wrong
			contig. References are checked once per run in check_reference_file."""
        if kind == "query":
            """an empty file, a file without a header and a header without sequence gave a silent NA result"""
            if not lines:
                raise CanSNPer2Error("query {path} is empty; give a FASTA file".format(path=path))
            if not any(line.startswith(">") for line in lines):
                raise CanSNPer2Error(
                    'query {path} has no FASTA header (a line starting with ">"); give a FASTA file, '
                    "or a list of file paths as the only query argument".format(path=path)
                )
            if not any(not line.startswith(">") for line in lines):
                raise CanSNPer2Error("query {path} has a header but no sequence".format(path=path))
            problem = duplicate_names(names)
            if problem:
                raise CanSNPer2Error(
                    "query {path} has {problem}; rename them, for example with seqkit rename".format(
                        path=path, problem=problem
                    )
                )
        if not dirty:
            return path
        name = os.path.basename(path)
        if compressed and name.lower().endswith(".gz"):
            name = name[:-3]
        cleaned_path = os.path.join(self.tmpdir, "cleaned_{kind}_{name}".format(kind=kind, name=name))
        with open(cleaned_path, "w") as seq_out:
            seq_out.write("".join(lines))
        if changed or not compressed:
            logger.info(
                "Replaced characters that are not ACGT with N and removed whitespace in {name} before alignment (gaps, ambiguous nucleotides and blank lines, issues #26, #28)".format(
                    name=os.path.basename(path)
                )
            )
        if compressed:
            logger.info("Decompressed {name} for the alignment".format(name=os.path.basename(path)))
        return cleaned_path

    def check_reference_file(self, path, name):
        """The reference must have every sequence the database places SNPs on, each at least as
        long as its largest SNP position, and the ancestral or derived base at its SNPs. A
        truncated, renamed or wrong reference otherwise gave missing or wrong genotypes
        without an error. Checked once per run."""
        if path not in self.checked_references:
            if not hasattr(self, "reference_snps"):
                self.read_reference_snps()
            self.checked_references[path] = check_reference(path, name, self.reference_snps.get(name))
        if self.checked_references[path]:
            raise CanSNPer2Error(self.checked_references[path])

    def create_alignment_commands(self, query, references=()):
        """One alignment command per reference. Returns the commands, their log files and
        (reference, query) names; the alignment file and reference name of each command
        are stored in alignment_files and alignment_references."""
        commands = []  # store execute command
        logs = []  # store log filepath
        names = []  # (reference, query) of each command
        if (
            len(references) == 0
        ):  ## If specific references are not given fetch references from the reference folder
            references = self.get_references()
        if query in self.alignment_input:
            return self.alignment_input_commands(query, references)
        threads = None
        if self.is_read(query):
            query_file = tuple(self.not_an_option(f) for f in self.query_files(query))
            """the reads are mapped to all references at the same time; they share the threads of the sample"""
            threads = threads_per_mapping(self.aligner.threads, len(references))
        else:
            query_file = self.not_an_option(self.stage_input(self.clean_input_fasta(query, "query"), "query"))
        for ref in references:  ## For each reference in the reference folder align to query
            ref_name = ref.rsplit(".", 1)[0]  ## remove file ending
            output = self.aligner.alignment_path(self.tmpdir.rstrip("/"), ref_name, self.query_name)
            ref_path = "{refdir}/{ref}".format(refdir=self.refdir, ref=ref)
            """the reference is also checked with --skip_alignment: a renamed reference gave
				NA calls and nothing in the log. The references are listed from refdir and
				opened by clean_input_fasta below, so the file is always present here and the
				isfile test does not leave the check out; --skip_alignment without the
				reference folder fails before this point (a known defect, tracked separately)."""
            if not self.skip_alignment or os.path.isfile(ref_path):
                self.check_reference_file(ref_path, ref_name)
            ref_file = self.not_an_option(
                self.stage_input(
                    self.clean_input_fasta("{refdir}/{ref}".format(refdir=self.refdir, ref=ref), "ref"), "ref"
                )
            )
            if threads is None:
                commands.append(self.aligner.command(ref_file, query_file, output))
            else:
                commands.append(self.aligner.command(ref_file, query_file, output, threads=threads))
            if not self.skip_alignment:
                self.aligner.prepare(ref_file, query_file, output)
                if getattr(self.aligner, "needs_sites", False):
                    """the read mapper lists the read bases at the canSNP positions of the reference only"""
                    write_sites_bed(output + ".sites.bed", self.reference_snps.get(ref_name, []))
            logs.append(self.aligner.log_path(self.logdir, ref_name, self.query_name))
            names.append((ref_name, self.query_name))
            self.alignment_files.append(output)  ## the alignment files are read later
            self.alignment_references.append(ref_name)
        return commands, logs, names

    def alignment_input_commands(self, query, references):
        """The pileup of a BAM or CRAM file (#96): the reads are mapped to one reference genome
        of the scheme already, the one whose sequences the header names with the same lengths.
        canSNPs on the other reference genomes of the scheme get no data. Returns the command,
        its log file and its names, as create_alignment_commands does."""
        path = self.query_files(query)[0]
        try:
            sequences, order = self.aligner.header(path)
        except ValueError as e:
            raise CanSNPer2Error(str(e))
        candidates = []
        for ref in references:
            ref_name = ref.rsplit(".", 1)[0]
            ref_path = "{refdir}/{ref}".format(refdir=self.refdir, ref=ref)
            lengths = {name: len(seq) for name, seq in read_sequences(ref_path)}
            candidates.append((ref, ref_name, ref_path, lengths))
            if all(sequences.get(name) == length for name, length in lengths.items()):
                break
        else:
            shown = ", ".join("{0} ({1})".format(n, l) for n, l in list(sequences.items())[:5])
            expected = "; ".join(
                "{ref}: {seqs}".format(
                    ref=c[1], seqs=", ".join("{0} ({1})".format(n, l) for n, l in c[3].items())
                )
                for c in candidates
            )
            raise CanSNPer2Error(
                "{path} is mapped to {shown}, not to a reference genome of the scheme ({expected}); map the "
                "reads to one of them, or give the read files".format(
                    path=path, shown=shown or "no sequences", expected=expected
                )
            )
        ref, ref_name, ref_path, _lengths = candidates[-1]
        self.check_reference_file(ref_path, ref_name)
        others = [c.rsplit(".", 1)[0] for c in references if c != ref]
        if others:
            logger.info(
                "{name}: {path} is mapped to {ref}; the canSNPs on {others} have no data".format(
                    name=self.query_name, path=path, ref=ref_name, others=", ".join(others)
                )
            )
        output = self.aligner.alignment_path(self.tmpdir.rstrip("/"), ref_name, self.query_name)
        command = self.aligner.pileup_command(
            ref_path,
            self.not_an_option(path),
            output,
            sort=order != "coordinate",
            cram=input_kind(path) == "alignment" and _is_cram(path),
        )
        if not self.skip_alignment:
            write_sites_bed(output + ".sites.bed", self.reference_snps.get(ref_name, []))
        self.alignment_files.append(output)
        self.alignment_references.append(ref_name)
        return (
            [command],
            [self.aligner.log_path(self.logdir, ref_name, self.query_name)],
            [(ref_name, self.query_name)],
        )

    def not_an_option(self, path):
        """a relative path that starts with "-" (a query file named -x.fasta) was read by the aligner
        as an option; it is passed as ./-x.fasta"""
        return os.path.join(".", path) if path.startswith("-") else path

    def create_mauve_command(self, query, references=()):
        """the name from the time progressiveMauve was the only aligner"""
        commands, logs, _names = self.create_alignment_commands(query, references)
        return commands, logs

    def align(self, query, references=()):
        """Align the query against the references with the selected aligner and return the
        alignment files, an empty list when the alignments failed with --keep_going"""
        """the name is set here, from the query actually being aligned, so that the commands
			never depend on run() having set it before and the retry below keeps the original
			sample name for its alignment files (issue #160)"""
        self.query_name = self.sample_name(query)
        self.alignment_files = []
        self.alignment_references = []
        commands, logs, names = self.create_alignment_commands(query, references)
        if not self.skip_alignment:  ### alignments made before (--skip_alignment) are only read
            ret = self.run_alignments(commands, logs, names)
            if ret in self.aligner.retry_codes:
                new_query = self.aligner.prepare_retry(query, self.tmpdir)
                if new_query:
                    logger.warning(
                        "{program} ran into an error with sequence {seq}, retrying with a cleaned copy".format(
                            program=self.aligner.name, seq=query
                        )
                    )
                    self.alignment_files = []
                    self.alignment_references = []
                    commands, logs, names = self.create_alignment_commands(new_query, references)
                    ret = self.run_alignments(commands, logs, names)
            if ret != 0:
                return []
            logger.info("Alignments for {query} complete!".format(query=query))
        return self.alignment_files

    """Functions"""

    def create_tree(
        self,
        SNPS,
        name,
        called_snps,
        save_tree,
        min_required_hits,
        strictness=0.7,
        summary=False,
        snp_info=None,
        outdir=None,
    ):
        """This function colors the SNP tree of the database with the SNPS found in the query and
        writes the self-contained html viewer of it (NewickTree.draw_tree)
        """
        outdir = outdir or self.outdir
        if save_tree and not os.path.isdir(outdir):
            os.makedirs(outdir, exist_ok=True)
        newickTree = NewickTree(
            self.database,
            name,
            outdir,
            min_required_hits=min_required_hits,
            strictness=strictness,
            competing_margin=self.competing_margin,
        )
        try:
            final_snp = newickTree.draw_tree(
                SNPS,
                called_snps,
                save_tree,
                summary=summary,
                annotations=self.annotations,
                snp_info=snp_info,
                run_info=self.run_info(),
            )
        finally:
            newickTree.close()
        self.tree_competing = list(newickTree.competing)  ## confirmed paths at the same depth (#91)
        if save_tree:
            logger.info("{outdir}/{name}_tree.html".format(outdir=outdir, name=name))
        return final_snp

    def is_list_file(self, path):
        """A query list is an existing text file whose first non-blank line is not a FASTA header
        (">"); a FASTA file is told from it by its content, not by its file name. Empty and
        gzip-compressed files are not lists, the FASTA checks name them."""
        if not os.path.isfile(path):
            return False
        try:
            with open(path, "rb") as handle:
                head = handle.read(4096)
        except OSError:
            return False
        head = head[3:] if head.startswith(b"\xef\xbb\xbf") else head
        head = head.lstrip()
        '''a FASTQ file (reads) starts with "@"'''
        return bool(head) and not head.startswith(
            (b">", b"\x1f\x8b", b"@", b"CRAM")
        )  ## CRAM: mapped reads (#96)

    def resolve_queries(self, queries):
        """The query files of the run. A file whose first non-blank line is not a FASTA header is a
        query list, one file path per line; it must be the only query argument. All other
        arguments are query FASTA files, whatever their file name."""
        lists = [q for q in queries if self.is_list_file(q)]
        if not lists:
            return list(queries)
        if len(queries) > 1:
            raise CanSNPer2Error(
                "{lst} is a query list (it does not start with a FASTA header) and a list must be the only query argument, "
                "not combined with {n} other query argument(s); put all files in the list, or give the FASTA files without a list".format(
                    lst=lists[0], n=len(queries) - 1
                )
            )
        logger.info("A query list was found, reading file paths from {q}".format(q=lists[0]))
        paths = self.read_query_textfile_input(lists[0])
        """a FASTA file without its header line is read as a list too; its lines are sequence, not
			file paths, and each was reported as a missing query file"""
        if all(SEQUENCE_LINE.match(line) for line in paths[:20]) and not any(
            os.path.exists(line) for line in paths[:20]
        ):
            raise CanSNPer2Error(
                "{lst} has no FASTA header: its lines are sequence, not file paths of a query list; "
                "add a header line (>name) before the sequence".format(lst=lists[0])
            )
        return paths

    def read_query_textfile_input(self, query_file):
        """Read a query list: one file path per line.

        query_file is the query list from the command line, so the text file is its
        first entry; passing the list itself to open() raised TypeError and the
        documented "one fasta per line" input never worked (issue #181). Blank lines
        are skipped, they would otherwise fail the file existence check."""
        if isinstance(query_file, list):
            query_file = query_file[0]
        with open(query_file, "r") as f:
            query = [query.strip() for query in f if query.strip()]
        if not query:
            raise CanSNPer2Error(
                "The query input file {query_file} is empty, it contained no filepaths".format(
                    query_file=query_file
                )
            )
        return query

    def cleanup(self):
        """Remove the run directory of this run, and nothing else: other runs and other
        files below the shared tmpdir are left untouched. A folder this run did not
        create (the alignments read with --skip_alignment) is never removed."""
        if not self.own_tmpdir:
            logger.debug("Not removing {tmpdir}, it was not created by this run".format(tmpdir=self.tmpdir))
            return
        logger.info("Clean up temporary files in {tmpdir}".format(tmpdir=self.tmpdir))
        shutil.rmtree(self.tmpdir, ignore_errors=True)
        logger.info("Done!")
        return

    def find_snps(
        self, XMFA_obj, xmfa_file, results=None, export_results=None, called_snps=None, reference=None
    ):
        """Read the SNPs of one alignment with the reader XMFA_obj (an AlignmentReader) and
        stream them into the queues. reference is the reference genome name of the
        alignment; without it the reader takes it from the file name."""
        # default to None instead of mutable list defaults (issue #6); fresh queues when not supplied
        if results is None:
            results = _MP_CTX.Queue()
        if export_results is None:
            export_results = _MP_CTX.Queue()
        if called_snps is None:
            called_snps = _MP_CTX.Queue()
        # execute snp calling
        """a worker that dies here never sends its finish signal, so the queue loop waited
			for the five minute time out and the sample was typed from whatever had
			arrived; the failure is reported and signalled at once (issue #179).
			Nothing of the half-read alignment is passed on and the failure is sent as its
			own signal, because the sample must not be typed from a parse that stopped
			midway (issue #50)"""
        try:
            if reference:
                XMFA_obj.run(xmfa_file, reference=reference)
            else:
                XMFA_obj.run(xmfa_file)
        except Exception as e:
            reference = getattr(XMFA_obj, "reference", os.path.basename(xmfa_file).split("_")[0])
            logger.error("SNP calling failed for {alignment}: {error}".format(alignment=xmfa_file, error=e))
            for queue in (results, export_results, called_snps):
                queue.put("XMFA_obj_failed_worker_{reference}: {error}".format(reference=reference, error=e))
            return
        # /
        # stream output into Queues (if the complete job output is put in then the queue gets filled when having "large" outputs. It has to be streamed to the queue so that the queue can simultanously be cleared)
        for result in XMFA_obj.get_snps().items():  # returns dictionary
            results.put(result)
        for result in XMFA_obj.get_snp_info():  # returns array
            export_results.put(result)
        for result in XMFA_obj.get_called_snps():  # returns array
            called_snps.put(result)
        # /
        # when finished, put a "stop-signal"
        results.put("XMFA_obj_finish_worker_" + XMFA_obj.reference)
        export_results.put("XMFA_obj_finish_worker_" + XMFA_obj.reference)
        called_snps.put("XMFA_obj_finish_worker_" + XMFA_obj.reference)
        # /

    def find_snps_multiproc(self, xmfa_obj, xmfa_files, export=False, references=None):
        """Read the alignments in parallel, one process per alignment file. xmfa_obj is the
        AlignmentReader of the aligner, references the reference genome name of each file
        (parallel to xmfa_files); without it the names are taken from the file names.
        Returns the site states, the result rows and the derived canSNPs of all alignments."""
        self.check_alignment_files(xmfa_files, references)
        queues = {name: _MP_CTX.Queue() for name in ("SNPS", "SNP_info", "called_snps")}
        jobs = self.start_snp_workers(xmfa_obj, xmfa_files, references, queues)
        SNPS, SNP_info, called_snps, finish_signals, failed_reports, idle_timeout_hit = (
            self.collect_snp_queues(jobs, len(xmfa_files), queues)
        )
        self.stop_snp_workers(jobs, idle_timeout_hit)
        self.check_snp_reports(xmfa_files, finish_signals, failed_reports)
        """the rows and the derived canSNPs are put in a fixed order here, where every consumer
			of them gets the same one: the order they arrive in is the order the workers reported
			them in, which depends on how the machine is loaded (#126)"""
        return SNPS, sort_site_rows(SNP_info), sorted(called_snps)

    def check_alignment_files(self, xmfa_files, references):
        """the alignments are checked before the workers start: ParseXMFA.read_xmfa swallows a
        FileNotFoundError and simply returns no SNPs, so --skip_alignment against a wrong tmpdir
        (or alignments that were moved away) typed every sample NA and exited 0 (issue #176)"""
        missing = [xmfa for xmfa in xmfa_files if not os.path.isfile(xmfa)]
        if missing:
            raise FileNotFoundError(
                "{n} of {m} alignment files were not found in {tmpdir}, for example {first}".format(
                    n=len(missing), m=len(xmfa_files), tmpdir=self.tmpdir, first=missing[0]
                )
            )
        if references is not None and len(references) != len(xmfa_files):
            raise ValueError(
                "{n} reference names were given for {m} alignment files".format(
                    n=len(references), m=len(xmfa_files)
                )
            )

    def start_snp_workers(self, xmfa_obj, xmfa_files, references, queues):
        """one process per alignment file, each running find_snps into the three queues"""
        jobs = []
        for enum, xmfa_file in enumerate(xmfa_files):
            reference = references[enum] if references is not None else None
            p = _MP_CTX.Process(
                target=self.find_snps,
                args=(
                    xmfa_obj,
                    xmfa_file,
                    queues["SNPS"],
                    queues["SNP_info"],
                    queues["called_snps"],
                    reference,
                ),
            )
            p.start()
            jobs.append(p)
            sleep(
                0.05
            )  ## A short sleep to make sure all threads do not initiate access to the database file simultanously
        return jobs

    def collect_snp_queues(self, jobs, n_files, queues):
        """Parse output queues from jobs continuously, until every worker sent its finish signal
        on every queue, all workers are gone, or the queues stayed silent for
        queue_idle_timeout seconds. Returns the site states, the result rows, the derived
        canSNPs, the finish signals per queue, the failure reports and whether the idle timeout
        ended the loop."""
        SNPS = {}
        SNP_info = []
        called_snps = []
        sinks = {
            "SNPS": lambda item: SNPS.__setitem__(item[0], item[1]),
            "SNP_info": SNP_info.append,
            "called_snps": called_snps.append,
        }
        finish_signals = {name: 0 for name in queues}  # how many workers sent their finish signal per queue
        failed_reports = []  ## workers that reported a failed SNP calling, they never count as finished (issue #50)
        idle_timeout_hit = (
            False  ## the loop ended because the queues went silent, see the join below (issue #51)
        )
        """the timeout used to be total wall clock time: a run with more alignments than can
			be parsed in five minutes stopped collecting on its own and typed the sample from
			partial data. It is an idle timeout now, a working worker may take as long as it
			needs, and only a queue that stays silent while no process is alive ends the loop
			(the loop also used to spin at full core between the empty queue checks)"""
        max_idle_seconds = self.queue_idle_timeout  ## 5 minutes without a single queue item, by default
        last_activity = time()  # "tic-toc" clock-sound
        while True:
            queues_had_data = False
            for name, queue in queues.items():  ## SNPS, SNP_info and called_snps, in this order
                for tmp_data in drain_queue(queue):
                    queues_had_data = True
                    if isinstance(tmp_data, str) and tmp_data.find("XMFA_obj_failed_worker_") != -1:
                        failed_reports.append(tmp_data)
                    elif isinstance(tmp_data, str) and tmp_data.find("XMFA_obj_finish_worker_") != -1:
                        finish_signals[name] += 1
                        logger.info(
                            "Output queue for '{name}' finished for reference {reference}".format(
                                name=name, reference=tmp_data.split("_")[-1]
                            )
                        )
                    else:
                        sinks[name](tmp_data)
            # check if finished (all xmfa files has returned the "finish worker" in all output queues)
            if all(signals >= n_files for signals in finish_signals.values()):
                logger.info("All output queues finished!")
                break
            if queues_had_data:  ## still delivering, the clock restarts (issue #190)
                last_activity = time()
                continue
            """nothing arrived this round: keep waiting while any worker is alive, and stop
				either when they are all gone or when the queues have been silent too long"""
            alive = [job for job in jobs if job.is_alive()]
            if not alive:
                break
            if time() - last_activity > max_idle_seconds:
                logger.error(
                    "No queue output for {seconds} seconds while {n} SNP calling process(es) were still running".format(
                        seconds=max_idle_seconds, n=len(alive)
                    )
                )
                idle_timeout_hit = True
                break
            sleep(0.1)
        return SNPS, SNP_info, called_snps, finish_signals, failed_reports, idle_timeout_hit

    def stop_snp_workers(self, jobs, idle_timeout_hit):
        """Wait until processes terminated (their output should already have been processed in the
        queues). The wait is bounded: joining forever is what made the whole command hang when one
        SNP calling worker stalled, which is what "software hang with a large custom SNP database"
        looked like (issue #41). Stuck workers are stopped here, and the incomplete result check
        turns the run into a reported failure instead of a silent freeze. Once the idle timeout had
        already called the run stuck, waiting the full join timeout on top of the idle wait only
        made one stalled sample cost seven minutes before --keep_going moved on, so the grace period
        after a silent queue is short (issue #51)."""
        join_grace = 10 if idle_timeout_hit else self.worker_join_timeout
        for job in jobs:
            job.join(timeout=join_grace)
        stalled = [job for job in jobs if job.is_alive()]
        if stalled:
            logger.error(
                "Stopping {n} SNP calling process(es) that were still running {seconds} seconds after the queues went silent".format(
                    n=len(stalled), seconds=join_grace
                )
            )
            for job in stalled:
                job.terminate()
            for job in stalled:
                job.join(timeout=10)
                if job.is_alive():
                    job.kill()

    def check_snp_reports(self, xmfa_files, finish_signals, failed_reports):
        """the sample is refused when an alignment failed or did not report all its SNPs"""
        """a worker whose parse failed mid-alignment used to send normal finish signals, so the
			sample was typed from a half-read alignment; the failure signal is its own report now
			and the run refuses the sample instead (issue #50)"""
        if failed_reports:
            reports = sorted(set(failed_reports))
            raise CanSNPer2Error(
                "{n} of {m} alignments failed during SNP calling ({reports}), refusing to type from a half-read alignment".format(
                    n=len(reports), m=len(xmfa_files), reports="; ".join(reports)
                )
            )
        """a worker that died before sending its finish signals used to leave the sample typed
			from whatever had arrived; an incomplete alignment set is an error now (issue #190)"""
        answered = min(finish_signals.values())
        if answered < len(xmfa_files):
            raise CanSNPer2Error(
                "Only {n} of {m} alignments reported their SNPs ({files}), refusing to type from partial data".format(
                    n=answered,
                    m=len(xmfa_files),
                    files=", ".join([os.path.basename(xmfa) for xmfa in xmfa_files[:3]]),
                )
            )

    def sample_name(self, path):
        """the sample name of a query file: its file name without the last extension, and without
        .gz before it; for reads the name ReadInput gave the sample"""
        if path in self.read_samples:
            return self.read_samples[path].name
        name = os.path.basename(path)
        if name.lower().endswith(".gz"):  ## x.fna.gz is sample x, as x.fna (#95)
            name = name[:-3]
        return name.rsplit(".", 1)[0]

    def is_read(self, query):
        """True when the query is a read sample"""
        return query in self.read_samples

    def query_files(self, query):
        """the input files of a query: the assembly, or the read file(s) of a read sample"""
        if query in self.read_samples:
            return tuple(self.read_samples[query].files)
        return (query,)

    def query_digest(self, query):
        """sha256 of the query: of the file, or for two read files of their two sha256 sums"""
        files = self.query_files(query)
        if len(files) == 1:
            return self.file_sha256(files[0])
        return hashlib.sha256(" ".join(self.file_sha256(f) for f in files).encode()).hexdigest()

    def resolve_read_input(self, queries):
        """The read samples of the run, from --samplesheet or from the query files when they are
        reads; returns the queries, with each read sample standing for its first read file.
        Assemblies are returned unchanged. A run types reads or assemblies: they take
        different settings and are compared differently, so both in one run is refused."""
        if self.samplesheet:
            if queries:
                raise CanSNPer2Error("Give the read files in --samplesheet or as query arguments, not both")
            try:
                samples = read_samplesheet(self.samplesheet, self.platform, self.detected_platform)
            except (ReadInputError, OSError) as e:
                raise CanSNPer2Error(str(e))
        else:
            kinds = {q: input_kind(q) for q in queries}
            reads = [q for q in queries if kinds[q] in ("reads", "alignment")]
            if not reads:
                return list(queries)
            if len(reads) != len(queries):
                others = [q for q in queries if kinds[q] not in ("reads", "alignment")]
                raise CanSNPer2Error(
                    "reads and assemblies cannot be typed in one run: {n} read file(s) and {m} other file(s) were given ({files}); type them in separate runs".format(
                        n=len(reads), m=len(others), files=listing(others)
                    )
                )
            """a BAM or CRAM file is one sample of reads mapped already; the FASTQ files are
				paired; the samples keep the order of the query files"""
            fastq = [q for q in reads if kinds[q] == "reads"]
            try:
                samples = pair_read_files(fastq, self.platform, self.detected_platform) if fastq else []
            except ReadInputError as e:
                raise CanSNPer2Error(str(e))
            samples += [self.alignment_sample(q) for q in reads if kinds[q] == "alignment"]
            position = {q: i for i, q in enumerate(queries)}
            samples.sort(key=lambda sample: position[sample.files[0]])
        self.alignment_input = set(self.check_alignment_input(samples))
        self.read_samples = {sample.files[0]: sample for sample in samples}
        for sample in samples:
            if sample.platform not in self.read_mappers:
                self.read_mappers[sample.platform] = ReadMapper(
                    platform=sample.platform, threads=self.threads, **self.read_options
                )
        for sample in samples:
            if sample.files[0] in self.alignment_input and sample.platform not in self.alignment_mappers:
                """every read of a BAM or CRAM file is counted: max_reads=0 in the settings line"""
                options = dict(self.read_options, max_reads=0)
                self.alignment_mappers[sample.platform] = ReadMapper(
                    platform=sample.platform, threads=self.threads, **options
                )
        self.aligner = self.mapper_of(samples[0].files[0])
        self.check_platforms(samples)
        for platform, mapper in sorted(self.read_mappers.items()):
            max_reads = int(mapper.setting("max_reads"))
            logger.info(
                "{p} reads: {n} of each sample are mapped, with {t} thread(s) per sample".format(
                    p=platform,
                    n="the first {m} reads (read pairs for paired-end reads)".format(m=max_reads)
                    if max_reads > 0
                    else "all reads",
                    t=mapper.threads,
                )
            )
        if self.mask:
            logger.warning(
                "--mask is not used for reads: it leaves out canSNPs near the ends of assembly alignments, while read ends are filtered by base quality"
            )
        return [sample.files[0] for sample in samples]

    def detected_platform(self, path, kind=None):
        """the platform the reads of a file look like (ReadPlatform), read once per file"""
        if path not in self.platform_detections:
            self.platform_detections[path] = detect_platform(path, kind or input_kind(path))
        return self.platform_detections[path]

    def alignment_sample(self, path):
        """the read sample of a BAM or CRAM file: one file, and with --platform auto the
        platform the file says it holds (#96, #119)"""
        platform, detection = self.platform, None
        if platform == AUTO:
            detection = self.detected_platform(path, "alignment")
            platform = detection.platform or DEFAULT_PLATFORM
        return ReadSample(alignment_sample_name(path), [path], platform, detection)

    def check_platforms(self, samples):
        """the platform of each read sample against the platform its reads look like: the
        platform in effect is not changed here, a sample whose reads disagree with it is
        warned about, and a file without usable base qualities is pointed at --min-baseq (#119)"""
        for sample in samples:
            path = sample.files[0]
            detection = self.detected_platform(path, "alignment" if path in self.alignment_input else "reads")
            if detection.platform is None:
                if self.platform == AUTO:
                    logger.warning(
                        "{name}: the platform of its reads could not be told from the file, "
                        "{p} was used; give --platform to set it".format(name=sample.name, p=sample.platform)
                    )
                continue
            if detection.platform != sample.platform:
                logger.warning(
                    "{name}: the reads look like {d} ({why}) but platform {p} is in effect, which "
                    "maps them with another minimap2 preset and other thresholds; pass --platform {d}, "
                    "or --platform auto to use the platform of each sample".format(
                        name=sample.name, d=detection.platform, why=describe(detection), p=sample.platform
                    )
                )
            min_baseq = int(self.mapper_of(path).setting("min_baseq"))
            if detection.mean_baseq is not None and detection.mean_baseq < NO_BASEQ and min_baseq > 0:
                logger.warning(
                    "{name}: its reads carry no base qualities (mean {q:.1f}) and min_baseq={b} "
                    "discards every base of them; pass --min-baseq 0".format(
                        name=sample.name, q=detection.mean_baseq, b=min_baseq
                    )
                )

    def check_alignment_input(self, samples):
        """the samples given as a BAM or CRAM file: one file each, and not with --local-references,
        which maps the reads again; --max-reads does not apply to them"""
        alignment = [s for s in samples if any(input_kind(f) == "alignment" for f in s.files)]
        for sample in alignment:
            if len(sample.files) != 1:
                raise CanSNPer2Error(
                    "{name}: a BAM or CRAM file is a sample of its own, give it as reads1 without reads2".format(
                        name=sample.name
                    )
                )
        if alignment and self.local_references:
            raise CanSNPer2Error(
                "--local-references maps the reads again to a genome closer to the sample and needs the "
                "reads; it cannot be used with BAM or CRAM input ({files})".format(
                    files=listing([s.files[0] for s in alignment])
                )
            )
        if alignment and self.read_options.get("max_reads") is not None:
            logger.warning(
                "--max-reads is not applied to BAM or CRAM input: every read in the file is counted"
            )
        return [s.files[0] for s in alignment]

    def mapper_of(self, query):
        """the read mapper of a read sample: of its platform, and for a BAM or CRAM file the one
        that counts every read"""
        platform = self.read_samples[query].platform
        if query in self.alignment_input:
            return self.alignment_mappers[platform]
        return self.read_mappers[platform]

    def provisional_call(self, states, called):
        """the call of the tree walk for states, without writing anything; "NA" without a call"""
        result = self.create_tree(
            states,
            self.query_name + "_provisional",
            called,
            False,
            min_required_hits=self.min_required_hits,
            strictness=self.strictness,
        )
        if isinstance(result, tuple) and result[0] and result[0][2][0]:
            return result[0][1]
        return "NA"

    def local_reference_rounds(self, q, site_rows, database):
        """Further rounds of a read sample against a local reference (LocalReferences): from the
        call of the counts so far, the walk down the tree (descend) chooses a representative
        genome, by the counts where they point to one subtree and by a screen of a read
        subsample against one representative per subtree where they do not; the canSNPs are
        lifted to it, the reads are mapped to it and the counts merged. Repeats while the
        chosen genome changes, at most local_rounds times. Returns the merged site rows and
        what was done, {"genome", "node", "share", "rounds", "screens"}, or None when no
        round was made."""
        sample = self.read_samples[q]
        mapper = self.aligner
        done = None
        chosen = set()
        fetcher = self.local_fetcher
        fetched_before = len(fetcher.fetched) if fetcher is not None else 0
        screens_made = []
        cache_dir = os.path.join(self.refdir, LOCAL_FOLDER, "lift")
        if not os.access(os.path.join(self.refdir, LOCAL_FOLDER), os.W_OK):
            cache_dir = os.path.join(self.tmpdir, "lift")
        """the screen and lift files of this sample, apart from those of samples that --jobs types
			at the same time (#100)"""
        scratch = os.path.join(self.tmpdir, "local_{name}".format(name=sample.name))
        os.makedirs(scratch, exist_ok=True)
        for round_number in range(1, self.local_rounds + 1):
            states, _info, called = states_from_rows(site_rows)
            call = self.provisional_call(states, called)
            gaps = open_canSNPs(database, call, site_rows)
            if not gaps:
                """the call is settled: every canSNP on its path and of its children has data, which
					another genome does not change"""
                logger.info(
                    "{s}: {call} has data on its path and at its children, no local round".format(
                        s=sample.name, call=call
                    )
                )
                break
            found, missing = candidates(database, call, self.refdir)
            if missing and fetcher is None and not self.warned_missing_local:
                logger.warning(
                    "{n} representative genome(s) of the scheme have no file in {folder} and are not used as local references; "
                    "fetch them with cansnper2 ref get -d {db} -o {refdir} --local-references, or type with --fetch-local".format(
                        n=len(missing),
                        folder=os.path.join(self.refdir, LOCAL_FOLDER),
                        db=self.database,
                        refdir=self.refdir,
                    )
                )
                self.warned_missing_local = True
            if not found and not (fetcher is not None and missing):
                logger.info("{s}: no local reference below {call}".format(s=sample.name, call=call))
                break

            def screen_fn(genomes):
                """the screen maps fewer reads than the typing, not more"""
                max_reads = int(mapper.setting("max_reads"))
                n_reads = min(self.screen_reads, max_reads) if max_reads > 0 else self.screen_reads
                return screen(
                    sample.files,
                    genomes,
                    preset=PLATFORMS[mapper.platform]["preset"],
                    n_reads=n_reads,
                    tmpdir=scratch,
                    threads=mapper.threads,
                    minimap2=mapper.executable(),
                )

            local, steps = descend(database, call, self.refdir, site_rows, screen_fn, fetch=fetcher)
            if local is None:
                logger.info(
                    "{s}: the screened reads matched none of the local references below {call}".format(
                        s=sample.name, call=call
                    )
                )
                break
            screened = [st for st in steps if st["how"] == "screen"]
            share = screened[-1]["share"] if screened else 1.0
            logger.info(
                "{s}: local reference {g} ({n}), reached from {call} in {k} step(s), {m} by screen; canSNPs without data: {gaps}".format(
                    s=sample.name,
                    g=local.genome,
                    n=local.node,
                    call=call,
                    k=len(steps),
                    m=len(screened),
                    gaps=", ".join(gaps[:10]),
                )
            )
            screens_made.extend(screened)
            if local.genome in chosen:
                break
            chosen.add(local.genome)
            best = (local.genome, share)
            lifts = {}
            for ref in self.get_references():
                ref_name = ref.rsplit(".", 1)[0]
                snps = self.reference_snps.get(ref_name, [])
                if snps:
                    lifts[ref_name] = lift(
                        os.path.join(self.refdir, ref), local.path, snps, cache_dir, scratch
                    )
            if not self.local_reference_fits(database, local, lifts):
                logger.warning(
                    "{s}: the canSNP bases of {g} do not type it to its own node {n}, it is not used as local reference".format(
                        s=sample.name, g=local.genome, n=local.node
                    )
                )
                break
            output = os.path.join(
                self.tmpdir, "{g}_{s}.local{r}.pileup".format(g=local.genome, s=sample.name, r=round_number)
            )
            sites = [
                (snp_id, lf.contig, lf.position, "", "")
                for lifted in lifts.values()
                for snp_id, lf in lifted.items()
            ]
            write_sites_bed(output + ".sites.bed", sites)
            if not (self.skip_alignment and os.path.isfile(output)):
                with open(
                    os.path.join(self.logdir, "{g}_{s}.local.log".format(g=local.genome, s=sample.name)), "w"
                ) as log:
                    status = subprocess.run(
                        mapper.command(local.path, sample.files, output), stdout=log, stderr=STDOUT
                    ).returncode
                if status != 0:
                    raise CanSNPer2Error(
                        "mapping the reads of {s} to the local reference {g} failed (exit code {c}), see the log in {logdir}".format(
                            s=sample.name, g=local.genome, c=status, logdir=self.logdir
                        )
                    )
            second = []
            for ref_name, lifted in lifts.items():
                reader = mapper.reader(database=database, lift=lifted, source=local.genome)
                reader.counts_file = output + "." + ref_name + ".counts"
                reader.run(output, reference=ref_name)
                second.extend(read_site_counts(reader.counts_file))
            site_rows = merge_counts(site_rows, second, mapper.setting("min_depth"))
            done = {
                "genome": local.genome,
                "node": local.node,
                "share": best[1],
                "rounds": round_number,
                "screens": done["screens"] + len(screened) if done else len(screened),
            }
            logger.info(
                "{s}: round {r} against the local reference {g} ({n}), {share:.0%} of the screened bases".format(
                    s=sample.name, r=round_number + 1, g=local.genome, n=local.node, share=best[1]
                )
            )
        self.sample_fetched = len(fetcher.fetched) - fetched_before if fetcher is not None else 0
        for st in unsettled_splits(screens_made, site_rows):
            """judged on the final counts: a close screen between sibling genomes whose canSNPs then
				separate them (chosen derived, other ancestral) is expected and not reported"""
            logger.warning(
                "{s}: the screen gave {a:.0%} and {b:.0%} of the matched bases to {n} and {o}, and the counts at "
                "their canSNPs do not separate them ({n}: {sn}, {o}: {so}); the sample may hold more than one strain, or lie between them".format(
                    s=sample.name,
                    n=st["node"],
                    o=st["runner_up_node"],
                    a=st["share"],
                    b=st["runner_up"],
                    sn=self._state_of(site_rows, st["node"]),
                    so=self._state_of(site_rows, st["runner_up_node"]),
                )
            )
        return site_rows, done

    @staticmethod
    def _state_of(site_rows, name):
        for row in site_rows:
            if row["Name"] == name:
                return row["state"]
        return "no canSNP"

    def local_reference_fits(self, database, local, lifts):
        """True when the local genome carries the derived base at more of the lifted canSNPs on the
        path from the root to its own node than the ancestral base: a genome on another branch
        than its place in the scheme (a wrong accession, a mislabelled genome) would carry the
        reads to wrong bases. A tree call of its bases is not enough: a short path gives no
        call, and no call cannot tell a wrong genome from a right one"""
        path = set(node_path(database, local.node))
        derived = ancestral = 0
        for lifted in lifts.values():
            for snp_id, lf in lifted.items():
                if snp_id in path:
                    if lf.base == self.derived_base(snp_id):
                        derived += 1
                    else:
                        ancestral += 1
        return derived > ancestral

    def derived_base(self, snp_id):
        """the derived base of a typed canSNP"""
        if not hasattr(self, "_derived"):
            self._derived = {row[0]: row[4] for rows in self.reference_snps.values() for row in rows}
        return self._derived.get(snp_id)

    def collect_site_counts(self, alignment_files):
        """the site count rows of a read sample, from the .counts file the reader wrote next to
        each pileup"""
        rows = []
        for path in alignment_files:
            if os.path.isfile(path + ".counts"):
                rows.extend(read_site_counts(path + ".counts"))
        return rows

    def sample_output(self, name, suffix):
        """path of a per-sample output inside the samples subfolder of --outdir; the folder
        is created here, when the first file actually goes in"""
        path = "{results}/{name}{suffix}".format(results=self.results_dir, name=name, suffix=suffix)
        if not os.path.isdir(self.results_dir):
            os.makedirs(self.results_dir, exist_ok=True)
        return path

    def sample_output_exists(self, name, suffix):
        """existence check without creating anything (reuse detection)"""
        return os.path.exists(
            "{results}/{name}{suffix}".format(results=self.results_dir, name=name, suffix=suffix)
        )

    def check_sample_names(self, queries):
        """Every result file, alignment and summary row is named after the sample, so two
        different query files with the same file name (a/x.fasta and b/x.fasta) were typed as
        one sample: the second was skipped as already done and reported with the call of the
        first. Different files with the same name stop the run before anything is aligned;
        the same file given twice is typed once."""
        unique, seen, clashes = [], {}, {}
        for q in queries:
            name = self.sample_name(q)
            if not name:
                raise CanSNPer2Error(
                    "{q} gives an empty sample name (samples are named after the file name without its extension); rename the file".format(
                        q=q
                    )
                )
            if name == "summary" and self.summary and self.save_tree:
                raise CanSNPer2Error(
                    "{q} gives the sample name summary, whose tree would overwrite the summary tree of --summary; rename the file".format(
                        q=q
                    )
                )
            real = os.path.realpath(q)
            if name in seen:
                if seen[name] == real:
                    logger.warning("{q} is given more than once, it is typed once".format(q=q))
                    continue
                clashes.setdefault(name, [seen[name]]).append(real)
                continue
            seen[name] = real
            unique.append(q)
        if clashes:
            raise CanSNPer2Error(
                "Samples are named after their file name, which must be unique: {clashes}; rename one or type them into separate --outdir".format(
                    clashes="; ".join(
                        "{name} = {files}".format(name=name, files=", ".join(files))
                        for name, files in clashes.items()
                    )
                )
            )
        return unique

    def query_record(self):
        """the file next to the alignments of the current sample that records the sha256 of its query"""
        return os.path.join(self.tmpdir, "{name}.query_sha256".format(name=self.query_name))

    def check_alignment_query(self, q):
        """--skip_alignment finds the alignments by sample name only, so a different file with the same
        name was typed from them. Alignments from versions that did not record their query are
        read as before."""
        record = self.query_record()
        if not os.path.isfile(record):
            logger.info(
                "{tmpdir} does not record which query {name} was aligned from (older version)".format(
                    tmpdir=self.tmpdir, name=self.query_name
                )
            )
            return
        with open(record) as handle:
            recorded = handle.read().strip()
        if recorded != self.query_sha256:
            raise CanSNPer2Error(
                "the alignments of {name} in {tmpdir} were made from a different query file; align {q} again without --skip-alignment".format(
                    name=self.query_name, tmpdir=self.tmpdir, q=q
                )
            )

    def file_sha256(self, path):
        digest = hashlib.sha256()
        with open(path, "rb") as fin:
            for block in iter(lambda: fin.read(1 << 20), b""):
                digest.update(block)
        return digest.hexdigest()

    def result_trailer(self, resultfile):
        """The lines that follow the table of a result file, without their "# " prefix. They are
        written as # comment lines, so a table reader that skips comments reads the table;
        result files of earlier versions wrote them without the #, and are read the same way"""
        with open(resultfile) as handle:
            for row in handle:
                if row.startswith("#"):
                    row = row[1:].lstrip(" ")
                yield row

    def read_result_source(self, resultfile):
        """(path, sha256) of the query a result file was made from, (None, None) for result
        files from versions that did not record it"""
        for row in self.result_trailer(resultfile):
            if row.startswith("Query file:"):
                words = row.split(":", 1)[1].split()
                sha = next((w.split(":", 1)[1] for w in words if w.startswith("sha256:")), None)
                path = " ".join(w for w in words if not w.startswith("sha256:")) or None
                return path, sha
        return None, None

    def query_source_line(self, query):
        """the trailer line that records which input a result file was made from"""
        return "Query file: {path} sha256:{sha}".format(
            path=" ".join(os.path.abspath(f) for f in self.query_files(query)), sha=self.query_sha256
        )

    def settings_line(self):
        """the trailer line that records the database and the settings a result was made with:
        a result file from another database or another threshold was reused without a word"""
        if getattr(self, "_database_sha256", None) is None:
            self._database_sha256 = self.file_sha256(self.database)
        line = "Typing settings: database sha256:{sha} min_required_hits={hits} strictness={strict} mask={mask}".format(
            sha=self._database_sha256, hits=self.min_required_hits, strict=self.strictness, mask=self.mask
        )
        if self.competing_margin:
            """a chosen path is a call that the default settings leave NA, so a result made
				with it must not be reused for a run without it; the word is left out when the
				option is off, so that results of earlier runs are still reused (#91)"""
            line += " competing_margin={margin}".format(margin=self.competing_margin)
        if not isinstance(self.aligner, ReadMapper):
            """the aligner changes the alignments and so the call: a result made with another
				aligner was reused without a word (minimap2 became the default in 2.6.0)"""
            line += " aligner={name}".format(name=self.aligner.name)
        if isinstance(self.aligner, ReadMapper):
            """read thresholds change the call as much as the others"""
            line += " " + self.aligner.settings()
            if self.local_references:
                line += " local_references=on local_rounds={n}".format(n=self.local_rounds)
        return line

    def run_info(self):
        """What the result pages and snps_summary.txt record about the run: the CanSNPer2
        version, the date, the database file and its sha256, the scheme and reference genomes
        of the database, the aligner and the typing settings"""
        if getattr(self, "_run_info", None) is None:
            info = database_provenance(self.database)
            if getattr(self, "_database_sha256", None) is None:
                self._database_sha256 = self.file_sha256(self.database)
            info.update(
                {
                    "version": __version__,
                    "date": getattr(self, "run_date", None)
                    or datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
                    "database": os.path.basename(self.database),
                    "database_sha256": self._database_sha256,
                    "aligner": self.aligner.name,
                    "min_required_hits": self.min_required_hits,
                    "strictness": self.strictness,
                    "mask": self.mask,
                    "competing_margin": self.competing_margin,
                    "save_tree": bool(self.save_tree),
                    "snp_files": bool(self.export),
                }
            )
            if self.read_mappers:
                """the read thresholds change a call as much as the settings above: one line per
					platform of the run, as the settings line of the result files gives them (#99)"""
                info["read_settings"] = [
                    mapper.settings()
                    + (
                        " local_references=on local_rounds={n}".format(n=self.local_rounds)
                        if self.local_references
                        else ""
                    )
                    for _platform, mapper in sorted(self.read_mappers.items())
                ]
            self._run_info = info
        return self._run_info

    def read_result_settings(self, resultfile):
        """the settings line of a result file, None for files from versions that did not record it"""
        for row in self.result_trailer(resultfile):
            if row.startswith("Typing settings:"):
                return row.rstrip("\n")
        return None

    def read_result_support(self, resultfile):
        """the support of the call of a result file, "found/expected" of its "Final SNP:" line,
        NA when the line has none (a sample that was not called). Result files before 2.6.0
        give only "found/depth", which is read instead; it differs from the support when the
        path has label nodes"""
        if os.path.isfile(resultfile):
            for row in self.result_trailer(resultfile):
                if row.startswith("Final SNP:") and "found/depth:" in row:
                    if row.split(":", 1)[1].split()[0] == "NA":
                        return "NA"
                    key = "found/expected:" if "found/expected:" in row else "found/depth:"
                    return row.split(key, 1)[1].split()[0]
        return "NA"

    def read_result_file(self, resultfile):
        """Read the final SNP and the SNP path from a sample's result file, used for samples
        skipped because their result file already exists. The final SNP is read from the
        "Final SNP:" line, not from the last SNP of the path: that last SNP is exactly the
        one that can have failed its check, which made the summary disagree with the
        per-sample file (issue #36). An empty or missing file reads as NA/NA (issue #35
        makes empty NA files possible)"""
        final_snp = "NA"
        snp_path = "NA"
        if os.path.isfile(resultfile):
            for row in self.result_trailer(resultfile):
                if row.startswith("SNP path:"):
                    path = row.split(":", 1)[1].strip()
                    if path and path != "NA":
                        snp_path = path
                elif row.startswith("Final SNP:"):
                    final_snp = row.split(":", 1)[1].strip().split()[0]
        return final_snp, snp_path

    def print_summary(self):
        """Create summary file and tree. Every sample of the run is listed, NA included, matching
        what the run reported on stdout: the old summary only contained samples that had a
        final SNP, silently omitting the rest of the run (issue #24). The file starts with #
        lines on the run (version, date, database, scheme, settings), followed by the header
        row "sample final_snp support snp_path" and one tab separated row per sample; support
        is found/n, the derived SNPs on the SNP path out of the SNPs on it, NA when the
        sample was not called"""
        summarypath = "{outdir}/snps_summary.txt".format(outdir=self.outdir)
        final_snps = set()
        with open(summarypath, "w") as summaryout:
            for line in provenance_lines(self.run_info()):
                print("# " + line, file=summaryout)
            print("\t".join(["sample", "final_snp", "support", "snp_path"]), file=summaryout)
            for q in self.query:
                name = self.sample_name(q)
                if name in self.reused:
                    resultfile = self.sample_output(name, "_snps.txt")
                    final_snp, snp_path = self.read_result_file(resultfile)
                    support = self.read_result_support(resultfile)
                else:
                    final_snp = self.typed.get(name, "NA")
                    snp_path = self.result_paths.get(name, "NA")
                    support = self.sample_supports.get(name, "NA") if final_snp != "NA" else "NA"
                print(
                    "{name}\t{final_snp}\t{support}\t{snp_path}".format(
                        name=name, final_snp=final_snp, support=support, snp_path=snp_path
                    ),
                    file=summaryout,
                )
                if final_snp != "NA":
                    final_snps.add(final_snp)

        """Print summary tree showing all unique SNPs in the final tree"""
        self.create_tree(
            [], "summary", final_snps, True, min_required_hits=self.min_required_hits, summary=True
        )

    def add_sample_report(
        self,
        name,
        severity,
        final_snp,
        snp_path,
        reasons,
        states=None,
        called=None,
        edge=None,
        no_data=None,
        support="NA",
        path_no_data=None,
        path_snps=None,
        reused=False,
    ):
        """one row of the results dashboard: what the sample became, why a manual look may be
        wanted, and the SNP states the embedded tree paints when it is selected. support is
        found/n, the derived SNPs on the SNP path out of the SNPs on it (NA when not called),
        path_no_data the SNPs on the SNP path without alignment data and path_snps the SNP
        path with the bases of each SNP (NewickTree.path_details); reused marks a sample whose
        result was taken from an earlier run (#117)"""
        self.sample_reports[name] = {
            "name": name,
            "severity": severity,
            "final": final_snp,
            "path": snp_path,
            "reasons": list(reasons),
            "states": dict(states or {}),
            "called": list(called or []),
            "edge": sorted(edge or []),
            "no_data": sorted(no_data or []),
            "support": support,
            "path_no_data": list(path_no_data or []),
            "reused": reused,
        }
        if path_snps is not None:
            self.sample_reports[name]["path_snps"] = list(path_snps)

    def relative_output(self, path):
        """a path in --outdir, relative to it, as the JSON results give it"""
        return os.path.relpath(path, self.outdir)

    def write_sample_json(self, q, reads_line):
        """samples/<sample>.json, from the sample report and the lines of the result files (#97)"""
        name = self.query_name
        path = self.sample_output(name, ".json")
        result_files = {
            "snps": self.relative_output(self.sample_output(name, "_snps.txt")),
            "not_called": self.relative_output(self.sample_output(name, "_not_called.txt")),
        }
        if reads_line is not None:
            result_files["site_counts"] = self.relative_output(self.sample_output(name, "_site_counts.tsv"))
        document = ResultJSON.sample_document(
            self.sample_reports[name],
            self.run_info(),
            self.settings_line(),
            self.query_files(q),
            self.query_sha256,
            "reads" if self.is_read(q) else "assembly",
            reads_line,
            result_files,
            competing=self.sample_competing.get(name, []),
        )
        ResultJSON.write_json(path, document)
        self.sample_json[name] = self.relative_output(path)

    def write_run_json(self):
        """run.json: the run and one entry per sample, as summary.html lists them (#97); with
        --summary also cansnper2_mqc.tsv, a MultiQC custom content table"""
        reports = [self.sample_reports[name] for name in self.sample_reports]
        sample_files = dict(self.sample_json)
        for name in self.reused:
            """a reused sample keeps the JSON file of the run that typed it"""
            path = self.sample_output(name, ".json")
            if os.path.isfile(path):
                sample_files[name] = self.relative_output(path)
        counts = {"samples": len(reports)}
        for status in ("clean", "review", "not called", "failed"):
            counts[status] = sum(1 for report in reports if report.get("severity") == status)
        """reused counts the samples taken from an earlier run, whatever their status (#117)"""
        counts["reused"] = sum(1 for report in reports if report.get("reused"))
        info = self.run_info()
        ResultJSON.write_json(
            os.path.join(self.outdir, "run.json"),
            ResultJSON.run_document(info, reports, sample_files, counts),
        )
        if self.summary:
            with open(os.path.join(self.outdir, "cansnper2_mqc.tsv"), "w") as out:
                out.write(ResultJSON.mqc_table(reports))

    def write_dashboard(self):
        """summary.html: the results overview for runs with many samples. The samples sit in a
        table with the ones that need a manual look first (failed, not called, calls that
        lean on the strictness tolerance over positions without data, calls whose path runs
        over SNPs flagged at an alignment edge); the database tree is embedded once and
        clicking a sample paints the tree with that sample's states, because the topology
        is the same for every sample"""
        if not self.sample_reports:
            return
        try:
            newickTree = NewickTree(
                self.database,
                "summary",
                self.outdir,
                min_required_hits=self.min_required_hits,
                strictness=self.strictness,
            )
        except ValueError as e:
            logger.warning("No results overview written: {error}".format(error=e))
            return
        try:
            dashboard = newickTree.write_dashboard(
                [self.sample_reports[name] for name in self.sample_reports],
                "{outdir}/summary.html".format(outdir=self.outdir),
                self.annotations,
                run_info=self.run_info(),
            )
        finally:
            newickTree.close()
        logger.info("Results overview: open {dashboard} in a browser".format(dashboard=dashboard))

    def run(self, database):
        """Run CanSNPer2. On a failure the run directory is removed unless --keep_temp is set; an
        unexpected error used to leave it behind."""
        try:
            return self._run(database)
        except BaseException:
            if not self.keep_temp:
                self.cleanup()
            raise

    def _run(self, database):
        """The typing run, in the steps of docs/method.md: the queries are prepared and checked
        (prepare_queries), each sample is typed (type_sample), and the run ends with the summary,
        the results overview and the clean-up (finish_run)."""
        logger.info("Running CanSNPer2 version-{version}".format(version=__version__))
        self.run_date = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
        if len(self.query) > 0 or self.samplesheet:
            self.prepare_queries()
            """ Create the reader of the alignment files; it connects to the database in the worker"""
            alignment_reader = self.aligner.reader(database=database, mask=self.mask, verbose=self.verbose)
            """Walk through the list of queries supplied"""
            if not self.skip_alignment:
                """the queries with a result from an earlier run are not aligned again (#117)"""
                earlier = (
                    0
                    if self.rerun
                    else sum(
                        1 for q in self.query if self.sample_output_exists(self.sample_name(q), "_snps.txt")
                    )
                )
                count = len(self.query) - earlier
                print(
                    "Run alignments for {queries} {noun} against the references in {refdir} using {program}{note}".format(
                        queries="{0} of {1}".format(count, len(self.query)) if earlier else count,
                        noun="query" if len(self.query) == 1 else "queries",
                        refdir=self.refdir,
                        program=self.aligner.name,
                        note="; {0} {1} a result from an earlier run".format(
                            earlier, "has" if earlier == 1 else "have"
                        )
                        if earlier
                        else "",
                    )
                )
            if self.jobs > 1 and len(self.query) > 1:
                self.type_in_parallel(database, alignment_reader)
            else:
                for q in self.query:  ## For each query file_path
                    alignment_reader = self.type_query(q, database, alignment_reader)
        self.finish_run()

    def type_query(self, q, database, alignment_reader):
        """Type one query, and handle its failure: the run stops, or with --keep-going the
        sample is reported as failed. Returns the reader of the alignment files, which is the
        mapper of the platform for a read sample."""
        try:
            self.query_name = self.sample_name(q)  ## get name of file and remove ending
            if self.is_read(q):
                """the mapper and the thresholds of the platform of this sample"""
                self.aligner = self.mapper_of(q)
                alignment_reader = self.aligner.reader(database=database, verbose=self.verbose)
            self.type_sample(q, database, alignment_reader)
        except Exception as e:
            """log the real failure before wrapping it, otherwise the cause is invisible (issue #121)"""
            logger.debug("Traceback for {file}".format(file=self.query_name), exc_info=True)
            logger.error("Error while processing {file}: {err}".format(file=self.query_name, err=e))
            self.not_typed[self.query_name] = "failed: {err}".format(err=e)
            if not self.keep_going:
                raise CanSNPer2Error(
                    "A query could not be typed and the run was stopped; use --keep-going to continue with the next query"
                ) from e
            logger.warning(
                "An error occured during processing of {file}, continuing!".format(file=self.query_name)
            )
            self.add_sample_report(
                self.query_name, "failed", "NA", "NA", ["processing failed: {err}".format(err=e)]
            )
        return alignment_reader

    ## what typing a sample records about it, per sample name; a worker of --jobs returns its
    ## entries and the run takes them over, in the order of the queries (#100)
    SAMPLE_STATE = (
        "typed",
        "not_typed",
        "skipped",
        "sample_reports",
        "result_paths",
        "sample_supports",
        "sample_json",
        "sample_competing",
    )

    def sample_state(self, name):
        """the entries the typing of sample name made"""
        state = {attr: getattr(self, attr)[name] for attr in self.SAMPLE_STATE if name in getattr(self, attr)}
        state["reused"] = name in self.reused
        return state

    def take_sample_state(self, name, state):
        """take over the entries of a sample typed in a worker"""
        for attr in self.SAMPLE_STATE:
            if attr in state:
                getattr(self, attr)[name] = state[attr]
        if state.get("reused"):
            self.reused.add(name)

    def type_in_parallel(self, database, alignment_reader):
        """--jobs: the samples are typed in worker processes, --jobs at a time. Each worker
        returns the entries of its sample, and they are taken over in the order of the queries,
        so that the summary, summary.html and run.json list the samples as a run of one job
        does. A sample that fails without --keep-going stops the run; samples already being
        typed in other workers are finished, the ones not started are not typed."""
        global _WORKER
        _WORKER = (self, database, alignment_reader)
        sys.stdout.flush()
        sys.stderr.flush()
        workers = min(self.jobs, len(self.query))
        logger.info("Typing {n} samples, {k} at a time (--jobs)".format(n=len(self.query), k=workers))
        with ProcessPoolExecutor(max_workers=workers, mp_context=_MP_CTX) as pool:
            futures = [pool.submit(_type_in_worker, q) for q in self.query]
            try:
                for future in futures:
                    outcome = future.result()
                    self.take_sample_state(outcome["name"], outcome["state"])
                    if outcome["hidden"] and LogSetup.console_filter is not None:
                        LogSetup.console_filter.hidden += outcome["hidden"]
                    if outcome["error"]:
                        raise CanSNPer2Error(outcome["error"])
            finally:
                for future in futures:
                    future.cancel()
                _WORKER = None

    def prepare_queries(self):
        """Resolve the queries of the run into samples and check them, the database and the
        reference folder once, before the first sample is aligned"""
        """A query list file (file paths, one per line) is read, see resolve_queries"""
        self.query = self.resolve_queries(self.query) if self.query else []
        """read files are grouped into samples (paired-end mates, or --samplesheet)"""
        self.query = self.resolve_read_input(self.query)
        self.query = self.check_sample_names(self.query)
        """a missing query used to be found only after the queries before it were aligned"""
        unusable = [q for q in self.query if not all(os.path.isfile(f) for f in self.query_files(q))]
        if unusable and not self.keep_going:
            shown = ", ".join(unusable[:5]) + (
                " and {n} more".format(n=len(unusable) - 5) if len(unusable) > 5 else ""
            )
            raise CanSNPer2Error(
                "{n} query file(s) were not found or are not files: {files}".format(
                    n=len(unusable), files=shown
                )
            )
        """the database and the reference folder are checked once, before the first sample"""
        self.check_start()
        """the aligner is checked only when a sample will be aligned: a run whose samples all have a
			result from an earlier run (made again for a summary, for example) needs no aligner"""
        if self.rerun or any(
            not self.sample_output_exists(self.sample_name(q), "_snps.txt") for q in self.query
        ):
            self.check_aligner()

    def type_sample(self, q, database, alignment_reader):
        """Type one sample (self.query_name): use the result of an earlier run, or align (map the
        reads), read the site states, call the final SNP, write the result files and record the
        outcome. An error is raised to _run, which decides whether the run goes on."""
        qfile = q.rsplit("/")[-1]  ## Remove path from query name
        if os.path.isdir(q):
            raise CanSNPer2Error("Input file: {qfile} is a directory, not a FASTA file".format(qfile=q))
        if not os.path.exists(q):
            raise FileNotFoundError("Input file: {qfile} was not found!".format(qfile=q))

        outputfile = self.sample_output(self.query_name, "_snps.txt")
        self.query_sha256 = self.query_digest(q)
        if os.path.exists(outputfile) and not self.rerun:
            self.reuse_result(outputfile)
            return
        logger.info("Running CanSNPer2 on {query}".format(query=qfile))
        alignment_files = self.align_sample(q)
        if (
            len(alignment_files) == 0
        ):  ## if keep going is set and the aligner exits with an error continue to next sequence
            self.report_no_alignments(q)
            return
        SNPS, SNP_info, called_snps = self.read_site_states(alignment_reader, q, qfile, alignment_files)
        """reads: the counts of every canSNP site, and the sites where no base reached the
			allele fraction, which suggest more than one strain in the sample"""
        (SNPS, SNP_info, called_snps), mixed, reads_line = self.read_counts(
            q, database, alignment_files, (SNPS, SNP_info, called_snps)
        )
        call = self.call_sample(SNPS, SNP_info, called_snps)
        if self.export:
            self.write_result_files(q, call, SNP_info, called_snps, reads_line)
        self.record_outcome(call, SNPS, SNP_info, called_snps, mixed)
        self.sample_competing[self.query_name] = call.competing
        if self.export:
            self.write_sample_json(q, reads_line)
        """Clean references to aligned xmfa files between queries if several was supplied"""
        self.alignment_files = []

    def reuse_result(self, outputfile):
        """The result file of the sample exists and --rerun is not given: it is used again when
        it was made from the same input with the same database and settings"""
        """a result is only used again when it was made from the same input: the
			name alone used to let a different genome with the same file name be
			reported with the old call"""
        old_path, old_sha = self.read_result_source(outputfile)
        if old_sha is not None and old_sha != self.query_sha256:
            raise CanSNPer2Error(
                "{outputfile} exists for a different input ({old}); use --rerun to replace it or choose another --outdir".format(
                    outputfile=outputfile, old=old_path or "unknown file"
                )
            )
        old_settings = self.read_result_settings(outputfile)
        if old_settings is not None and old_settings != self.settings_line():
            raise CanSNPer2Error(
                "{outputfile} was made with a different database or settings ({old}); use --rerun to replace it or choose another --outdir".format(
                    outputfile=outputfile, old=old_settings.split(":", 1)[1].strip()
                )
            )
        if old_sha is None:
            logger.info(
                "{outputfile} does not record its input (older version), it is used again as it is".format(
                    outputfile=outputfile
                )
            )
        logger.debug("{outputfile} already exists, its result is used".format(outputfile=outputfile))
        self.reused.add(self.query_name)
        old_final, old_path = self.read_result_file(outputfile)
        """the call of the earlier run is printed like a computed one (issue #78); the --rerun
			hint is given once at the end of the run (#117)"""
        print("{query}: {SNP} (earlier run)".format(query=self.query_name, SNP=old_final))
        restored = self.earlier_report(old_final)
        if restored is not None:
            """the sample is reported as the earlier run reported it: status, reasons and site
				states, so that it is counted under its status and drawn in the tree (#117)"""
            report, competing, date = restored
            report["reused"] = True
            report["earlier_run"] = date
            self.sample_reports[self.query_name] = report
            self.sample_competing[self.query_name] = competing
            return
        """a result without its sample JSON (made before 2.6.0) holds the call and the SNP path
			only, so the sample is listed without status and site states"""
        self.add_sample_report(
            self.query_name,
            "reused",
            old_final,
            old_path,
            [
                "result from an earlier run without its sample JSON, use --rerun to recompute it and see it in the tree"
            ],
            support=self.read_result_support(outputfile),
            reused=True,
        )

    def earlier_report(self, final_snp):
        """(report, competing paths, date) of the sample from the samples/<sample>.json of the
        run that typed it, or None when there is none, it cannot be read, or it does not belong
        to the result file: another input, or another final SNP"""
        path = self.sample_output(self.query_name, ".json")
        try:
            with open(path) as fin:
                document = json.load(fin)
            if document.get("format") != "cansnper2-sample":
                return None
            if (document.get("input") or {}).get("sha256") != self.query_sha256:
                return None
            if (document.get("final_snp") or "NA") != final_snp:
                return None
            report, competing = ResultJSON.report_from_sample(document)
        except (OSError, ValueError, KeyError, TypeError) as e:
            logger.debug("{path} is not used: {e}".format(path=path, e=e))
            return None
        report["name"] = self.query_name
        return report, competing, document.get("date")

    def align_sample(self, q):
        """Align the sample to every reference genome (map its reads), or with --skip-alignment
        list the alignments of an earlier run; returns the alignment files"""
        if not self.skip_alignment:  ### alignments made before (--skip_alignment) are only read
            logger.info("Run {program} alignments".format(program=self.aligner.name))

        """For each query fasta align to all CanSNP references the reference folder
			with --skip_alignment the align function only lists the alignment file paths
		"""
        if self.skip_alignment:
            self.check_alignment_query(q)
        alignment_files = self.align(q)
        logger.debug(alignment_files)
        if alignment_files and not self.skip_alignment:
            with open(self.query_record(), "w") as record:
                print(self.query_sha256, file=record)
        return alignment_files

    def report_no_alignments(self, q):
        """the aligner produced no alignments for the sample (with --keep-going): it is skipped"""
        logger.debug(
            "{program} exited with a non zero exit status, continue with next sample!".format(
                program=self.aligner.name
            )
        )
        logger.warning("{program} error skip {sample}".format(program=self.aligner.name, sample=q))
        self.skipped[self.query_name] = "{program} produced no alignments".format(program=self.aligner.name)
        self.add_sample_report(
            self.query_name,
            "failed",
            "NA",
            "NA",
            ["{program} produced no alignments for this sample".format(program=self.aligner.name)],
        )
        self.alignment_files = []

    def read_site_states(self, alignment_reader, q, qfile, alignment_files):
        """Read the alignments and find SNPs; returns SNPS (the state of each canSNP, for the tree),
        SNP_info (the rows of the result files) and called_snps (the derived canSNPs)"""
        logger.info("Find SNPs")
        """the query file maps the query coordinates of the alignments to its sequences when
			the staged copy named in the alignment header is gone (issue #23)"""
        alignment_reader.query_file = q
        try:
            return self.find_snps_multiproc(
                xmfa_obj=alignment_reader,
                xmfa_files=alignment_files,
                export=True,
                references=list(self.alignment_references),
            )
        except FileNotFoundError as e:
            """the message has to carry the reason: the default log level only shows
				warnings, and the folder that was searched is what the user needs (issue #176, #177).
				A sample without its alignments is a failed sample: it stops the run unless
				--keep_going is set, as other failures do, instead of being skipped quietly."""
            self.alignment_files = []
            raise CanSNPer2Error(
                "alignment files of {qfile} are missing: {error}".format(qfile=qfile, error=e)
            ) from e

    def read_counts(self, q, database, alignment_files, states):
        """For a read sample: the base counts at the canSNP sites, the rounds against local
        references, the mixed sites and the "Reads:" line, and the site count file. Returns the
        site states (replaced by those of the local reference when a round was made), the
        names of the mixed sites and the Reads line; for an assembly the states unchanged, []
        and None."""
        site_rows = self.collect_site_counts(alignment_files) if self.is_read(q) else None
        local_done = None
        if site_rows is not None and self.local_references:
            """further rounds against the genome of the scheme closest to the sample"""
            site_rows, local_done = self.local_reference_rounds(q, site_rows, database)
            if local_done:
                states = states_from_rows(site_rows)
        mixed = [row["Name"] for row in site_rows if row["state"] == "mixed"] if site_rows is not None else []
        reads_line = None
        if site_rows is not None:
            reads_line = self.reads_line(q, site_rows, mixed, local_done)
            if self.export:
                with open(self.sample_output(self.query_name, "_site_counts.tsv"), "w") as counts_out:
                    print("\t".join(SITE_COUNT_COLUMNS), file=counts_out)
                    for row in site_rows:
                        print("\t".join(row[c] for c in SITE_COUNT_COLUMNS), file=counts_out)
        return states, mixed, reads_line

    def reads_line(self, q, site_rows, mixed, local_done):
        """the "Reads:" line of the result file of a read sample"""
        """the median depth is over the sites with reads: with a distant reference many
			sites have none, and a median over all of them hid the depth of the rest"""
        depths = [int(row["depth"]) for row in site_rows if int(row["depth"]) > 0]
        line = "Reads: platform={p} files={n} sites_with_reads={k}/{t} median_depth={d:g} mixed_sites={m}".format(
            p=self.read_samples[q].platform,
            n=len(self.query_files(q)),
            k=len(depths),
            t=len(site_rows),
            d=statistics.median(depths) if depths else 0,
            m=len(mixed),
        )
        line += reads_line_fields(self.platform_detections.get(q))
        if self.local_references:
            conflicts = sum(1 for row in site_rows if row["state"] == "conflict")
            line += (
                " local_reference={g} local_node={n} screen_share={s:.2f} screens={k} local_rounds={r} conflicts={c}".format(
                    g=local_done["genome"],
                    n=local_done["node"],
                    s=local_done["share"],
                    k=local_done["screens"],
                    r=local_done["rounds"],
                    c=conflicts,
                )
                if local_done
                else " local_reference=none"
            )
            if self.local_fetcher is not None:
                line += " fetched={f}".format(f=self.sample_fetched)
        return line

    def call_sample(self, SNPS, SNP_info, called_snps):
        """Walk the tree with the site states of the sample and call the final SNP. Returns a
        SampleCall: the final SNP (NA without a call), the reason when there is none, the SNP path,
        the derived canSNPs outside it, the support and the lines and rows of the result files.
        Records the SNP path and the support of the sample."""
        """If file export is requested the result of each SNP position is written to the two
			result files after the call; the rows of the called SNPs are collected here"""
        if self.export:
            self.csnpdict = {snp[0]: snp for snp in SNP_info if snp[0] in called_snps}

        """Color the tree with the states of the sample and call the final SNP"""
        SNP = "NA"  ## Default message if SNP cannot be confirmed
        tree_result = self.create_tree(
            SNPS,
            self.query_name,
            called_snps,
            self.save_tree,
            min_required_hits=self.min_required_hits,
            strictness=self.strictness,
            snp_info=SNP_info,
            outdir=self.results_dir,
        )
        if not isinstance(
            tree_result, tuple
        ):  ## create_tree returns None when it only draws a summary tree, no SNP call to consume
            tree_result = (False, "No SNP call was produced.", [], [])
        final_snp, message, called, no_data_snps = tree_result
        """The SNP path of a confirmed call is the chain of the final SNP: the called SNPs from the
			root of the tree down to the final SNP. Derived SNPs that were called outside that chain
			(a competing branch) are not part of the path, they are listed in the dashboard
			report for review. The table of called SNPs keeps one row for every called SNP.
			Without a confirmed call (NA) the path lists all called SNPs, as before."""
        called_names = [snp[1] for snp in called] if called else []
        path_names = called_names
        off_chain = []
        if final_snp and final_snp[2][0] and len(final_snp) > 5:
            chain = final_snp[5]
            path_names = [name for name in chain if name in set(called_names)]
            off_chain = sorted(name for name in called_names if name not in set(chain))
        self.result_paths[self.query_name] = ";".join(path_names) if path_names else "NA"
        """the support of a call: the derived SNPs on the SNP path out of the SNPs on it"""
        support = "NA"
        if final_snp:
            SNP = final_snp[1]
            if not final_snp[2][0]:  ## if snp was never confirmed print NA
                SNP = "NA"
            else:
                support = "{found}/{n}".format(
                    found=final_snp[2][1],
                    n=final_snp[3] if len(final_snp) > 3 else int(final_snp[0]),
                )
            called_rows = [self.csnpdict[snp[1]] for snp in called] if self.export else []
            final_line = "Final SNP: {snp} found/depth: {found}/{depth}".format(
                snp=SNP, depth=int(final_snp[0]), found=final_snp[2][1]
            )
            """found/depth counts label nodes in the depth; the support of the call,
				found/expected, follows it, so that scripts that read found/depth keep
				working (#99)"""
            if support != "NA":
                final_line += " found/expected: {support}".format(support=support)
            path_text = ";".join(path_names)
            logger.info(final_line)
        else:
            """an NA sample used to write a snps file with nothing but the final
				line: the SNPs that WERE called on the way to the failing point are
				real information, and with them in this file the two result files
				together list every evaluated position of the tree (issue #35)"""
            called_ids = set(called_snps)
            called_rows = [row for row in SNP_info if row[0] in called_ids]
            final_line = "Final SNP: {snp}".format(snp=SNP)
            path_text = ";".join(path_names) if path_names else "NA"
            logger.info(message)
        self.sample_supports[self.query_name] = support
        return SampleCall(
            snp=SNP,
            message=message,
            final_snp=final_snp,
            no_data_snps=no_data_snps,
            path_names=path_names,
            off_chain=off_chain,
            support=support,
            final_line=final_line,
            path_text=path_text,
            called_rows=called_rows,
            competing=list(getattr(self, "tree_competing", [])),
        )

    def write_result_files(self, q, call, SNP_info, called_snps, reads_line):
        """<sample>_snps.txt and <sample>_not_called.txt"""
        outputfile = self.sample_output(self.query_name, "_not_called.txt")
        outputfile2 = self.sample_output(self.query_name, "_snps.txt")
        """Both files start with the table, a header row and the rows; the lines on the
			call and the input follow as # comment lines, so that a table reader that skips
			comments (pandas.read_csv(comment="#")) reads the table. SNP positions of the tree
			that no alignment carried a base for are listed in the not called file with an
			N/A target base (issue #27)"""
        with open(outputfile2, "w") as called_out:
            print("\t".join(SNP_FILE_COLUMNS), file=called_out)
            for row in call.called_rows:
                print("\t".join(row), file=called_out)
            for line in (
                "SNP path: {path}".format(path=call.path_text),
                call.final_line,
                competing_line(call.competing),
                reads_line,
                self.query_source_line(q),
                self.settings_line(),
            ):
                if line is not None:
                    print("# " + line, file=called_out)
        logger.info("Printing SNP info of non called SNPs to {file}".format(file=outputfile))
        if call.no_data_snps:
            logger.info(
                "Listing {n} SNP positions without any alignment data in {file}".format(
                    n=len(call.no_data_snps), file=outputfile
                )
            )
        with open(outputfile, "w") as snplist_out:
            print("\t".join(SNP_FILE_COLUMNS), file=snplist_out)
            for snp in SNP_info:
                if snp[0] not in called_snps:
                    print("\t".join(snp), file=snplist_out)
            for snp in call.no_data_snps:
                print("\t".join(snp), file=snplist_out)
            for line in (self.query_source_line(q), self.settings_line()):
                print("# " + line, file=snplist_out)

    def record_outcome(self, call, SNPS, SNP_info, called_snps, mixed):
        """Record the outcome of the sample (typed or not), its row of the results overview and
        print the call"""
        SNP = call.snp
        """remember the outcome per sample: the exit code is decided from this
			(issue #191)"""
        if SNP != "NA":
            self.typed[self.query_name] = SNP
        else:
            self.not_typed[self.query_name] = (
                call.message
            )  ## names the competing paths, or the unconfirmed SNP and why
        called_path = call.path_names
        edge_flags = set(row[0] for row in SNP_info if len(row) > EDGE_COLUMN and row[EDGE_COLUMN] == "edge")
        path_missing = call.final_snp[4] if call.final_snp and len(call.final_snp) > 4 else []
        severity, reasons = self.review_reasons(call, edge_flags, path_missing, mixed)
        self.add_sample_report(
            self.query_name,
            severity,
            SNP,
            ";".join(called_path) if called_path else "NA",
            reasons,
            states=SNPS,
            called=called_snps,
            edge=sorted(s for s in edge_flags if s in set(called_snps)),
            no_data=[row[0] for row in call.no_data_snps],
            support=call.support,
            path_no_data=path_missing if SNP != "NA" else [],
            path_snps=path_details(called_path, SNP_info),
        )
        print(
            "{query}: {SNP}".format(query=self.query_name, SNP=SNP)
        )  ## the call is printed whether or not result files are written

    def review_reasons(self, call, edge_flags, path_missing, mixed):
        """the status of the sample in the results overview (clean, review, not called) and the
        reasons a call needs a manual look: positions on the path with no alignment data, SNPs
        flagged at an alignment edge, derived SNPs on another branch, mixed sites"""
        SNP = call.snp
        edge_on_path = [s for s in edge_flags if s in set(call.path_names)]
        severity = "clean"
        reasons = []
        if SNP == "NA":
            severity = "not called"
            reasons.append(call.message)
        if call.competing and SNP != "NA":
            """the call was chosen between confirmed paths that ended at the same depth
				(--competing-margin, #91): without the option the sample would be NA, so the paths
				it was chosen over are the first thing to look at"""
            if severity == "clean":
                severity = "review"
            rejected = [path["node"] for path in call.competing if path["node"] != SNP]
            reasons.append(
                "chosen between {k} competing paths at the same depth: {ids} had fewer derived canSNPs on the path; the Competing paths line of the result file gives the support of each".format(
                    k=len(call.competing), ids=", ".join(rejected)
                )
            )
        if path_missing:
            if severity == "clean":
                severity = "review"
            reasons.append(
                "{k} SNP positions on the SNP path had no alignment data (the call leans on --strictness): {ids}".format(
                    k=len(path_missing), ids=", ".join(path_missing)
                )
            )
        if edge_on_path:
            if severity == "clean":
                severity = "review"
            reasons.append(
                "SNPs flagged at an alignment edge on the SNP path: {ids}".format(
                    ids=", ".join(sorted(edge_on_path))
                )
            )
        if call.off_chain and SNP != "NA":
            if severity == "clean":
                severity = "review"
            reasons.append(
                "{k} derived SNP(s) called outside the SNP path, on another branch: {ids}".format(
                    k=len(call.off_chain), ids=", ".join(call.off_chain)
                )
            )
        if len(mixed) >= self.mixed_sites and mixed:
            """isolates are typed; reads that disagree at several canSNPs suggest a mixture"""
            if severity == "clean":
                severity = "review"
            reasons.append(
                "possibly mixed: at {k} canSNP sites no base reached the allele fraction: {ids}; a duplicated region of the sample (a copy the reference lacks) gives the same pattern, see the counts in the site count file".format(
                    k=len(mixed), ids=", ".join(mixed[:20])
                )
            )
            logger.warning(
                "{sample} is possibly mixed: at {k} canSNP sites no base reached the allele fraction ({ids})".format(
                    sample=self.query_name, k=len(mixed), ids=", ".join(mixed[:20])
                )
            )
        return severity, reasons

    def finish_run(self):
        """The end of the run: the counts and the reason when nothing was typed, the summary,
        the results overview and the clean-up of the temporary folder"""
        """the run has to say what it actually produced: an all NA run used to end with
			"finished successfully" and exit code 0 (issue #191)"""
        if len(self.query) > 0:
            logger.info(
                "{typed} of {n} samples were typed, {reused} were taken from an earlier run, {na} were not called, {skipped} were skipped".format(
                    typed=len(self.typed),
                    n=len(self.query),
                    reused=len(self.reused),
                    na=len(self.not_typed),
                    skipped=len(self.skipped),
                )
            )
            if self.reused:
                print(
                    "{n} {samples} taken from an earlier run in this folder; use --rerun to type {them} again".format(
                        n=len(self.reused),
                        samples="sample was" if len(self.reused) == 1 else "samples were",
                        them="it" if len(self.reused) == 1 else "them",
                    )
                )
            if not self.typed and not self.reused:
                reasons = [
                    "{sample}: {why}".format(sample=sample, why=why)
                    for sample, why in list(self.not_typed.items()) + list(self.skipped.items())
                ]
                logger.error("No sample was typed - {reasons}".format(reasons="; ".join(reasons)))
        else:
            logger.warning("No input files were supplied, nothing was typed!")

        if self.summary:
            self.print_summary()
        """the results dashboard is written for every run: with many samples the list of final
			SNPs on stdout is no longer an overview, and the samples that need a manual look
			have to be found without reading every result file"""
        if len(self.query) > 0:
            self.write_dashboard()
            self.write_run_json()
        """Finally clean up temporary folder when all alignments and trees has been printed!"""
        if not self.keep_temp:  ## a run without queries also removes its (empty) run directory
            self.cleanup()
        elif self.own_tmpdir:
            logger.info(
                "Alignments were kept in {tmpdir}, reuse them with --skip-alignment --tmp-dir {tmpdir}".format(
                    tmpdir=self.tmpdir
                )
            )

        if self.typed or self.reused or not self.query:
            logger.info(
                "CanSNPer2 finished successfully, files can be found in {outdir}".format(
                    outdir=self.outdir.rstrip("/") + "/"
                )
            )  ## a trailing slash was already there would print dir// (issue #76)
