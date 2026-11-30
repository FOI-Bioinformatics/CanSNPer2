#!/usr/bin/env python3
"""
CanSNPer2: A toolkit for SNP-typing NGS data.
Copyright (C) 2019 David Sundell @ FOI bioinformatics group

VERSION 2.2.2 release of CanSNPer2

The second release of CanSNPer (CanSNPer2) is exclusively written for python3
CanSNPer2 is simplified from CanSNPer1 stripped to only perform
required tasks. It is also written in a modular form with separate
classes for each task which allows future extentions such as a sequence read
input option planned during 2020.

Requires an aligner, by default minimap2

This program is free software: you can redistribute and/or modify
the code under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <http://www.gnu.org/licenses/>.
"""

oname = __name__
__name__ = "CanSNPer2"
from CanSNPer2.modules.TopLevel import run_main
from CanSNPer2 import __version__, COMMANDS_HELP

__author__ = "David Sundell"
__credits__ = ["David Sundell"]
__license__ = "GPLv3"
__maintainer__ = "FOI bioinformatics group"
__email__ = ["bioinformatics@foi.se", "david.sundell@foi.se"]
__date__ = "2020-04-23"
__status__ = "Production"

from CanSNPer2.modules.CanSNPer2 import CanSNPer2, CanSNPer2Error, RUN_MARKER, ensure_directory
from CanSNPer2.modules.Aligners import ALIGNERS, DEFAULT_ALIGNER
from CanSNPer2.modules.ParsePileup import PLATFORM_CHOICES, DEFAULT_PLATFORM
from CanSNPer2.modules.DatabaseConnection import check_database, ConnectionError
from CanSNPer2.modules.LogSetup import setup_logging, quiet_warning_count, log_tag
from CanSNPer2.modules.SchemeInfo import log_scheme_notice
import logging
import logging.config
import os
import sys
import tempfile
## Basic config file

"""CanSNPer2 settings"""
import argparse


def resolve_tmpdir(path):
    """The working folder is a CanSNPer2 subfolder of --tmpdir. It used to be added only
    when --tmpdir was exactly /tmp, so --skip_alignment looked in <tmpdir> for a custom tmpdir
    but in <tmpdir>/CanSNPer2 for the default (issue #177). A run directory that CanSNPer2
    created and kept (--keep_temp) carries a marker file and is used as it is, so its
    alignments can be read again with --skip_alignment."""
    tmpdir = path.rstrip("/")
    if os.path.basename(tmpdir) == "CanSNPer2" or os.path.isfile(os.path.join(tmpdir, RUN_MARKER)):
        return tmpdir
    return tmpdir + "/CanSNPer2"


def default_tmpdir_candidates(outdir):
    """Folders tried in turn when --tmpdir is not given: the system temporary folder (which
    follows TMPDIR), then a folder in the output directory. /tmp can be read-only, full, or hold a
    CanSNPer2 folder owned by another user, which used to stop the run."""
    return [os.path.join(tempfile.gettempdir(), "CanSNPer2"), os.path.join(outdir, ".cansnper2_tmp")]


def fraction(value):
    """argparse type for --strictness: a number from 0 to 1"""
    try:
        number = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError("{value} is not a number".format(value=value))
    if not 0 <= number <= 1:
        raise argparse.ArgumentTypeError("{value} is not between 0 and 1".format(value=value))
    return number


def positive_int(value):
    """argparse type for --min_required_hits: a whole number of at least 1"""
    try:
        number = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError("{value} is not a whole number".format(value=value))
    if number < 1:
        raise argparse.ArgumentTypeError("{value} is below 1".format(value=value))
    return number


def non_negative_int(value):
    """argparse type for --mask: a whole number of 0 or more"""
    try:
        number = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError("{value} is not a whole number".format(value=value))
    if number < 0:
        raise argparse.ArgumentTypeError("{value} is below 0".format(value=value))
    return number


def minutes(value):
    """argparse type for --alignment_timeout: a finite number of minutes, 0 or more. A negative
    value stopped every alignment at once, and nan meant no limit."""
    try:
        number = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError("{value} is not a number".format(value=value))
    if number != number or number in (float("inf"), float("-inf")) or number < 0:
        raise argparse.ArgumentTypeError(
            "{value} is not a number of minutes of 0 or more".format(value=value)
        )
    return number


def option_name(parser, dest):
    """the long option of dest as parser spells it: the shared run serves CanSNPer2 (--fetch_local)
    and cansnper2 type (--fetch-local), and a message names the option the user can type"""
    for action in parser._actions:
        if action.dest == dest and action.option_strings:
            return max(action.option_strings, key=len)
    return "--" + dest


def build_parser():
    """the argument parser of the command, split from running (2.6.0) so cansnper2 type can
    reuse the run without repeating its checks"""
    parser = argparse.ArgumentParser(
        description="CanSNPer2 - type query assemblies (or reads) against a CanSNP database",
        epilog=COMMANDS_HELP,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    required_arguments = parser.add_argument_group("Required arguments")
    required_arguments.add_argument(
        "query",
        nargs=argparse.ZERO_OR_MORE,
        metavar="query",
        help="Assemblies (fasta) or sequencing reads (fastq, may be gzip-compressed) to type, or one list file with a file path per line (a list must be the only query argument). Paired-end read files are found by their names (_R1/_R2, _1/_2)",
    )
    required_arguments.add_argument("-db", "--database", metavar="", help="CanSNP database")

    output_options = parser.add_argument_group("Output options")
    output_options.add_argument("-o", "--outdir", metavar="DIR", default="results", help="Output directory")
    """the results overview (summary.html) carries the tree of every sample, so the separate
		per-sample tree pages became opt-in again: --save_tree writes them on request.
		--no_save_tree keeps working and does nothing, so command lines that give it (issue #78)
		keep working."""
    output_options.add_argument(
        "--save_tree",
        action="store_true",
        help="Also write a standalone tree page per sample as samples/<sample>_tree.html (the results overview already shows every sample's tree)",
    )
    output_options.add_argument("--no_save_tree", action="store_true", help=argparse.SUPPRESS)
    output_options.add_argument(
        "--no_snpfiles",
        action="store_false",
        help="Do not write the per-sample result files (samples/<sample>_snps.txt, samples/<sample>_not_called.txt); the call is still printed",
    )
    output_options.add_argument(
        "--summary",
        action="store_true",
        help="Output a summary file and tree with all called SNPs\nnot affected by no_snpfiles",
    )
    output_options.add_argument(
        "--annotations",
        metavar="FILE",
        default=None,
        help="TSV file annotating tree nodes: <snp name>\t<node|clade>\t<rank>\t<label>[\t<color>]. 'node' draws a badge under the SNP dot, 'clade' a dashed box around its whole subtree; rank is a level carried by the annotation (type, subspecies, marker...), never a tree depth",
    )

    run_options = parser.add_argument_group("Run options")
    run_options.add_argument(
        "--refdir", metavar="", default="references/", help="Specify reference directory"
    )
    run_options.add_argument(
        "--allow_missing_references",
        action="store_true",
        help="Type even when reference genomes of the database have no <genome>.fna in --refdir; one warning names them, and their SNPs are not compared (default: stop with an error)",
    )
    run_options.add_argument("--workdir", metavar="", default="./", help="Change workdir default (./)")
    """reads are recognised by their content; --read_input is kept so that command lines that give it work"""
    run_options.add_argument("--read_input", action="store_true", help=argparse.SUPPRESS)
    run_options.add_argument(
        "--min_required_hits",
        type=positive_int,
        default=3,
        help="Minimum number of derived SNPs on the path from the root to the final SNP for a call (at least 1, default 3)",
    )
    run_options.add_argument(
        "--strictness",
        type=fraction,
        default=0.7,
        help="Fraction of the SNPs on the path to the final SNP that must be called; SNPs without alignment data count against it, an ancestral SNP stops the path (0-1, default 0.7)",
    )
    run_options.add_argument(
        "--mask",
        type=non_negative_int,
        default=0,
        help="Ignore SNPs closer than this many bases to the edge of an alignment (default 0, off)",
    )
    run_options.add_argument(
        "--competing_margin",
        type=non_negative_int,
        default=0,
        help="When confirmed paths end at the same depth, call the one with at least this many more"
        " derived SNPs than every other; the call is a review and names the others (default 0, no call)",
    )
    run_options.add_argument(
        "--keep_going", action="store_true", help="If Error occurs, continue with the rest of samples"
    )
    run_options.add_argument(
        "--rerun", action="store_true", help="Rerun already processed files (else skip if result file exists)"
    )
    run_options.add_argument(
        "--aligner",
        metavar="",
        default=DEFAULT_ALIGNER,
        choices=sorted(ALIGNERS),
        help="Program that aligns the query against each reference: {names} (default {default})".format(
            names=", ".join(sorted(ALIGNERS)), default=DEFAULT_ALIGNER
        ),
    )
    run_options.add_argument(
        "--alignment_timeout",
        type=minutes,
        default=60,
        metavar="MINUTES",
        help="Stop the alignments of a query that take longer than this, in minutes (0 for no limit, default 60)",
    )
    run_options.add_argument(
        "--aligner_path",
        metavar="",
        default="",
        help="The aligner program, or the folder that holds it (default: found in PATH)",
    )

    read_options = parser.add_argument_group(
        "Read typing options",
        "Used when the queries are sequencing reads: minimap2 maps them to each reference and samtools mpileup counts the bases at the canSNP positions. Thresholds not given take the defaults of --platform",
    )
    read_options.add_argument(
        "--platform",
        choices=PLATFORM_CHOICES,
        default=DEFAULT_PLATFORM,
        help="Sequencing platform of the reads: illumina (short reads, paired or single), ont, hifi, clr, or auto for the platform the reads of each sample look like (default illumina)",
    )
    read_options.add_argument(
        "--samplesheet",
        metavar="FILE",
        default=None,
        help="Tab separated file with the header sample, reads1 and optionally reads2 and platform, one sample per row; instead of query arguments",
    )
    read_options.add_argument(
        "--min_depth",
        type=positive_int,
        default=None,
        help="Reads needed at a canSNP for a call (default: illumina 5, ont 5, hifi 5, clr 10)",
    )
    read_options.add_argument(
        "--min_allele_fraction",
        type=fraction,
        default=None,
        help="Fraction of the reads that must carry a base for the canSNP to be called as that base; below it the site is mixed and counts as no data (default: illumina 0.8, ont 0.7, hifi 0.8, clr 0.7)",
    )
    read_options.add_argument(
        "--min_mapq",
        type=non_negative_int,
        default=None,
        help="Minimum mapping quality of a read (default 20)",
    )
    read_options.add_argument(
        "--min_baseq",
        type=non_negative_int,
        default=None,
        help="Minimum base quality (default: illumina 20, ont 10, hifi 20, clr 0)",
    )
    read_options.add_argument(
        "--mixed_sites",
        type=positive_int,
        default=3,
        help="Mixed canSNP sites at which a sample is reported as possibly mixed (default 3)",
    )
    read_options.add_argument(
        "--local_references",
        action="store_true",
        help="After the first round, map the reads again to the genome of the scheme closest to the sample (chosen among the representatives below the first call, see CanSNPer2-download --local_references) and read the canSNPs at their positions lifted to it",
    )
    read_options.add_argument(
        "--local_rounds",
        type=positive_int,
        default=2,
        help="With --local_references: at most this many rounds against local references (default 2)",
    )
    read_options.add_argument(
        "--fetch_local",
        action="store_true",
        help="With --local_references: download the representative genomes the choice of the local reference needs and that are not in <refdir>/local yet (from NCBI, while typing); by default typing never downloads",
    )
    read_options.add_argument(
        "--screen_reads",
        type=positive_int,
        default=100000,
        help="With --local_references: reads of each file mapped to the candidate genomes to choose the local reference (default 100000)",
    )
    read_options.add_argument(
        "--threads",
        type=positive_int,
        default=4,
        help="Threads per sample: for assemblies the alignments of a sample that run at the same time, for reads the threads of minimap2 and samtools sort, divided between the references the reads are mapped to at the same time, at least one each (default 4)",
    )
    read_options.add_argument(
        "--jobs",
        type=positive_int,
        default=1,
        help="Samples typed at the same time (default 1)",
    )
    read_options.add_argument(
        "--max_reads",
        type=non_negative_int,
        default=None,
        help="Reads mapped per sample, the first ones of each read file; read pairs for paired-end reads; 0 maps all reads (default 300000)",
    )

    """Remove the two below when script is complete, possibly keep as hidden for debug"""
    run_options.add_argument(
        "--skip_alignment",
        "--skip_mauve",
        dest="skip_alignment",
        action="store_true",
        help="Do not align, read the alignments already in --tmpdir (--skip_mauve is the old name)",
    )
    run_options.add_argument("--keep_temp", action="store_true", help="keep temporary files")

    debugopts = parser.add_argument_group("Logging and debug options")
    debugopts.add_argument(
        "--tmpdir",
        metavar="",
        default=None,
        help="Specify tmp directory (default: CanSNPer2 in the system temporary folder, see TMPDIR; a folder in --outdir is used when that cannot be written to)",
    )
    debugopts.add_argument("--logdir", metavar="", default="logs/", help="Specify log directory")
    debugopts.add_argument("--verbose", action="store_const", const=logging.INFO, help="Verbose output")
    debugopts.add_argument("--debug", action="store_const", const=logging.DEBUG, help="Debug output")
    debugopts.add_argument(
        "--supress",
        action="store_const",
        const=logging.ERROR,
        default=logging.WARNING,
        help="Supress warnings",
    )
    parser.add_argument("--version", action="store_true", help=argparse.SUPPRESS)
    return parser


def check_run_options(args):
    """The options a typing run cannot start without: a database that can be opened, and
    queries. Each is reported as a message and exit 1, not as a traceback or an empty run."""
    if not args.database:
        print("A database is required: cansnper2 type query.fasta -d database.db", file=sys.stderr)
        exit(1)
    if not args.query and not args.samplesheet:
        """a run without queries used to warn, exit 0 and leave an empty run directory"""
        print("No query files were given: cansnper2 type query.fasta -d database.db", file=sys.stderr)
        exit(1)
    """fail with a clear message on a bad database path instead of creating an empty database"""
    try:
        check_database(args.database)
    except ConnectionError as e:
        print(
            e, file=sys.stderr
        )  ## an error message, so a script that reads stdout does not take it as output
        exit(1)


def check_temp_options(args, parser):
    """The options of the temporary folder, checked once the log is set up: a usage error and
    exit 2, as argparse reports one"""
    if args.tmpdir is not None and not args.tmpdir.strip():
        """Fix temp path, see resolve_tmpdir (issue #177)"""
        parser.error("--tmp-dir cannot be empty")
    if args.fetch_local and not args.local_references:
        parser.error(
            "{f} is used with {l}".format(
                f=option_name(parser, "fetch_local"), l=option_name(parser, "local_references")
            )
        )


def log_level(args):
    """the level of the log and the console: --debug, then --verbose, then --supress"""
    if args.debug:
        return args.debug
    if args.verbose:
        return args.verbose
    return args.supress


def in_workdir(args, path):
    """path as --logdir, --tmpdir and --outdir are read: relative to --workdir. The log and
    temporary folders used to be created relative to the current folder before CanSNPer2
    resolved them against the workdir, so the main log and an empty tmp folder ended up
    outside it."""
    return os.path.abspath(os.path.join(args.workdir, path))


def start_logging(args, parser):
    """Create --logdir and set up the log of the run; returns the path of the log file.
    A log folder that cannot be created is reported as a message and exit 1."""
    args.logdir = in_workdir(args, args.logdir)
    logdircreated = not os.path.exists(args.logdir)
    try:
        ensure_directory(args.logdir, "--log-dir")
    except CanSNPer2Error as e:
        print(e.value, file=sys.stderr)
        exit(1)
    args.logdir = (
        args.logdir.rstrip("/") + "/"
    )  ## a logdir without a trailing slash would glue straight onto the log file name (issue #71)
    logpath = setup_logging(
        args.logdir, log_tag(parser.prog), level=log_level(args)
    )  ## shared log naming for all commands (issue #217)
    logger = logging.getLogger(__name__)
    if logdircreated:
        logger.info("Creating logs directory {logdir}".format(logdir=args.logdir))
    log_scheme_notice(args.database, logger)  ## which scheme is typed against, before any work starts
    return logpath


def resolve_temp_folder(args, logger):
    """Set args.tmpdir to the run folder of this run: the first of the default locations that
    can be written to, or the folder --tmpdir names. A folder that cannot be used is reported
    and ends the run with exit 1, before anything is aligned."""
    if args.tmpdir is None:
        """no --tmpdir: use the first folder that can be written to"""
        problems = []
        for candidate in default_tmpdir_candidates(in_workdir(args, args.outdir)):
            candidate = resolve_tmpdir(candidate)
            try:
                ensure_directory(candidate, "--tmp-dir")
                args.tmpdir = candidate
                return
            except CanSNPer2Error as e:
                problems.append(e.value)
                logger.warning("{0}; trying another location".format(e.value))
        logger.error(
            "No folder for temporary files could be used ({0}); give one with --tmp-dir".format(
                "; ".join(problems)
            )
        )
        exit(1)
    args.tmpdir = resolve_tmpdir(in_workdir(args, args.tmpdir))
    if args.skip_alignment and not os.path.isdir(args.tmpdir):
        """alignments are only read with --skip_alignment: a missing folder is not created"""
        logger.error(
            "--skip-alignment reads the alignments in --tmp-dir, but {path} does not exist".format(
                path=args.tmpdir
            )
        )
        exit(1)
    if not os.path.exists(args.tmpdir):
        logger.debug(
            "Tmp directory {path} did not exist tmp, add subfolder(s) for CanSNPer2 ".format(path=args.tmpdir)
        )
    try:
        ensure_directory(args.tmpdir, "--tmp-dir")
    except CanSNPer2Error as e:
        logger.error(e.value)
        exit(1)


def build_run(args, logger):
    """The CanSNPer2 object of the run, with the options it reads. An unusable output, log or
    tmp folder is reported and ends the run with exit 1, before anything is aligned."""
    try:
        return CanSNPer2(
            args.query,
            refdir=args.refdir,
            allow_missing_references=args.allow_missing_references,
            verbose=args.verbose,
            outdir=args.outdir,
            tmpdir=args.tmpdir,
            logdir=args.logdir.rstrip("/") + "/",
            skip_alignment=args.skip_alignment,
            aligner=args.aligner,
            aligner_path=args.aligner_path,
            alignment_timeout=args.alignment_timeout,
            save_tree=args.save_tree,
            keep_temp=args.keep_temp,
            workdir=args.workdir,
            export=args.no_snpfiles,
            database=args.database,
            min_required_hits=args.min_required_hits,
            keep_going=args.keep_going,
            mask=args.mask,
            rerun=args.rerun,
            summary=args.summary,
            annotations=args.annotations,
            strictness=args.strictness,
            competing_margin=args.competing_margin,
            platform=args.platform,
            samplesheet=args.samplesheet,
            min_depth=args.min_depth,
            min_allele_fraction=args.min_allele_fraction,
            min_mapq=args.min_mapq,
            min_baseq=args.min_baseq,
            mixed_sites=args.mixed_sites,
            threads=args.threads,
            jobs=args.jobs,
            max_reads=args.max_reads,
            local_references=args.local_references,
            local_rounds=args.local_rounds,
            screen_reads=args.screen_reads,
            fetch_local=args.fetch_local,
        )
    except CanSNPer2Error as e:
        logger.error(e.value)  ## an unusable output, log or tmp folder is reported before anything is aligned
        exit(1)


def type_queries(CanSNPer2_obj, args, logger):
    """Type the queries; an interrupted or refused run is reported as a message and leaves no
    run directory behind, instead of a traceback"""
    try:
        CanSNPer2_obj.run(database=args.database)
    except KeyboardInterrupt:
        """Ctrl-C or SIGTERM: the alignment processes are already stopped in run_alignments, report it
			plainly instead of dumping a traceback (issue #151)"""
        logger.warning(
            "CanSNPer2 was interrupted, the {program} processes were stopped".format(program=args.aligner)
        )
        if not args.keep_temp:
            CanSNPer2_obj.cleanup()
        exit(130)
    except CanSNPer2Error as e:
        """a refused run (for example two samples with the same name) is reported as a message,
			not as a traceback, and leaves no run directory behind"""
        logger.error(e.value)
        if not args.keep_temp:
            CanSNPer2_obj.cleanup()
        exit(1)


def report_hidden_warnings(logpath):
    """warnings that asked to stay in the log (SNP positions without alignment data):
    say that they are there and where, instead of filling the terminal with one
    block per sample; --verbose shows them as they come"""
    hidden = quiet_warning_count()
    if hidden:
        print(
            "{n} {warnings} about the results {verb} in the log {logpath}, run with --verbose to see {them}".format(
                warnings="warning" if hidden == 1 else "warnings",
                verb="is" if hidden == 1 else "are",
                them="it" if hidden == 1 else "them",
                n=hidden,
                logpath=logpath,
            )
        )


def typed_nothing(CanSNPer2_obj):
    """whether the run typed nothing at all: a run that is all NA or all skipped is a failure
    and must not exit 0, the reason was already logged by run() (issue #191); a sample whose
    earlier result was used again, made from the same input, counts as typed"""
    return (
        not CanSNPer2_obj.typed
        and not CanSNPer2_obj.reused
        and bool(CanSNPer2_obj.not_typed or CanSNPer2_obj.skipped)
    )


def run_command(args, parser):
    """everything after parsing, given the parsed options: shared by CanSNPer2 and cansnper2 type;
    reads are recognised by their content, so --read_input is accepted and does nothing.
    The steps are the functions above: the options are checked, the log and the folders of the
    run are set up, the CanSNPer2 object is built and the queries are typed."""
    check_run_options(args)
    if (
        args.skip_alignment and not args.keep_temp
    ):  ## Make sure keep temp is default if --skip_alignment is used
        args.keep_temp = True
    logpath = start_logging(args, parser)
    logger = logging.getLogger(__name__)
    check_temp_options(args, parser)
    resolve_temp_folder(args, logger)
    logger.debug(args)  ## Add log level and log file path
    CanSNPer2_obj = build_run(args, logger)
    if args.keep_temp:
        print("Alignments and temporary files are kept in {path}".format(path=CanSNPer2_obj.tmpdir))
    type_queries(CanSNPer2_obj, args, logger)
    report_hidden_warnings(logpath)
    if typed_nothing(CanSNPer2_obj):
        exit(1)


def command():
    """Initiate CanSNPer2 object"""
    parser = build_parser()
    args = parser.parse_args()
    if len(sys.argv) == 1:
        parser.print_help()
        parser.exit()
    if args.version:
        print("CanSNPer2 - version {version}".format(version=__version__))
        exit()
    run_command(args, parser)


def main():
    """the entry point of the command: command() with the handler of unexpected errors"""
    return run_main(command)


if oname == "__main__":
    main()
