# Changelog

This file lists the changes of each CanSNPer2 release that affect users. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Versions follow the version number in
`CanSNPer2/__init__.py`; releases with a Git tag are marked. Older changes are recorded in the
Git history.

## [2.6.0] - 2026-11-30 (tag v2.6.0)

### Added

- One command, `cansnper2`, with a verb for every task: `type`, `selftest`,
  `db create|import|export|info|convert|modify|remove`, `scheme list|get` and `ref get`.
- Typing of sequencing reads (Illumina, Oxford Nanopore, PacBio HiFi and CLR): reads are mapped to the
  reference genomes with minimap2 and the bases at the canSNP positions are counted with samtools.
  Paired files are grouped by name; a samplesheet can be given with `--samplesheet`. Per-site read
  counts are written to `<sample>_site_counts.tsv`, and samples with mixed sites are flagged.
  The first 300000 reads (read pairs for paired-end reads) of each sample are mapped
  (`--max-reads`, 0 for all reads). `--threads` is the number of threads per sample, divided
  between the reference genomes the reads are mapped to at the same time.
- Local references for read typing (`--local-references`): the reads are mapped again to the
  representative genome of the scheme closest to the sample, and the canSNPs are read at their
  positions in that genome. Representative genomes are stored in the database from the genomes
  file of a scheme (`--genomes`) and downloaded with `ref get --local-references` or during typing
  with `--fetch-local`.
- An overview page of all samples (`summary.html`).
- Assemblies can be given gzip-compressed (`.fna.gz`); they are decompressed into the temporary
  folder before the alignment, and `x.fna.gz` is the sample `x`.
- JSON results: `samples/<sample>.json` for each typed sample and `run.json` for the run, with
  JSON Schemas in `docs/schemas/`; with `--summary` also `cansnper2_mqc.tsv`, a MultiQC custom
  content table.
- A sample left `NA` by confirmed paths at the same depth gets a `# Competing paths:` line in
  `<sample>_snps.txt` and `competing_paths` in its JSON, with each candidate and its support.
- `--competing-margin N` calls the candidate with at least N more derived canSNPs than every other
  confirmed path at the same depth, with status `review` and the rejected candidates in the reason.
  The default 0 leaves such a sample `NA`, as before, so no call changes unless the option is set.
- `db export --format vcf` writes the canSNPs as sites-only VCF files, one per reference genome,
  with the reference base read from `--ref-dir`.
- `--jobs N` types N samples at the same time; the results and their order are those of one job.
- Read typing from BAM and CRAM files of reads mapped to a reference genome of the scheme; the
  mapping is left out and the reads are counted as mapped reads are.
- `--platform clr` for PacBio continuous long reads: the minimap2 preset `map-pb` and no base
  quality filter (`--min-baseq` 0, since their quality lines carry no information). Every
  platform uses `--min-depth` 5. The values were measured on eight PacBio CLR read sets and the
  long read platforms also on real nanopore runs, see `docs/validation.md`.
- The platform of a read sample is read from the input as well, from the first records of each
  file: the read lengths, the base qualities, the read names, and the `@RG PL:` tag of a BAM or
  CRAM file. A run whose reads do not look like the platform in effect warns and names both; the
  platform is not changed by the warning, and the call is unchanged. `--platform auto` uses the
  platform read from each sample's reads instead. The platform read from the input is recorded in
  the `# Reads:` line of `<sample>_snps.txt` and in `samples/<sample>.json`. A read name is
  searched for an instrument's name form from its start and after each space, so that the names
  are still used when an SRA download has put the run accession and the read number in front of
  them; measured on nine real nanopore runs served that way, four of which the read lengths and
  base qualities alone reported as `hifi`.

### Changed

- For assemblies, `--threads` is the number of alignments of a sample that run at the same time
  (one thread each); all of them used to start at once. The results are unchanged.
- The commands `CanSNPer2`, `CanSNPer2-database`, `CanSNPer2-download` and `CanSNPer2-test` are
  no longer installed. Options use hyphens (`--min-required-hits`); messages and help name the
  options in this spelling. See [docs/upgrading.md](docs/upgrading.md).
- minimap2 is the default aligner for assemblies, instead of progressiveMauve. minimap2 is
  available from Bioconda for Linux and macOS and is also used for read typing;
  `--aligner progressiveMauve` gives the earlier behavior.
- The overview page `summary.html` shows the tree of every sample; a separate tree page per
  sample is written with `--save-tree`.
- A sample whose result is taken from an earlier run in the same output folder keeps the status,
  reasons, support and tree of that run, read from its `samples/<sample>.json`, and is marked
  `earlier run` in `summary.html` and `"reused": true` in `run.json`, where `counts.reused` gives
  their number apart from the status counts. It used to be shown with the status `reused` and
  without a tree, so adding samples to a folder made the earlier ones look untyped (#117). The
  `--rerun` hint is printed once at the end of the run instead of on every sample, and the line
  that announces the alignments counts only the samples that are aligned.
- Log files are named after the verb, for example `cansnper2-type-<date>.log`.
- The documentation was reorganized into a short README and topic pages in `docs/`, including a
  command line reference generated from the program (`docs/cli.md`), a description of the typing
  method, and pages on interpreting results, limitations and reproducibility.
- The conda recipe was removed from this repository; it is maintained in bioconda-recipes.
- The package metadata moved from `setup.py` to `pyproject.toml`. `pip install .` installs the
  same files and the same `cansnper2` command.

### Removed

- `CanSNPer2/modules/runMauve.py`, a progressiveMauve runner that `cansnper2 type` did not use and
  that no command installed (`python -m CanSNPer2.modules.runMauve`). Alignments for later typing
  with `--skip-alignment` are made by `cansnper2 type --keep-temp`.

### Fixed

- The `# Final SNP:` line of `<sample>_snps.txt` gives the support as `found/expected:` after
  `found/depth:`. A reused result was listed in `snps_summary.txt` with `found/depth`, which
  differs from the support when the path has label nodes.
- `snps_summary.txt` of a read run records the read thresholds in a `# Read settings:` line.
- The scheme line names a commit given with `scheme get --branch <commit>` once
  (`owner/repository@abc1234`), not as the branch and again as the commit.
- `db info` writes a log file only when `--log-dir` is given; it left an empty log file in `logs/`.
- Two runs of the same input write the same result files. The rows of `<sample>_not_called.txt`
  are ordered by reference genome, sequence and position, and the `derived_cansnps` of
  `samples/<sample>.json` by node; both followed the order in which the SNP calling workers
  reported them, so a loaded machine gave files that could not be compared byte for byte, and the
  same held for the data of `summary.html`. The calls and the site states were not affected.

## [2.4.0] - 2026-11-22 (tag v2.4.0)

### Added

- Databases store every canSNP of a node, ranked, with the typed canSNP marked; the canSNP file of
  a scheme is downloaded with it.

### Changed

- Result files are a table followed by `#` comment lines that record the scheme, the run settings
  and the support of each call. Result pages were redrawn.
- Further input checks for database building, modification and typing: positions out of range,
  empty or header-only files, repeated genome names or accessions, byte order marks, non-UTF-8
  and gzip-compressed source files, and control characters in scheme options.
- The default temporary folder falls back to the output folder when the system temporary folder
  cannot be written.

## 2.3.0 - 2026-11-21 (not tagged)

### Added

- MUMmer4 as an optional aligner (`--aligner mummer4`).
- Databases can be built from CanSNPer2-data schemes, local folders or other repositories, and
  exported to the files that database building reads.
- Databases record the scheme name, status and source (`scheme_info`), shown by `db info` and in
  the results.
- `--allow-missing-references` to type when some reference genomes are missing.

### Changed

- canSNP positions are stored per reference sequence instead of on concatenated genomes, so
  canSNPs on references with several chromosomes or plasmids are read per sequence with every
  aligner.
  Databases and canSNP files of earlier versions are converted with `db convert` (then
  `CanSNPer2-database --convert`).
- Reference bases are checked at the canSNP positions when a database is built.
- MUMmer4 runs `nucmer` with one thread so that alignments are reproducible.
- A result made with another database or other settings is not reused.

### Fixed

- Duplicate sample and sequence names are refused instead of giving wrong results.

## 2.2.2 - 2026-11-17 (not tagged)

### Added

- minimap2 as an alternative aligner (`--aligner minimap2`).

### Fixed

- The final call follows the ancestor chain of the node: two complete paths that compete at the
  same depth give no final SNP and a message.
- canSNPs at the first or last position of an alignment block are no longer dropped.
- Typing no longer stops responding when a worker stalls; truncated reference downloads, blank
  lines in inputs and the reported version were corrected.

## [2.2.0] - 2026-11-11 (tag v2.2.0)

### Changed

- The tree is drawn as a self-contained HTML page; the ete3 dependency was removed, and Python
  3.13 and 3.14 are supported.

[2.6.0]: https://github.com/FOI-Bioinformatics/CanSNPer2/compare/v2.4.0...v2.6.0
[2.4.0]: https://github.com/FOI-Bioinformatics/CanSNPer2/compare/v2.2.0...v2.4.0
[2.2.0]: https://github.com/FOI-Bioinformatics/CanSNPer2/releases/tag/v2.2.0
