# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Added the versions of TRANA, the tools and the databases to the YAML for Eyrie. The database versions are read from a `version.txt` beside each database or given with `--emu_db_version` and `--krona_taxonomy_version`
- Added `assets/databases/similar_species.tsv`, which lists the species in the bundled Emu database that 16S can't separate ([#165](https://github.com/genomic-medicine-sweden/TRANA/issues/165))
- Added `assets/databases/biological_agents_in_database.tsv`, which shows how the bacteria on the Approved List of biological agents are represented in the bundled Emu database ([#37](https://github.com/genomic-medicine-sweden/TRANA/issues/37))

### Changed

- `GENERATE_YAML` writes the YAML for Eyrie with `bin/generate_yaml.py` instead of eyrie-popup. It gets each sample's own files instead of the whole output directory, and leaves out results the run didn't produce ([#172](https://github.com/genomic-medicine-sweden/TRANA/issues/172))
- Updated the bundled Emu database to March 2026 (rrnDB v5.10 and NCBI RefSeq), without contaminated sequences and unnamed species that share a sequence with a named one. Run `make install` again to unpack it. Species names and abundances can differ from earlier versions, and every change is listed in `assets/databases/changes` ([#57](https://github.com/genomic-medicine-sweden/TRANA/issues/57))
- Updated the bundled Krona taxonomy to 2026-12-30, which has the same names and tax ids as the Emu database ([#168](https://github.com/genomic-medicine-sweden/TRANA/issues/168))

## [v1.2.0]

### Added

- Added optional `control_type` column to the samplesheet and barcodes samplesheet to mark negative controls. Existing samplesheets without the column remain valid.
- Added samplesheet validation requiring the same control type across all rows of a sample.
- Added the `EMUSE` module to generate a per-sample HTML report for Nanopore reads, including negative controls. Every other sample is compared against all negative controls in the samplesheet.
- Added `--emuse_alignment_metrics` to include alignment identity and coverage in the Emuse reports.
- Added porechop_abi options `--custom_adapters`, `--discard_adapter_database` and `--adapter_threshold`
- `--save_preprocessed_reads` now also publishes the porechop_abi trimmed reads ([#17](https://github.com/genomic-medicine-sweden/TRANA/issues/17))
- Added a timestamped copy of `software_versions.yml` to `pipeline_info`, alongside the existing file ([#142](https://github.com/genomic-medicine-sweden/TRANA/issues/142))

### Changed

- Renamed `--db` to `--emu_db`. `--db` still works but is deprecated ([#163](https://github.com/genomic-medicine-sweden/TRANA/issues/163))
- Deprecated `--master_template` and `--combine_counts`. Both are ignored with a warning: the master HTML report has been removed, and both the abundance and the count tables are always written ([#174](https://github.com/genomic-medicine-sweden/TRANA/issues/174))
- Replaced `MERGE_BARCODES` and `MERGE_BARCODES_SAMPLESHEET` with the nf-core `CAT_FASTQ` module to merge fastq files from barcode directories and/or multiple sequencing runs of the same sample
- `EMU_ABUNDANCE` now receives the Emu database directory as an explicit path input and passes the staged directory to `--db`
- Rebuilt the metro map with nf-metro, with the source in `docs/images/trana_metromap.mmd`, and moved seqtk downsampling before the second NanoPlot ([#161](https://github.com/genomic-medicine-sweden/TRANA/issues/161))
- Pinned `GENERATE_YAML` to the eyrie-popup 0.3.0 release, for both the container and the conda environment

### Fixed

- Fixed samplesheet primers being ignored by CUTADAPT by mapping optional `FW_primer` and `RV_primer` columns to `meta.fw_primer` and `meta.rv_primer`.
- Nonempty samplesheet primers take precedence independently over CLI arguments `--FW_primer` and `--RV_primer`. Blank or omitted columns fall back to the corresponding parameter; if neither value is set, that primer argument is omitted.
- Pinned Java 17 in CI with `actions/setup-java` so nf-test no longer fails on runners that default to Java 25
- Pinned nf-test to 0.9.5 in CI
- Fixed `GENERATE_YAML` failing with the `docker` profile ([#152](https://github.com/genomic-medicine-sweden/TRANA/issues/152))
- CI now runs the pipeline and nf-test with each job's own profile instead of always using Singularity, installs Conda for the `conda` job and also runs it on `dev`
- Clarified that `--downsample_n_reads` is the number of reads to subsample to ([#119](https://github.com/genomic-medicine-sweden/TRANA/issues/119))
- The default `--emu_db` now resolves relative to the pipeline directory instead of the launch directory
- All local modules now find their conda environment file when the pipeline is launched from another directory
- `CTRL_COMPARISON` now uses its own conda environment instead of the one for `ASSIGNMENT_HEATMAP`, which lacks packages it needs
- NanoPlot and Emu no longer crash with `-profile conda`, where the newest plotly and pandas were installed. Their conda environments now pin plotly 6.3.0 and pandas 2.3.3, the versions in the containers
- The Emu database and Krona taxonomy paths are now checked at start-up, since `file()` was given `checkExists` instead of `checkIfExists`
- `--output_unclassified` now publishes the unmapped and unclassified reads, which Emu writes as `.fastq` while the module expected `.fasta` ([#174](https://github.com/genomic-medicine-sweden/TRANA/issues/174))
- The `test` profile now uses the bundled Emu database, since Emu cannot read the `emu.tar.gz` archive it pointed to ([#174](https://github.com/genomic-medicine-sweden/TRANA/issues/174))
- `--make_heatmap false` no longer fails, since `GENERATE_YAML` now waits for MultiQC instead of `ASSIGNMENT_HEATMAP` ([#174](https://github.com/genomic-medicine-sweden/TRANA/issues/174))
- `--phyloseq` now uses the taxonomy of `--emu_db` instead of always the bundled database ([#174](https://github.com/genomic-medicine-sweden/TRANA/issues/174))
- Rewrote `docs/output.md` to cover every output directory, and documented barcode directory input and the EMU and reporting options in `docs/usage.md` ([#164](https://github.com/genomic-medicine-sweden/TRANA/issues/164))
- `software_versions.yml` now also has the versions of `EMUSE`, `GENERATE_YAML` and `MULTIQC`
- `--merge_fastq_pass` now stops with an error if the directory has no `barcode*` directories, instead of finishing without results

### Removed

- Removed `GENERATE_MASTER_HTML` and its `*_master.html` run overview. Eyrie and the Emuse reports cover what it linked to
- Removed the `ch_samplesheet`/`ch_samplesheet_path` channel, since it was only used to feed `GENERATE_MASTER_HTML`
- Removed the unused `MERGE_BARCODES`, `MERGE_BARCODES_SAMPLESHEET`, and `GENERATE_INPUT` modules and their helper scripts
- Removed the unused nf-core `falco` and `porechop/porechop` modules

## [v1.1.0]

### Changed

- Made the `lr:hq` minimap2 profile a valid option to the `--seqtype` parameter

## [v1.0.0]

### Added

- Added `generate_yaml` process to trana workflow
- Added outdir to workflows for `generate_yaml`

### Fixed

- Replaced `check_max()` with `process.resourceLimits`
- Added stub blocks to `TRANSLATE_TAXIDS`, `ASSIGNMENT_HEATMAP`, and `EMU_COMBINE_OUTPUTS` for CI stub runs

### Changed

- Downsampled reads are now included in the second round of Nanoplot
- Fixed broken container image URL for NanoPlot
- Make parameters_schema configurable for nf wrappers
- Replace `sample_size` with `downsample_n_reads` to avoid ambiguity

## [v0.6.0]

### Added

- Added diff between local and remote modules

### Fixed

- Fixed typo in readme
- Fixed bioconda channel for generate_master
- Changed from "TACO" to "TRANA" in the metro map in the README.

### Changed

- Changed `seqtk` out put publishing to be optional via `save_downsampled_reads` param
- Updated nanoplot to 1.46.1 module from nf-core and modified this to ouput with prefix
- Updated cond env files
- Updated contributors in nextflow.config and in ro-crate-metadata.json
- Updated Emu to 3.5.4 to fix [this float diffing issue](https://github.com/treangenlab/emu/issues/90) causing some datasets to crash.

## [v0.5.0]

### Added

### Fixed

- Fixed `filtlong` bug that crashes pipeline when all reads are filtered out with `.branch` operator
- Fixed fastqc data missing in multiqc report
- No v in version in nextflow.config

### Changed

## [v0.4.1]

### Added

### Fixed

- Fixed version in nextflow.config

### Changed

## [v0.4.0]

### Added

## [v0.4.0]

### Added

- Added a `generate_master_html` python script that creates `master.html` file
  containing a table of samples with corresponding pointers to each html output
  file
- Added repective `GENERATE_MASTER_HTML` process
- Added `cmd.config`
- Added `params.trace_timestamp` to `nextflow.config`
- Added `changelog_update_reminder` GA workflow
- Added optional ability to save merged reads
- Added capability to emit nanoplot nanostats text file
- Added clear commenting for modules and subworkflows
- Added stubs for all local modules
- Added `when` operator for nanoplot process
- Added workflow that publishes docker image for python-related processes
- Added contributors
- Added versioning to `merge_barcodes_samplesheet.py`
- Added output argument to `generate_master_html.py`
- Added prefix to `master.html` filename
- Added `seqtk_sample` process
- Added `Makefile` rules for `precommit`, `lint`, `schema`, `test`,
  `test-cli-fastq`, `test-cli-samplesheet`, as well as a `check` command that
  runs all checks
- Added `nf-test`
- Added `pre-commit` checks, which includes the `prettier` tool
- Added GitHub Actions workflows for `nf-core` linting checks
- Updated nf-core modules to include nf-tests and added minimal test
- Added emu-combine-output
- Removed authors-field in nextflow.config.
- Added a module to output the result as a phyloseq object
- Added figure for pipeline
- Added an nf-test for short-read, paired-end data
- Added tests for the combinations of adapter trimming and quality filtering parameters.
- Added test for downsampling
- Added running of `nextflow lint` to CI
- Added module for heatmap for emu likelihood file
- Added barplots for control comparison
- Added module for translation of tax-ids into scientific name for heatmap generation
- Logs for local modules
- result directory for seqtk
- Added a config that can be used for SGE

### Fixed

- Readded `NANOPLOT2` as `NANOPLOT_PROCESSED_READS`
- Fixed Dockerfile context
- Moved nanostats_unprocessed process execution into seqtype SR if statement
- Conditionally emit nanostats unprocessed/processed to avoid undefined output error when using --seqtype SR
- Fixed a broken configuration file in `modules/local/emu/abundance/meta.yml`
- Fixed failing pulls of some singularity containers by settings singularity.cacheDir
- Fixed broken nanoplot code. Readded prefixes to the module.
- Fixed broken `--help` screen by adding missing nf-schema plugin and validation config.
- Fixed broken e-mail sending, where a (corrupt) e-mail would be sent at the start of a pipeline rather than at the end.
- Fixed a pipeline ordering error in the main workflow where Nanoplot outputs were accessed before executing the module.
- Fixed various broken process calls in the main Trana workflow found when adding tests for parameter combinations.
- Updated schema
- Fixed input channel for seqtk
- Fixed names for containers
- Fixed seqtk links

### Changed

- `merge_barcodes_samplesheet.py` can now handle custom barcodes.
- Provided option to `save_merged_reads`
- Provided ability to overwrite files in `publishDir` (`params.publish_dir_overwrite`)
- Cleaned up input preprocessing steps
- Updated `master_template.html` for nanoplot prefix and output changes
- Changed `merge_barcodes_samplesheet.py` container to nf-core (temporary)
- Emit `master.html`
- Changed project name to TRANA (`genomic-medicine-sweden/trana`)
- Updated nf-core template to version 3.2.0
- Updated the `ci.yml` config to run test via `nf-test` in addition to the normal test run via cli
- Updated `README.md` with info about running `make install` to gunzip gzipped
  assets and useful `make` commands for developers.
- Updated workflow image
- Made phyloseq an option to protect against errors when using other databases than emu´s premade.
- Added peoples github names to README for credit
- Added nanoplot unprocessed reads and processed reads to multiqc. Short info about this in README.
- Added steps in `PIPELINE_INITIALISATION` from nf-core template, and replaced workflow.onComplete code
  with call to `PIPELINE_COMPLETION` subworkflow
- Updated images for github
- Added versions for local scripts
- Changed `PIPELINE_INITIALISATION` subworkflow to be modularised
- Changed `bin/merge_barcodes_samplesheet.py` to take csv as input instead of tsv as stated in `README` (safer option)
- Name of pipeline was change to TRANA

## [v0.1.0]

### Added

- Support for Nanopore reads. Reads can be in barcode directories or premerged into samplespecific fastq-files.
- Krona
- emu
- FiltLong
- Porchop_abi
- NanoPlot
- Multiqc
- fastqc
- Adaptation to nextflow
- All tools are containerised with singularity
