# TRANA: Usage

## Introduction

TRANA is a Nextflow pipeline for taxonomic profiling of 16S rRNA gene sequences with EMU. FastQC performs read quality control. For Oxford Nanopore reads, NanoPlot provides additional quality reports, optional Porechop_ABI processing trims adapters, and Filtlong filters reads by length and quality. For short reads, Cutadapt trims primers unless disabled. EMU estimates taxonomic abundances, Krona and Emuse report the results, and MultiQC summarises quality-control results.

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with a header row. The first three columns are `sample`, `fastq_1`, and `fastq_2`; set the optional fourth column `control_type` to mark negative controls. Existing three-column samplesheets remain valid.

```bash
--input '[path to samplesheet file]'
```

### Input file example

```console
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
CONTROL_REP1,AEG588A1_S1_L003_R1_001.fastq.gz,AEG588A1_S1_L003_R2_001.fastq.gz
CONTROL_REP1,AEG588A1_S1_L004_R1_001.fastq.gz,AEG588A1_S1_L004_R2_001.fastq.gz
```

### Full samplesheet

The pipeline detects whether a sample is single- or paired-end from the presence of `fastq_2`. Leave `fastq_2` empty for single-end reads, including Nanopore reads. Use the column names shown below. Sample names and file paths must not contain spaces.

Set `--seqtype` for the entire run: use separate runs for Nanopore and short-read data. Single- and paired-end short-read samples can share a samplesheet when running with `--seqtype sr`.

A final samplesheet file consisting of both single- and paired-end data may look something like the one below. This is for 6 samples, where `TREATMENT_REP3` has been sequenced twice.

```console
sample,fastq_1,fastq_2
CONTROL_REP1,AEG588A1_S1_L002_R1_001.fastq.gz,AEG588A1_S1_L002_R2_001.fastq.gz
CONTROL_REP2,AEG588A2_S2_L002_R1_001.fastq.gz,AEG588A2_S2_L002_R2_001.fastq.gz
CONTROL_REP3,AEG588A3_S3_L002_R1_001.fastq.gz,AEG588A3_S3_L002_R2_001.fastq.gz
TREATMENT_REP1,AEG588A4_S4_L003_R1_001.fastq.gz,
TREATMENT_REP2,AEG588A5_S5_L003_R1_001.fastq.gz,
TREATMENT_REP3,AEG588A6_S6_L003_R1_001.fastq.gz,
TREATMENT_REP3,AEG588A6_S6_L004_R1_001.fastq.gz,
```

| Column         | Description                                                                                                                                          |
| -------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`       | Custom sample name without spaces. Use the same name for multiple sequencing libraries/runs from the same sample.                                    |
| `fastq_1`      | Path to single-end reads or the first file of paired-end reads. Must be gzipped with the extension `.fastq.gz` or `.fq.gz`.                          |
| `fastq_2`      | Path to the second file of paired-end reads. Must be gzipped with the extension `.fastq.gz` or `.fq.gz`. Leave empty for single-end reads.           |
| `control_type` | Optional fourth column. Set to `negative` for negative controls and leave empty for all other samples.                                               |
| `FW_primer`    | Optional forward primer, mapped to `meta.fw_primer`. A nonempty value overrides `--FW_primer`; a blank or omitted column uses the parameter instead. |
| `RV_primer`    | Optional reverse primer, mapped to `meta.rv_primer`. A nonempty value overrides `--RV_primer`; a blank or omitted column uses the parameter instead. |

An [example samplesheet](../assets/examples/samplesheet_medium.csv) has been provided with the pipeline.

### Negative controls

Set `control_type` to `negative` for each negative control and leave it empty for all other samples, including positive controls. Each samplesheet must contain a single sequencing run, since every other sample is compared against all negative controls in the samplesheet. If multiple fastq files are present for the same sample (multiple rows), the `control_type` has to be the same on each of the rows. Samplesheets without the column are still accepted.

An example of a valid samplesheet is shown below:

```csv
sample,fastq_1,fastq_2,control_type
SAMPLE_01,/data/sample_01.fastq.gz,,
SAMPLE_02,/data/sample_02.fastq.gz,,
NEG_01,/data/neg_01.fastq.gz,,negative
NEG_02,/data/neg_02.fastq.gz,,negative
```

When using `--merge_fastq_pass`, add `control_type` as the third column of the `--barcodes_samplesheet` file. Without a barcodes samplesheet, no samples are treated as negative controls.

### Nanopore barcode directories

Instead of `--input`, point `--merge_fastq_pass` at a MinKNOW `fastq_pass` directory. The fastq files in each `barcode*` directory are concatenated into one sample, named after the barcode directory:

```bash
--merge_fastq_pass /data/run/fastq_pass
```

To use your own sample names, add `--barcodes_samplesheet` with a comma-separated file that maps barcode directories to sample names. Only the barcodes listed are analysed. The header row and the `control_type` column are optional:

```csv
barcode,sample_id,control_type
barcode01,SAMPLE_01,
barcode02,SAMPLE_02,
barcode12,NEG_01,negative
```

### Emuse reports

An Emuse report, `<sample>_emuse_report.html`, is written to `<OUTDIR>/emuse` for each sample, including negative controls. Every other sample is compared against all negative controls, while negative control reports have no comparison. Negative controls with no reads left after filtering get no report and are not included in the comparison.

Reports are made for Nanopore reads only and require `--keep_read_assignments` together with `--quality_filtering` or `--downsample_n_reads`. Use `--emuse_alignment_metrics` to include alignment identity and coverage.

## Running the pipeline

Run with your samplesheet, EMU database directory, and Krona taxonomy file:

```bash
nextflow run genomic-medicine-sweden/TRANA \
  --input /data/samplesheet.csv \
  --outdir results_emu \
  --emu_db /data/emu_database \
  --krona_taxonomy_tab /data/krona/taxonomy.tab \
  --seqtype map-ont \
  -profile singularity
```

The EMU database directory must contain `species_taxid.fasta` and `taxonomy.tsv`. Use `--run_krona false` if Krona plots are not needed; in that case, omit `--krona_taxonomy_tab`.

This command uses the `singularity` profile. Replace it with `docker` to run with Docker. Do not add the `test` profile to a production run, since it supplies test inputs.

To run the bundled test configuration from a local checkout, first unpack the bundled databases with `make install`:

```bash
make install
nextflow run main.nf -profile test,docker --outdir results_test
```

### Database versions

The versions of the Emu database and the Krona taxonomy are written to the [YAML files for Eyrie](output.md#yaml-files), since the species names in the results depend on them.

Neither database has a version number of its own, so TRANA reads the version from a `version.txt` file beside the database files. The bundled databases use dates as versions:

| Database       | Version          | What it is                                                                                                                                                                  |
| -------------- | ---------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Emu database   | `2026-03-trana1` | [Emu's updated database from March 2026](https://osf.io/32sh5), made from rrnDB v5.10 and NCBI 16S RefSeq, with the changes below. `trana1` is the version of those changes |
| Krona taxonomy | `2026-12-30`     | `taxonomy.tab`, the NCBI taxonomy from that date in Krona's format. Tax ids that NCBI has merged into others are included                                                   |

For your own databases, write the version in `version.txt` in the `--emu_db` directory, and in the directory of the `--krona_taxonomy_tab` file. You can also give the versions on the command line, which are then used instead of the files:

```bash
  --emu_db /data/emu_database \
  --emu_db_version 2026-03 \
  --krona_taxonomy_tab /data/krona/taxonomy.tab \
  --krona_taxonomy_version 2026-12-30
```

A database without a version is left out of `database_info`.

#### Changes to the Emu database

- 13 sequences are left out because they belong to another organism than the genome they come from, such as a _Streptococcus agalactiae_ sequence in _Klebsiella pneumoniae_ genomes.
- 1,629 unnamed species, such as `Streptococcus sp. FDAARGOS_520`, are left out because a named species has at least one identical sequence. Emu can't tell them apart reliably, and would report some _Streptococcus agalactiae_ reads as the unnamed species.
- The names, tax ids and lineages of all species are taken from the same NCBI taxonomy as the Krona taxonomy, so that Emu's tables and the Krona plots have the same names. Species that NCBI has merged are combined.
- 14 sequences are moved to three species that NCBI has separated from the one they are filed under in Emu's database: _Arcobacter thermotolerans_, _Listeria londonensis_ and _Pseudoselenomonas lactilytica_. Three more sequences are found in both _Arcobacter thermotolerans_ and _Aliarcobacter cryaerophilus_, and are still filed under the latter.

Every change is listed in [`assets/databases/changes`](../assets/databases/changes):

| File                   | What it lists                                                                                               |
| ---------------------- | ----------------------------------------------------------------------------------------------------------- |
| `sequence_changes.tsv` | Sequences that were left out, or whose species got another name or tax id, with the reason                  |
| `species_changes.tsv`  | Species whose name, tax id or lineage changed. The `superkingdom` column was empty and is filled in for all |
| `previous_version.tsv` | What happened to each species in the database that TRANA used before                                        |
| `files.tsv`            | The files that were used and made, with checksums                                                           |

#### Species that 16S can't separate

Some species have the same 16S sequence, so Emu can't tell which of them the reads come from. It can report the wrong one, or divide the reads between them. [`similar_species.tsv`](../assets/databases/similar_species.tsv) lists the 8,847 pairs of species in the bundled database whose nearest sequences differ by 2 bases or fewer. Examples:

| Reported species             | Has sequences identical to                                                                                                  |
| ---------------------------- | --------------------------------------------------------------------------------------------------------------------------- |
| _Bacillus anthracis_         | _Bacillus cereus_, _Bacillus thuringiensis_ and other species of the _B. cereus_ group                                      |
| _Escherichia coli_           | All four _Shigella_ species, _Escherichia albertii_ and _Escherichia fergusonii_                                            |
| _Mycobacterium tuberculosis_ | _Mycobacterium canetti_ and _Mycobacterium orygis_. _M. bovis_, _M. africanum_ and others are reported as _M. tuberculosis_ |
| _Brucella melitensis_        | _Brucella abortus_, _Brucella suis_, _Brucella canis_ and other _Brucella_ species                                          |
| _Yersinia pestis_            | _Yersinia pseudotuberculosis_                                                                                               |
| _Klebsiella pneumoniae_      | _Klebsiella variicola_, _Klebsiella quasipneumoniae_ and _Klebsiella quasivariicola_                                        |
| _Staphylococcus aureus_      | _Staphylococcus argenteus_, _Staphylococcus roterodami_ and _Staphylococcus schweitzeri_                                    |
| _Campylobacter jejuni_       | _Campylobacter coli_                                                                                                        |

| Column                                       | Meaning                                                                                                                |
| -------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------- |
| `fewest_differences`                         | Differing bases between the nearest sequences of the two species. Unknown bases such as `N` don't count as differences |
| `identical_sequences`                        | Number of distinct sequences that both species have                                                                    |
| `similar_sequences_1`, `similar_sequences_2` | Number of distinct sequences of each species that are within 2 bases of the other one                                  |
| `all_sequences_1`, `all_sequences_2`         | Number of distinct sequences of each species in the database                                                           |

In simulated full-length Nanopore reads, species were mixed up when their sequences had no differences. One differing base was enough to separate them in reads with about 98% accuracy. With about 92%, some reads were still given to the other species. A species that isn't in the list can also be reported wrongly, for example if the strain in the sample has a sequence that isn't in the database. 417 species are not compared because all their sequences have more than 4 unknown bases.

The list has to be made again when the Emu database changes. To make one for your own database, use `list_similar_species.py` from the [repository that builds the databases](#updating-the-bundled-databases).

#### Bacteria on the Approved List of biological agents

[`biological_agents_in_database.tsv`](../assets/databases/biological_agents_in_database.tsv) shows how the bacteria on HSE's [Approved List of biological agents](https://www.hse.gov.uk/pubns/misc208.htm) (sixth edition, 2026) are represented in the bundled database: how many species and distinct sequences there are, the name that TRANA reports, and the species that 16S can't separate them from, with the differing bases. Strains, serovars and subspecies are reported as their species. For genera, all species of the genus are counted.

208 of the 209 entries are in the database. The other one is _Treponema carateum_, which has no sequences at NCBI.

The entries and their NCBI tax ids are in `biological_agents.tsv` in the [repository that builds the databases](#updating-the-bundled-databases).

#### Updating the bundled databases

The files in `assets/databases` are built in the repository `16s-its-dbs`, with the scripts and lists of sequences in [`16s-trana`](https://github.com/genomic-medicine-sweden/16s-its-dbs/tree/ea250a57c616c3c5ffbf6982d4324ddb8232dc4a/16s-trana). The link goes to the version that made them.

To update the databases, follow the README there and copy the files to `assets/databases`. Then update the link, tables and numbers on this page.

### Sequencing type

| `--seqtype` | Input                             | Processing                                                                                 |
| ----------- | --------------------------------- | ------------------------------------------------------------------------------------------ |
| `map-ont`   | Nanopore reads (default)          | Optional adapter trimming, Filtlong filtering, and EMU with the minimap2 `map-ont` preset. |
| `lr:hq`     | High-accuracy Nanopore reads      | The same preprocessing as `map-ont`, with the minimap2 `lr:hq` preset.                     |
| `sr`        | Single- or paired-end short reads | Cutadapt primer trimming and EMU with the minimap2 `sr` preset.                            |

Use `lr:hq` for high-accuracy ONT reads with error levels at or below approximately 1%. See [this preset comparison](https://mbhall88.github.io/post/minimap2-lrhq-preset-testing/) and the [minimap2 release notes](https://github.com/lh3/minimap2/releases/tag/v2.27). Other values, including `map-pb`, are not currently accepted by the workflow.

### Long-read preprocessing

| Parameter                                | Default | Purpose                                                                                              |
| ---------------------------------------- | ------- | ---------------------------------------------------------------------------------------------------- |
| `--adapter_trimming`                     | `false` | Enable ONT adapter trimming with Porechop_ABI.                                                       |
| `--custom_adapters`                      |         | File of extra adapters for Porechop_ABI to trim.                                                     |
| `--discard_adapter_database`             | `false` | Only trim the custom adapters, ignoring the Porechop adapter database.                               |
| `--adapter_threshold`                    | `90`    | Minimum percent identity for an adapter to be trimmed.                                               |
| `--quality_filtering`                    | `true`  | Enable Filtlong length and quality filtering. Set to `false` to bypass filtering.                    |
| `--longread_qc_qualityfilter_minlength`  | `1200`  | Minimum read length in bases.                                                                        |
| `--longread_qc_qualityfilter_maxlength`  | `1800`  | Maximum read length in bases.                                                                        |
| `--longread_qc_qualityfilter_min_mean_q` | `94`    | Filtlong minimum mean quality threshold, expressed as percentage identity rather than a Phred score. |
| `--save_preprocessed_reads`              | `false` | Publish the Porechop_ABI and Filtlong reads.                                                         |

Use `--downsample_n_reads N` to subsample after preprocessing for either long or short reads. Set `--save_downsampled_reads true` to publish the subsampled reads.

### Short-read primer trimming

For short reads, set `--seqtype sr` and provide primers through `--FW_primer` and `--RV_primer`, or through the corresponding samplesheet columns. Nonempty samplesheet values override the parameter for that sample; blank values fall back to the parameter. See an example below:

```bash
nextflow run main.nf \
  --input /data/shortread_samplesheet.csv \
  --outdir results_shortreads \
  --emu_db /data/emu_database \
  --seqtype sr \
  --FW_primer ACTCCTACGGGAGGCAGCAG \
  --RV_primer GGACTACHVGGGTWTCTAAT \
  --run_krona false \
  -profile docker
```

Replace these example primers with those used for your assay. For already primer-trimmed reads, use `--skip_cutadapt true`. Cutadapt defaults to a minimum overlap of 3 bases (`--cutadapt_min_overlap`) and a maximum error rate of 0.1 (`--cutadapt_max_error_rate`). Use `--retain_untrimmed true` to retain reads without primer matches, and `--save_intermediates true` to publish trimmed reads.

### EMU and reporting options

| Parameter                  | Default  | Purpose                                                                                                      |
| -------------------------- | -------- | ------------------------------------------------------------------------------------------------------------ |
| `--min_abundance`          | `0.0001` | Minimum relative abundance for a taxon to be reported.                                                       |
| `--minimap_max_alignments` | `50`     | Maximum number of minimap2 alignments per read.                                                              |
| `--keep_read_assignments`  | `true`   | Write the likelihood of each read belonging to each taxon. Needed for the heatmap and Emuse reports.         |
| `--keep_files`             | `false`  | Publish the minimap2 alignments as SAM files.                                                                |
| `--combine_levels`         | `family` | Taxonomic rank of the tables combining all samples.                                                          |
| `--combine_split_tables`   | `false`  | Write the abundances and lineages of the combined tables to separate files.                                  |
| `--make_heatmap`           | `true`   | Make a read assignment heatmap for each sample.                                                              |
| `--run_krona`              | `true`   | Make a Krona plot for each sample.                                                                           |
| `--phyloseq`               | `false`  | Make a phyloseq object of all samples. Needs at least two samples.                                           |
| `--ctrl_1`, `--ctrl_2`     |          | Sample names of up to two controls to plot each sample against. `--ctrl_2` can only be used with `--ctrl_1`. |
| `--save_merged_reads`      | `true`   | Publish the concatenated input reads of each sample.                                                         |

### Results and working files

See the [output documentation](output.md) for the reports and abundance tables produced by the pipeline.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow.log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

### Updating the pipeline

When running `nextflow run genomic-medicine-sweden/TRANA`, Nextflow downloads and caches the pipeline from GitHub. Update that cached copy with:

```bash
nextflow pull genomic-medicine-sweden/TRANA
```

This does not update a local checkout used with `nextflow run main.nf`; update that checkout separately with Git. For reproducible runs from GitHub, select a release or commit with `-r <revision>`.

## Core Nextflow arguments

> **NB:** These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen).

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Conda) - see below.

> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer enviroment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://hpc.github.io/charliecloud/)
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter or Charliecloud.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command).

#### memory issues

If a process runs out of memory, provide a custom configuration with `-c` and adjust that process's resource request as shown below. Check any `process.resourceLimits` settings in your selected profiles or site configuration, since they can cap CPU, memory, and time requests.

#### Advanced option on process level

The custom config below can be provided to the pipeline via the [`-c`](#-c) parameter.

```nextflow
process {
    withName: 'GMS_TRANA:TRANA:EMU_ABUNDANCE' {
        memory = 50.GB
    }
}
```

> If you get a warning suggesting that the process selector isn't recognised check that the process name has been specified correctly.

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).
