# TRANA

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A522.10.1-23aa62.svg)](https://www.nextflow.io/)
[![Run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![Run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![Run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

<!-- TODO nf-core: Write a 1-2 sentence summary of what data the pipeline is
for and what it does -->

TRANA (previously known as gms_16S) bioinformatics analysis pipeline for the [EMU tool](https://github.com/treangenlab/emu).

This Nextflow pipeline utilizes FastQC, Nanoplot, MultiQC, Porechop_ABI,
Filtlong, EMU, and Krona. EMU is the tool that does the taxonomic profiling of
16S and ITS rRNA reads. The results are displayed with Krona. Built with Nextflow, it
ensures portability and reproducibility across different computational
infrastructures. It has been tested on Linux and on mac M1 (not recommended,
quite slow). FastQC and Nanoplot performs quality control, Porechop_ABI trims
adapters (optional), Filtlong filters the fastq-files such that only reads close to
the target length (which is ~1500 bp for 16S and ~500 bp for ITS) are used (optional),
EMU assigns taxonomic classifications, and Krona visualises the result table from EMU.
The pipeline enables microbial community analysis, offering insights into the
diversity in samples.

The pipeline is built using [Nextflow](https://www.nextflow.io), a workflow
tool to run tasks across multiple compute infrastructures in a very portable
manner. It uses Docker/Singularity containers making installation trivial and
results highly reproducible. The [Nextflow DSL2](https://www.nextflow.io/docs/latest/dsl2.html)
implementation of this pipeline uses one container per process which makes it much
easier to maintain and update software dependencies.

## Pipeline summary

![TRANA metro map](docs/images/trana_metromap.svg)

The Nanopore and shortread workflow is available.
Minor testing has been done for PacBio and it seems to work.
MultiQC collects only info from FastQC and some information about software versions and
pipeline info.

![Krona plot](docs/images/krona_example_data_.svg)

Krona plot

![Likelihood heatmap per sample](docs/images/medium_Mock_dil_1_2_BC1_assignment_heatmap.png)
Heatmap generated from from likelihood data. Each read has a likelihood that it
is derived from a certain taxon. The likelihoods for a read always sums up to
one.

![sample-control bar plot comparison. Abundance](docs/images/medium_Mock_dil_1_2_BC1_counts_vs_controls.png)
If your data has one or two controls e.g., a negative and a positive control or
spike, then it is possible to generate bar plots for a quick comparison between
each sample and each control. This is supported for absolute abundance and
relative abundance (see image below)

![sample-control bar plot comparison. Relative abundance](docs/images/medium_Mock_dil_1_2_BC1_vs_controls.png)
Relative abundance comparison to controls

## Quick Start

1. Install [Nextflow](https://www.nextflow.io/docs/latest/getstarted.html#installation) (`>=22.10.1`)
2. Install any of [Docker](https://docs.docker.com/engine/installation/),
   [Singularity](https://www.sylabs.io/guides/3.0/user-guide/) (you can follow
   [this tutorial](https://singularity-tutorial.github.io/01-installation/)),
   [Podman](https://podman.io/), [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
   or [Charliecloud](https://hpc.github.io/charliecloud/) for full pipeline
   reproducibility (you can use [Conda](https://conda.io/miniconda.html) both
   to install Nextflow itself and also to manage software within pipelines.
   Please only use it within pipelines as a last resort. See
   [docs](https://nf-co.re/usage/configuration#basic-configuration-profiles)).
3. Add you samples to an input file e.g., `sample_sheet.csv`. See examples.
4. Run `make install` which will decompress all gzipped files in the database
   directories (`assets/databases/emu_database`) and
   (`assets/databases/unite_database`) and the krona/taxonomy directory
   (`assets/databases/krona/taxonomy`)
5. Run your command:

```bash
nextflow run main.nf \
  --input sample_sheet.csv
  --outdir /absolute/path/trana/results \
  --emu_db /absolute/path/trana/assets/databases/emu_database \
  --seqtype map-ont \
   -profile singularity,test \
  --quality_filtering \
  --longread_qc_qualityfilter_minlength 1200 \
  --longread_qc_qualityfilter_maxlength 1800
```

(Note that `map-ont` can be replaced with `lr:hq` for high accuracy ONT
reads with error levels at or below ~1%, resulting in faster execution of the
minimap2 alignment. See [this blog post](https://mbhall88.github.io/post/minimap2-lrhq-preset-testing/)
or and [these release notes](https://github.com/lh3/minimap2/releases/tag/v2.27)
for some more info).

## Runs with Nanopore barcode directories

You can run with or without a sample sheet. If no sample_sheet is used, the
results will be named according to the barcode. If a sample sheet is used the
results will be named after whats in the second column of the sample sheet. Note
that the `--input` flag is not needed when `--merge_fastq_pass` is defined.

Run without barcode sample sheet:

```bash
nextflow run main.nf \
  --outdir /absolute/path/trana/results \
  --emu_db /absolute/path/trana/assets/databases/emu_database \
  --seqtype map-ont \
   -profile singularity,test \
  --quality_filtering \
  --longread_qc_qualityfilter_minlength 1200 \
  --longread_qc_qualityfilter_maxlength 1800 \
  --merge_fastq_pass /absolute/path/trana/fastq_pass/
```

Run with barcode sample sheet:

```bash
nextflow run main.nf \
  --outdir /absolute/path/trana/results \
  --emu_db /absolute/path/to/database/trana/assets/databases/emu_database \
  --seqtype map-ont \
   -profile singularity,test \
  --quality_filtering \
  --longread_qc_qualityfilter_minlength 1200 \
  --longread_qc_qualityfilter_maxlength 1800 \
  --merge_fastq_pass /absolute/path/to/fastq_pass/ \
  --barcodes_samplesheet /absolute/path/barcode/samplesheet/sample_sheet_merge.csv
```

(Again, note that `map-ont` can be replaced with `lr:hq` for high accuracy ONT
reads with error levels at or below ~1%, resulting in faster execution of the
minimap2 alignment. See [this blog post](https://mbhall88.github.io/post/minimap2-lrhq-preset-testing/)
or and [these release notes](https://github.com/lh3/minimap2/releases/tag/v2.27)
for some more info).

## Runs with shortreads

When running TRANA with short reads, the primer sequences are trimmed using
Cutadapt by default using the provided primer sequences. The primer sequences
can be provided in the sample-sheet or passed as arguments (`FW_primer`,
RV_primer). Primer trimming with Cutadapt can be skipped with `--skip_cutadapt`.

The optional samplesheet columns `FW_primer` and `RV_primer` map to
`meta.fw_primer` and `meta.rv_primer`. For each primer independently, a nonempty
samplesheet value takes precedence over the corresponding `--FW_primer` or
`--RV_primer` parameter. A blank cell or omitted column falls back to that
parameter; if neither is set, that primer argument is omitted.

```bash
sample,fastq_1,fastq_2,control_type,FW_primer,RV_primer
SAMPLE,/absolute_path/trana/Sample_R1_001.fastq.gz,/absolute_path/trana/Sample_R2_001.fastq.gz,,GTGCCAGCMGCCGCGGTAA,GGACTACNVGGGTWTCTAAT
```

```bash
nextflow run main.nf \
  --input sample_sheet.csv
  --outdir /absolute/path/trana/results \
  --emu_db /absolute/path/trana/assets/databases/emu_database \
  --seqtype sr \
   -profile singularity
```

```bash
nextflow run main.nf \
  --input sample_sheet.csv
  --outdir /absolute/path/trana/results \
  --emu_db /absolute/path/trana/assets/databases/emu_database \
  --seqtype sr \
   -profile singularity \
  --FW_primer AGCTGNCCTG\
  --RV_primer TGCATNCTGA
```

## Sample sheets

There are two types of sample sheets that can be used:

1. If the fastq files are already concatenated/merged i.e., the fastq-files in
   Nanopore barcode directories have been concatenated already, the `--input` can
   be used. `--input` expects a `.csv` sample sheet starting with `sample`,
   `fastq_1`, and `fastq_2`. Set the optional fourth column, `control_type`,
   to `negative` for negative controls and leave it empty for all other samples.
   Use one sample sheet per sequencing run, since every other sample is compared
   against all negative controls in the sample sheet:

   ```csv
   sample,fastq_1,fastq_2,control_type
   SAMPLE_1,/absolute_path/trana/assets/test_assets/medium_Mock_dil_1_2_BC1.fastq.gz,,
   SAMPLE_2,/absolute_path/trana/assets/test_assets/medium_Mock_dil_1_2_BC3.fastq.gz,,
   NEG_1,/absolute_path/trana/negative_control.fastq.gz,,negative
   ```

   Three-column sample sheets remain valid.

2. If the fastq files are separated in their respective barcode folder i.e., you
   have several fastq files for each sample and they are organized in barcode
   directories in a fastq_pass directory.
   a) If you do not want to create a sample sheet for the barcodes, then the
   results will be named according to the barcode folders. flag
   `--merge_fastq_pass`
   b) If you want your own sample names on the results, then use
   `--merge_fastq_pass` in combination with `--barcodes_samplesheet`. This
   requires a barcode sample sheet which is comma separated. See example file
   `sample_sheet_merge.csv` in `examples` for a demonstration. An optional third
   column, `control_type`, can be set to `negative` for negative controls.

## Porechop_ABI adapter trimming

Use `--adapter_trimming` to trim adapters from Nanopore reads with Porechop_ABI.
This is only needed if the reads were not trimmed during basecalling. By
default, the Porechop adapter database is used, which includes the ONT 16S
barcoding kit adapters. To change this:

- `--custom_adapters <file>` adds your own adapters, e.g. for in-house kits.
- `--discard_database` ignores the Porechop adapter database and only trims the
  custom adapters.
- `--adapter_threshold` sets the minimum percent identity for an adapter to be
  trimmed (default 90).

The custom adapter file has the adapter name on one line, followed by its start
and end sequences (see `assets/test_assets/custom_adapters.txt`):

```
16S_barcode01
ATCGCCTACCGTGACAAGAAAGTTGTCGGTGTCTTTGTG
CACAAAGACACCGACAACTTTCTTGTCACGGTAGGCGAT
```

Use `--save_preprocessed_reads` to publish the trimmed reads to
`<OUTDIR>/porechop_abi`.

## ITS

The pipeline has been extended to support analysis of ITS rRNA reads.

To analyse full-length ITS sequences, run with the param `--krona_ktimporttext`
and preferably use minimum length 300 bp and maximum length 900 bp. To render
an emuse report explicitly stating ITS, set `--emuse_analysis_type its`.
Alternatively, use the ITS profile, with these settings predefined. To define
ITS specific spike-in species for the emuse report, supply a custom emuse
config with `--emuse_config`.

Run without barcode sample sheet and without ITS profile:

```bash
nextflow run main.nf \
  --outdir /absolute/path/trana/results \
  --emu_db /absolute/path/trana/assets/databases/unite_database \
  --seqtype map-ont \
   -profile singularity \
  --quality_filtering \
  --longread_qc_qualityfilter_minlength 300 \
  --longread_qc_qualityfilter_maxlength 900 \
  --merge_fastq_pass /absolute/path/trana/fastq_pass/ \
  --krona_ktimporttext \
  --emuse_analysis_type its \
  --emuse_config /absolute/path/emuse_config.toml
```

Run with barcode sample sheet and ITS profile:

```bash
nextflow run main.nf \
  --outdir /absolute/path/trana/results \
  --emu_db /absolute/path/trana/assets/databases/unite_database \
  --seqtype map-ont \
   -profile singularity,its \
  --merge_fastq_pass /absolute/path/fastq_pass/ \
  --barcodes_samplesheet /absolute/path/barcode/samplesheet/sample_sheet_merge.csv \
  --emuse_config /absolute/path/emuse_config.toml
```

## Useful env variables

```config
NXF_WORK = working directory. # work directory,
                              # set this to a shared place.
                              # export NXF_WORK=/path/to/your/working/dir
APPTAINER_TMPDIR
NXF_SINGULARITY_CACHEDIR
APPTAINER_CACHEDIR
```

## Multiqc report

FastQC results will be shown only for unprocessed reads. For runs using the
`map-ont` or `lr:hq` parameter to the `--seqtype` flag, qc-results from
nanoplot will be shown for unprocessed and processed reads.

## Useful commands for developers

Note that there is a `Makefile` available with a few useful commands to use
when developing:

- `make check` to run most checks that are also run on CI:
  `pre-commit`/`prettier`, `nf-core` lint, and `nf-test test`).
  - **Note:** It is a good idea to run this command before pushing your changes
    to a new pull request!
- `make precommit` to only run pre-commit/prettier.
- `make lint` to run the nf-core lint checks.
- `make test` to run the nf-test tests.

**Tip:** To see which make commands are available, you can always type `make ` and
then hit `TAB` twice.

## Databases

The bundled EMU database at `assets/databases/emu_database` is intended for
analysis of 16S. It is prebuilt by EMU.

The bundled UNITE database at `assets/databases/unite_database` is intended for
ITS analysis. It is prepared for EMU compatibility using the [`prep_Unite_for_Emu.py` script](https://osf.io/56uf7/files/rgu9p)
from the EMU authors with [`sh_general_release_dynamic_20.11.2026_dev`](https://doi.plutof.ut.ee/doi/10.15156/BIO/3671841)
from UNITE, and built using `emu build-database`. This database is currently
incompatible with `--phyloseq`. A future release aims to add support for this
functionality.

Please note that this is a general UNITE release not specifically adapted to
clinical samples, and may contain misannotations.

## Credits

TRANA was originally written by [@fwa93](https://github.com/fwa93) and is further developed and
maintained by gms-mikro from Genomic Medicine Sweden:
@ryanjameskennedy
@samuell
@sofstam
@AnderssonOlivia
@kdannenberg
@ikarls
@bokelund
@AnnaNoren

This pipeline is not a formal nf-core pipeline but it partly uses code and
infrastructure developed and maintained by the [nf-core](https://nf-co.re)
community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/master/LICENSE).

> The nf-core framework for community-curated bioinformatics pipelines.
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes
> Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven
> Nahnsen.
>
> Nat Biotechnol. 2020 Feb 13. doi: 10.1038/s41587-020-0439-x.
> In addition, references of tools and data used in this pipeline are as follows:

### [Nextflow](https://pubmed.ncbi.nlm.nih.gov/28398311/)

> Di Tommaso P, Chatzou M, Floden EW, Barja PP, Palumbo E, Notredame C.
> Nextflow enables reproducible computational workflows. Nat Biotechnol. 2017
> Apr 11;35(4):316-319. doi: 10.1038/nbt.3820. PubMed PMID: 2839>

### Pipeline tools

- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)

- [MultiQC](https://pubmed.ncbi.nlm.nih.gov/27312411/)

  > Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis
  > results for multiple tools and samples in a single report. Bioinformatics.
  > 2016 Oct 1;32(19):3047-8. doi: 10.1093/bioinformatics/btw354.>

- [emuse](https://github.com/kclinmicro/emuse)

### Software packaging/containerisation tools

- [Anaconda](https://anaconda.com)

  > Anaconda Software Distribution. Computer software. Vers. 2-2.4.0. Anaconda,
  > Nov. 2016. Web.

- [Bioconda](https://pubmed.ncbi.nlm.nih.gov/29967506/)

  > Grüning B, Dale R, Sjödin A, Chapman BA, Rowe J, Tomkins-Tinch CH, Valieris
  > R, Köster J; Bioconda Team. Bioconda: sustainable and comprehensive
  > software distribution for the life sciences. Nat Methods. 2018>

- [BioContainers](https://pubmed.ncbi.nlm.nih.gov/28379341/)

  > da Veiga Leprevost F, Grüning B, Aflitos SA, Röst HL, Uszkoreit J, Barsnes
  > H, Vaudel M, Moreno P, Gatto L, Weber J, Bai M, Jimenez RC, Sachsenberg T,
  > Pfeuffer J, Alvarez RV, Griss J, Nesvizhskii AI, Perez-R>

- [Docker](https://dl.acm.org/doi/10.5555/2600239.2600241)

- [Singularity](https://pubmed.ncbi.nlm.nih.gov/28494014/)

  > Kurtzer GM, Sochat V, Bauer MW. Singularity: Scientific containers for
  > mobility of compute. PLoS One. 2017 May 11;12(5):e0177459. doi:
  > 10.1371/journal.pone.0177459. eCollection 2017. PubMed PMID: 28494014; >

- [EMU](https://github.com/treangenlab/emu)
  > Kristen D. Curry et al., “Emu: Species-Level Microbial Community Profiling
  > of Full-Length 16S RRNA Oxford Nanopore Sequencing Data,” Nature Methods,
  > June 30, 2022, 1–9, https://doi.org/10.1038/s41592-022-015>

### Databases

- [UNITE](https://unite.ut.ee/)
  > Abarenkov, Kessy; Zirk, Allan; Piirmann, Timo; Pöhönen, Raivo; Ivanov,
  > Filipp; Nilsson, R. Henrik; Kõljalg, Urmas (2026): UNITE general FASTA
  > release for Fungi. Version 20.11.2026. UNITE Community.
  > https://doi.org/10.15156/BIO/3671841

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment
lines below and update Zenodo doi and badge at the top of this file. -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

An extensive list of references for the tools used by the pipeline can be found
in the [`CITATIONS.md`](CITATIONS.md) file.
