# genomic-medicine-sweden/TRANA: Output

## Introduction

This document describes the output produced by the pipeline. The directories listed below are created in the directory given by `--outdir` after the pipeline has finished. All paths are relative to that directory. Which directories are present depends on `--seqtype` and the options used.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Merged reads](#merged-reads) - Input reads concatenated per sample
- [FastQC](#fastqc) - Raw read QC
- [NanoPlot](#nanoplot) - Nanopore read QC before and after preprocessing
- [Porechop_ABI](#porechop_abi) - Nanopore adapter trimming
- [Filtlong](#filtlong) - Nanopore read length and quality filtering
- [Cutadapt](#cutadapt) - Short-read primer trimming
- [Seqtk](#seqtk) - Downsampling
- [EMU abundance](#emu-abundance) - Taxonomic abundance per sample
- [EMU combined tables](#emu-combined-tables) - Abundance for all samples in one table
- [Read assignment heatmap](#read-assignment-heatmap) - Read assignment likelihoods per species
- [Control comparison](#control-comparison) - Bar plots comparing samples with up to two controls
- [Krona](#krona) - Interactive taxonomy plots
- [Phyloseq](#phyloseq) - Phyloseq object for analysis in R
- [Emuse](#emuse) - Per-sample HTML report, compared against negative controls
- [YAML files](#yaml-files) - Per-sample result paths for eyrie
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### Merged reads

<details markdown="1">
<summary>Output files</summary>

- `fastq_pass_merged/`
  - `<sample>.merged.fastq.gz`: all input reads for a single-end sample in one file.
  - `<sample>_1.merged.fastq.gz`, `<sample>_2.merged.fastq.gz`: all input reads for a paired-end sample.

</details>

The fastq files of each sample are concatenated before any other step: all files in a barcode directory with `--merge_fastq_pass`, or all rows with the same sample name with `--input`. Published by default; use `--save_merged_reads false` to skip them.

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/`
  - `<sample>_fastqc.html`: FastQC report containing quality metrics.
  - `<sample>_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

![MultiQC - FastQC sequence counts plot](images/mqc_fastqc_counts.png)

![MultiQC - FastQC mean quality scores plot](images/mqc_fastqc_quality.png)

![MultiQC - FastQC adapter content plot](images/mqc_fastqc_adapter.png)

> **NB:** FastQC runs on the merged input reads, before any trimming or filtering. The reports may contain adapter sequence and regions with low quality.

### NanoPlot

<details markdown="1">
<summary>Output files</summary>

- `nanoplot_unprocessed/`
  - `<sample>_nanoplot_unprocessed_NanoPlot-report.html`: NanoPlot report for the merged input reads.
  - `<sample>_nanoplot_unprocessed_NanoStats.txt`: read count, length and quality summary statistics.
  - `<sample>_nanoplot_unprocessed_*.html`: individual length, quality and yield plots.
- `nanoplot_processed/`
  - The same files with the `<sample>_nanoplot_processed_` prefix, for the reads passed to EMU.

</details>

[NanoPlot](https://github.com/wdecoster/NanoPlot) only runs for Nanopore reads (`--seqtype map-ont` or `lr:hq`). `nanoplot_processed/` is only made with `--quality_filtering` or `--downsample_n_reads`, and describes the reads after adapter trimming, filtering and downsampling.

### Porechop_ABI

<details markdown="1">
<summary>Output files</summary>

- `porechop_abi/`
  - `<sample>.porechop_abi.log`: adapters found and the number of reads and bases trimmed.
  - `<sample>.porechop_abi.fastq.gz`: adapter-trimmed reads, only with `--save_preprocessed_reads`.

</details>

[Porechop_ABI](https://github.com/bonsai-team/Porechop_ABI) only runs with `--adapter_trimming`. See [usage](usage.md#long-read-preprocessing) for the adapter options.

### Filtlong

<details markdown="1">
<summary>Output files</summary>

- `filtlong/`
  - `<sample>_filtered.log`: number of reads and bases kept by the filter.
  - `<sample>_filtered.fastq.gz`: filtered reads, only with `--save_preprocessed_reads`.

</details>

[Filtlong](https://github.com/rrwick/Filtlong) keeps Nanopore reads within the length range and above the mean quality set by the `--longread_qc_qualityfilter_*` options. It runs by default; use `--quality_filtering false` to skip it. Samples with no reads left after filtering are not analysed further.

### Cutadapt

<details markdown="1">
<summary>Output files</summary>

- `cutadapt/`
  - `<sample>.trimmed.cutadapt.log`: primer trimming statistics.
  - `trimmed_reads/<sample>.trimmed*.trim.fastq.gz`: primer-trimmed reads, only with `--save_intermediates`.

</details>

[Cutadapt](https://cutadapt.readthedocs.io/) only runs for short reads (`--seqtype sr`) and is skipped with `--skip_cutadapt`.

### Seqtk

<details markdown="1">
<summary>Output files</summary>

- `seqtk/`
  - `<sample>_downsampled.fastq.gz`: randomly subsampled reads, only with `--save_downsampled_reads`.

</details>

[Seqtk](https://github.com/lh3/seqtk) subsamples each sample to `--downsample_n_reads` reads after preprocessing. It only runs when `--downsample_n_reads` is set.

### EMU abundance

<details markdown="1">
<summary>Output files</summary>

- `results/`
  - `<reads>_rel-abundance.tsv`: relative abundance and estimated read counts per taxon, with the full lineage of each taxon.
  - `<reads>_read-assignment-distributions.tsv`: the likelihood of each read belonging to each taxon, with `--keep_read_assignments` (default).
  - `<reads>_emu_alignments.sam`: minimap2 alignments, only with `--keep_files`.
  - `<reads>_unmapped.fastq`: reads that did not map to the database, with `--output_unclassified` (default).
  - `<reads>_unclassified_mapped.fastq`: reads that mapped to the database but to taxa EMU estimated not to be in the sample, with `--output_unclassified` (default).
  - `emu_logs/<sample>_emu_log.log`: EMU log.

</details>

[EMU](https://github.com/treangenlab/emu) estimates the taxonomic composition of each sample. EMU names its files after the reads it was given, so `<reads>` depends on the preprocessing, for example `<sample>_filtered.fastq` after Filtlong. Taxa below `--min_abundance` are left out of the abundance table.

### EMU combined tables

<details markdown="1">
<summary>Output files</summary>

- `results/emu-combined/`
  - `collected_reports_dir/emu-combined-<rank>.tsv`: relative abundance of every taxon in every sample, one column per sample.
  - `collected_reports_counts_dir/emu-combined-<rank>-counts.tsv`: the same table with estimated read counts.
  - `emu_combine_outputs.log`: log of `emu combine-outputs`.

</details>

The abundance tables of all samples are combined at the rank set by `--combine_levels` (default `family`). With `--combine_split_tables`, the abundances and lineages are written to separate tables.

### Read assignment heatmap

<details markdown="1">
<summary>Output files</summary>

- `results/translate_taxids/`
  - `<sample>_read-assignment-distributions_translated.tsv`: the read assignment table with taxonomy IDs replaced by species names.
  - `translate_taxids_log.log`: log of the translation.
- `results/assignment_heatmap/`
  - `<sample>_assignment_heatmap.png`: heatmap of the read assignment likelihoods per species.
  - `assignment_heatmap_logs/<sample>_assignment_heatmap_log.log`: log of the heatmap generation.

</details>

Made by default; use `--make_heatmap false` to skip it.

![Read assignment heatmap](images/medium_Mock_dil_1_2_BC1_assignment_heatmap.png)

### Control comparison

<details markdown="1">
<summary>Output files</summary>

- `results/ctrl_comparison/`
  - `plots_vs_selected_ctrl/<sample>_vs_controls.png`: relative abundance of a sample next to the controls.
  - `plots_vs_selected_ctrl/<sample>_counts_vs_controls.png`: the same comparison with estimated read counts.
  - `ctrl_comparison_log.log`: log of the plot generation.

</details>

Only made when `--ctrl_1` is set, optionally together with `--ctrl_2`, to the sample names of the controls. The plots are based on the combined tables, so they use the `--combine_levels` rank.

![Sample and control comparison, relative abundance](images/medium_Mock_dil_1_2_BC1_vs_controls.png)

### Krona

<details markdown="1">
<summary>Output files</summary>

- `krona/`
  - `<sample>_krona.html`: interactive Krona plot of the sample's taxonomic composition.

</details>

[Krona](https://github.com/marbl/Krona) plots are made by default from the EMU abundance tables and `--krona_taxonomy_tab`. Use `--run_krona false` to skip them.

![Krona plot](images/krona_example_data_.svg)

### Phyloseq

<details markdown="1">
<summary>Output files</summary>

- `combine/`
  - `combined-rel-abundance.tsv`: the abundance tables of all samples in one table, used to build the phyloseq object.
- `phyloseq/`
  - `phyloseq_object.RData`: [phyloseq](https://joey711.github.io/phyloseq/) object with the abundance and taxonomy of all samples.

</details>

Only made with `--phyloseq`, which needs at least two samples.

### Emuse

<details markdown="1">
<summary>Output files</summary>

- `emuse/`
  - `<sample>_emuse_report.html`: a standalone HTML report for each sample, including negative controls.

</details>

[Emuse](https://github.com/kclinmicro/emuse) summarises the EMU abundance and read assignment results for a sample and compares them against all negative controls in the samplesheet. Reports are only made for Nanopore reads with `--keep_read_assignments` and either `--quality_filtering` or `--downsample_n_reads`. With `--emuse_alignment_metrics`, the report also includes alignment identity and coverage. See [usage](usage.md#emuse-reports) for how to mark negative controls.

### YAML files

<details markdown="1">
<summary>Output files</summary>

- `yaml/`
  - `<sample>.yaml`: the location of each of the sample's results in the output directory, and the versions of TRANA, the tools and the databases they were made with.

</details>

These files are used to load a sample's results into [eyrie](https://github.com/SMD-Bioinformatics-Lund/eyrie). They only list results that the run produced, and for paired-end reads the FastQC report of read 1. They contain the absolute path of the output directory, so they need to be regenerated if the results are moved.

The versions of the Emu database and the Krona taxonomy are listed under `database_info`. See [database versions](usage.md#database-versions) for what they mean and how to give the version of your own databases.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. It collects the FastQC, NanoPlot, Porechop_ABI, Filtlong and Cutadapt results, as well as the software versions used. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report_<timestamp>.html`, `execution_timeline_<timestamp>.html`, `execution_trace_<timestamp>.txt` and `pipeline_dag_<timestamp>.html`.
  - `params_<timestamp>.json`: the parameters used for the run.
  - `software_versions.yml`: the versions of all tools used, including those that run after MultiQC and are therefore missing from its report, and `software_versions_<timestamp>.yml`, a copy that is kept when the pipeline is run again with the same output directory.
  - `pipeline_report.html`, `pipeline_report.txt`: only present if `--email` or `--email_on_fail` is used.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
