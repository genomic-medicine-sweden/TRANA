/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { paramsSummaryMap                       } from 'plugin/nf-schema'
include { softwareVersionsToYAML                 } from '../subworkflows/nf-core/utils_nfcore_pipeline/main.nf'
include { paramsSummaryMultiqc                   } from '../subworkflows/nf-core/utils_nfcore_pipeline/main.nf'
include { methodsDescriptionText                 } from '../subworkflows/local/utils_nfcore_trana_pipeline/main.nf'
include { databasesUsed                          } from '../subworkflows/local/utils_nfcore_trana_pipeline/main.nf'
include { isEnabled                              } from '../subworkflows/local/utils_nfcore_trana_pipeline/main.nf'
include { GENERATE_YAML                          } from '../modules/local/generate_yaml/main.nf'
include { EMU_ABUNDANCE                          } from '../modules/local/emu/abundance/main.nf'
include { KRONA_KTIMPORTTAXONOMY                 } from '../modules/nf-core/krona/ktimporttaxonomy/main.nf'
include { CUSTOM_DUMPSOFTWAREVERSIONS            } from '../modules/nf-core/custom/dumpsoftwareversions/main.nf'
include { CUSTOM_DUMPSOFTWAREVERSIONS as DUMPSOFTWAREVERSIONS_REPORTS } from '../modules/nf-core/custom/dumpsoftwareversions/main.nf'
include { MULTIQC                                } from '../modules/nf-core/multiqc/main.nf'
include { FASTQC                                 } from '../modules/nf-core/fastqc/main.nf'
include { CUTADAPT                               } from '../modules/nf-core/cutadapt/main.nf'
include { NANOPLOT as NANOPLOT_UNPROCESSED_READS } from '../modules/nf-core/nanoplot/main.nf'
include { NANOPLOT as NANOPLOT_PROCESSED_READS   } from '../modules/nf-core/nanoplot/main.nf'
include { PORECHOP_ABI                           } from '../modules/nf-core/porechop/abi/main.nf'
include { SEQTK_SAMPLE                           } from '../modules/nf-core/seqtk/sample/main.nf'
include { FILTLONG                               } from '../modules/nf-core/filtlong/main.nf'
include { EMU_COMBINE_OUTPUTS                    } from '../modules/local/emu/combine_outputs/main.nf'
include { EMUSE                                  } from '../modules/local/emuse/main.nf'
include { COMBINE_REPORTS                        } from '../modules/local/phyloseq/main.nf'
include { PHYLOSEQ_OBJECT                        } from '../modules/local/phyloseq/main.nf'
include { ASSIGNMENT_HEATMAP                     } from '../modules/local/assignment_heatmap/main.nf'
include { CTRL_COMPARISON                        } from '../modules/local/ctrl_comparison/main.nf'
include { TRANSLATE_TAXIDS                       } from '../modules/local/translate_taxids/main.nf'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow TRANA {

    take:
    ch_reads        // channel: reads from PIPELINE_INITIALISATION
    outdir

    main:

    if (params.db) {
        log.warn("--db is deprecated and will be removed in a future release, use --emu_db instead")
    }
    def emu_db = params.db ?: params.emu_db
    def downsample_n_reads = params.downsample_n_reads as Integer
    if (params.combine_counts != null) {
        log.warn("--combine_counts is deprecated and ignored, since both the abundance and the count tables are always written. It will be removed in a future release")
    }
    if (params.master_template) {
        log.warn("--master_template is deprecated and ignored, since the master HTML report has been removed. It will be removed in a future release")
    }

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()

    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")

    // MODULE: Run FastQC
    FASTQC (ch_reads)
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect{it[1]}.ifEmpty([]))

    ch_versions = ch_versions.mix(FASTQC.out.versions)
    if (params.seqtype in ["map-ont", "lr:hq"]) {

        // MODULE: Run NANOPLOT_UNPROCESSED_READS
        NANOPLOT_UNPROCESSED_READS(ch_reads)
        ch_versions = ch_versions.mix(NANOPLOT_UNPROCESSED_READS.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(
            NANOPLOT_UNPROCESSED_READS.out.txt.collect{ it[1] }
        )

        // Optional adapter trimming
        if (isEnabled(params.adapter_trimming)) {
            // MODULE: Run Porechop to trim ONT adapters
            PORECHOP_ABI(
                ch_reads,
                params.custom_adapters ? file(params.custom_adapters) : []
            )

            PORECHOP_ABI.out.reads.set{ ch_optionally_trimmed_reads }

            ch_versions = ch_versions.mix(PORECHOP_ABI.out.versions.first())
            ch_multiqc_files = ch_multiqc_files.mix(
                PORECHOP_ABI.out.log.collect{ it[1] }
            )
        } else {
            ch_reads.set{ ch_optionally_trimmed_reads }
        }

        // Optional quality filtering
        if (isEnabled(params.quality_filtering)) {
            // MODULE: Run filtlong to filter on read length
            FILTLONG(ch_optionally_trimmed_reads.map {
                meta, reads -> [meta, [], reads]
            }).reads.set { ch_processed_reads }

            // Split channels into read files with or without read content
            ch_processed_reads
            .branch { it ->
                passed: it[1].size() > 20
                failed: it[1].size() <= 20
            }.set { ch_processed_filtered_reads }

            ch_processed_filtered_reads.passed.set { ch_processed_passed_reads }

            ch_versions = ch_versions.mix(FILTLONG.out.versions.first())
            ch_multiqc_files = ch_multiqc_files.mix(
                FILTLONG.out.log.collect{ it[1] }
            )
        } else {
            ch_optionally_trimmed_reads.set{ ch_processed_passed_reads }
        }

    } else if (params.seqtype == "sr") {

        // MODULE: Run cutadapt to trim short-reads adapters
        if (!isEnabled(params.skip_cutadapt)) {
            CUTADAPT(ch_reads)
            CUTADAPT.out.reads.set { ch_processed_passed_reads }
            ch_versions = ch_versions.mix(CUTADAPT.out.versions.first())
            ch_multiqc_files = ch_multiqc_files.mix(
                CUTADAPT.out.log.collect{ it[1] }
            )
        } else {
            ch_reads.set { ch_processed_passed_reads }
        }
    } else {
        error "Invalid seqtype. Please specify either 'map-ont', 'lr:hq' or 'sr'."
    }

    if ( downsample_n_reads ) {
        // MODULE: Downsample reads
        SEQTK_SAMPLE(
            ch_processed_passed_reads.map { meta, reads -> tuple(meta, reads, downsample_n_reads) }
            ).reads.set { ch_processed_optionally_sampled_reads }
        ch_versions = ch_versions.mix(SEQTK_SAMPLE.out.versions)
    } else {
        ch_processed_passed_reads.set{ ch_processed_optionally_sampled_reads }
    }
    if ( params.seqtype in ["map-ont", "lr:hq"] && (isEnabled(params.quality_filtering) || downsample_n_reads)) {
        // MODULE: run NANOPLOT_PROCESSED_READS
        NANOPLOT_PROCESSED_READS(ch_processed_optionally_sampled_reads)
        ch_versions = ch_versions.mix(NANOPLOT_PROCESSED_READS.out.versions)
        ch_multiqc_files = ch_multiqc_files.mix(
        NANOPLOT_PROCESSED_READS.out.txt.collect{ it[1] }
        )
    }

    // MODULE: run EMU abundance calculation
    EMU_ABUNDANCE(
        ch_processed_optionally_sampled_reads,
        file(emu_db, checkIfExists: true)
    )
    ch_versions = ch_versions.mix(EMU_ABUNDANCE.out.versions)
    if (isEnabled(params.run_krona)) {
        // MODULE: Run krona plot
        KRONA_KTIMPORTTAXONOMY(
            EMU_ABUNDANCE.out.report,
            file(params.krona_taxonomy_tab, checkIfExists: true)
        )
        ch_versions = ch_versions.mix(KRONA_KTIMPORTTAXONOMY.out.versions.first())
    }

    // MODULE: run translate_taxids
    if (isEnabled(params.make_heatmap)) {
        TRANSLATE_TAXIDS(
            EMU_ABUNDANCE.out.assignment_report,
            file(emu_db, checkIfExists: true)
        )
        ch_versions = ch_versions.mix(TRANSLATE_TAXIDS.out.versions)

        // Module: run assignment_heatmap
        ASSIGNMENT_HEATMAP(TRANSLATE_TAXIDS.out.assignment_translated_report)
        ch_versions = ch_versions.mix(ASSIGNMENT_HEATMAP.out.versions)
    }
    // MODULE: run emu combine-outputs
    ch_emu_combine_input_files = channel.empty()
    // Collect all reports into a single list containing the paths
    ch_emu_combine_input_files = EMU_ABUNDANCE.out.report
        .map { it[1] }  // Extract only the file path from the tuple (meta, path)
        .collect()
        .set { collected_files }
    EMU_COMBINE_OUTPUTS(collected_files)
    ch_versions = ch_versions.mix(EMU_COMBINE_OUTPUTS.out.versions)

    // MODULE: run ctrl_comparison
    if (params.ctrl_1) {
        CTRL_COMPARISON(EMU_COMBINE_OUTPUTS.out.combined_report,EMU_COMBINE_OUTPUTS.out.combined_counts_report)
        ch_versions = ch_versions.mix(CTRL_COMPARISON.out.versions)
    }
    // MODULE: Generate PHYLOSEQ object
    if (isEnabled(params.phyloseq)) {
        report_ch = EMU_ABUNDANCE.out.report
        all_reports_ch = report_ch
            .map { meta, path -> path }
            .collect()
        COMBINE_REPORTS (
            all_reports_ch
        )

        PHYLOSEQ_OBJECT (
            COMBINE_REPORTS.out.combinedreport,
            file("${emu_db}/taxonomy.tsv", checkIfExists: true)
        )

        ch_versions = ch_versions.mix(PHYLOSEQ_OBJECT.out.versions)
    }

    // MODULE: Collect the tool versions shown in the MultiQC and Emuse reports
    DUMPSOFTWAREVERSIONS_REPORTS(
        ch_versions.unique().collectFile(name: 'collated_versions_reports.yml')
    )

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    COLLECT REPORTS & MultiQC
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

    // MODULE: MultiQC

    ch_multiqc_config           = channel.fromPath("$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config    = params.multiqc_config ? channel.fromPath(params.multiqc_config, checkIfExists: true) : channel.empty()
    ch_multiqc_logo             = params.multiqc_logo   ? channel.fromPath(params.multiqc_logo, checkIfExists: true) : channel.empty()
    ch_multiqc_custom_methods_description = params.multiqc_methods_description ? file(params.multiqc_methods_description, checkIfExists: true) : file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)

    ch_workflow_summary         = channel.value(paramsSummaryMultiqc(summary_params))
    ch_methods_description      = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml'))
    ch_multiqc_files = ch_multiqc_files.mix(DUMPSOFTWAREVERSIONS_REPORTS.out.mqc_yml.collect())

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        []
    )
    multiqc_report = MULTIQC.out.report.toList()
    ch_versions = ch_versions.mix(MULTIQC.out.versions)

    // MODULE: Write the location of each sample's results for Eyrie
    def has_nanoplot_unprocessed = params.seqtype in ["map-ont", "lr:hq"]
    def has_nanoplot_processed   = has_nanoplot_unprocessed && (isEnabled(params.quality_filtering) || downsample_n_reads)

    ch_meta                       = EMU_ABUNDANCE.out.report.map { meta, _report -> [ meta, [] ] }
    ch_read_assignment            = isEnabled(params.keep_read_assignments) ? EMU_ABUNDANCE.out.assignment_report : ch_meta
    ch_krona                      = isEnabled(params.run_krona) ? KRONA_KTIMPORTTAXONOMY.out.html : ch_meta
    ch_nanoplot_unprocessed_html  = has_nanoplot_unprocessed ? NANOPLOT_UNPROCESSED_READS.out.html : ch_meta
    ch_nanoplot_unprocessed_stats = has_nanoplot_unprocessed ? NANOPLOT_UNPROCESSED_READS.out.txt : ch_meta
    ch_nanoplot_processed_html    = has_nanoplot_processed ? NANOPLOT_PROCESSED_READS.out.html : ch_meta
    ch_nanoplot_processed_stats   = has_nanoplot_processed ? NANOPLOT_PROCESSED_READS.out.txt : ch_meta

    EMU_ABUNDANCE.out.report
        .join(ch_read_assignment)
        .join(FASTQC.out.html)
        .join(ch_krona)
        .join(ch_nanoplot_unprocessed_html)
        .join(ch_nanoplot_unprocessed_stats)
        .join(ch_nanoplot_processed_html)
        .join(ch_nanoplot_processed_stats)
        .combine(MULTIQC.out.report)
        .combine(MULTIQC.out.data)
        .set { generate_yaml_input }

    GENERATE_YAML(
        generate_yaml_input,
        file(outdir).toAbsolutePath().toString(),
        DUMPSOFTWAREVERSIONS_REPORTS.out.yml.mix(MULTIQC.out.versions).collect(),
        databasesUsed(emu_db)
    )
    ch_versions = ch_versions.mix(GENERATE_YAML.out.versions.first())

    // MODULE: Generate Emuse reports, which require read assignments and NanoPlot statistics for processed reads
    ch_emuse_html = channel.empty()
    if (
        isEnabled(params.keep_read_assignments)
        && params.seqtype in ["map-ont", "lr:hq"]
        && (isEnabled(params.quality_filtering) || downsample_n_reads)
    ) {
        ch_emuse_tables = EMU_ABUNDANCE.out.report.join(EMU_ABUNDANCE.out.assignment_report)
        ch_emuse_results = isEnabled(params.emuse_alignment_metrics) ? ch_emuse_tables.join(EMU_ABUNDANCE.out.samfile) : ch_emuse_tables
        ch_emuse_samples = ch_emuse_results.map { row -> [ row[0], row.drop(1) ] }

        ch_emuse_samples
            .branch { meta, _emu_files ->
                negative_control: meta.control_type == 'negative'
                other: true
            }
            .set { ch_emuse_branched }

        ch_emuse_branched.negative_control
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            .map { controls -> [ controls.collect { control -> control[0].id }, controls.collectMany { control -> control[1] } ] }
            .set { ch_negative_controls }

        ch_emuse_branched.other
            .combine(ch_negative_controls)
            .mix(ch_emuse_branched.negative_control.map { meta, emu_files -> [ meta, emu_files, [], [] ] })
            .set { ch_emuse_input }

        EMUSE(
            ch_emuse_input,
            MULTIQC.out.data.first(),
            DUMPSOFTWAREVERSIONS_REPORTS.out.yml.first()
        )
        ch_emuse_html = EMUSE.out.html
        ch_versions = ch_versions.mix(EMUSE.out.versions.first())
    }

    // MODULE: Publish the versions of all tools, including those that run after MultiQC
    CUSTOM_DUMPSOFTWAREVERSIONS(
        ch_versions.unique().collectFile(name: 'collated_versions.yml')
    )

    emit:
    emuse_html              = ch_emuse_html                      // channel: [ meta, path(*_emuse_report.html) ]
    versions                = ch_versions                        // channel: [ path(versions.yml) ]
    nanostats_unprocessed   = (params.seqtype in ["map-ont", "lr:hq"]) ? NANOPLOT_UNPROCESSED_READS.out.txt : channel.empty()  // channel: [ path(master.html) ]
    nanostats_processed     = (params.seqtype in ["map-ont", "lr:hq"] && (isEnabled(params.quality_filtering) || downsample_n_reads)) ? NANOPLOT_PROCESSED_READS.out.txt   : channel.empty()  // channel: [ path(master.html) ]
    multiqc_report          = multiqc_report
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
