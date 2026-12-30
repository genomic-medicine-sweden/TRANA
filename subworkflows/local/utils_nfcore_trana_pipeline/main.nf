//
// Subworkflow with functionality specific to the genomic-medicine-sweden/TRANA pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CAT_FASTQ                  } from '../../../modules/nf-core/cat/fastq/main.nf'

include { UTILS_NFSCHEMA_PLUGIN      } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap           } from 'plugin/nf-schema'
include { samplesheetToList          } from 'plugin/nf-schema'
include { completionEmail            } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary          } from '../../nf-core/utils_nfcore_pipeline'
include { imNotification             } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE      } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE    } from '../../nf-core/utils_nextflow_pipeline'


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version                 // boolean: Display version and exit
    validate_params         // boolean: Boolean whether to validate parameters against the schema at runtime
    parameters_schema       // string:  Path to the parameters JSON schema.
    monochrome_logs         // boolean: Do not use coloured log outputs
    nextflow_cli_args       // array:   List of positional nextflow CLI args
    outdir                  // string:  The output directory where the results will be saved
    samplesheet             // string:  Path to input samplesheet
    barcodes_samplesheet    // string:  Path to input barcodes samplesheet
    merge_fastq_pass        // string:  Path to directory ONT fastq_pass dir

    main:

    ch_versions = channel.empty()

    // nf-schema prints the help message, but doesn't stop the pipeline
    if (params.help || params.help_full) {
        System.exit(0)
    }

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //
    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        parameters_schema
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    // Check input path parameters to see if they exist
    def checkPathParamList = !merge_fastq_pass ? [params.input] : []
    checkPathParamList += [params.multiqc_config, params.fasta]
    checkPathParamList.findAll { it }.each { path ->
        if (!file(path).exists()) {
            exit 1, "ERROR: File path does not exist: ${path}"
        }
    }

    if (isEnabled(params.adapter_trimming) && isEnabled(params.discard_adapter_database) && !params.custom_adapters) {
        error("--discard_adapter_database requires --custom_adapters")
    }

    //
    // Build the channel of reads to concatenate: one sample per barcode/barcode-samplesheet
    // entry, or one sample per group of samplesheet runs
    //
    if ( merge_fastq_pass && !barcodes_samplesheet ) {
        // one sample per barcode directory, named after the barcode
        Channel
            .fromPath("${merge_fastq_pass}/barcode*", type: 'dir')
            .ifEmpty { error "No barcode directories found in ${merge_fastq_pass}" }
            .map { barcode_dir -> [ [ id: barcode_dir.name, single_end: true ], file("${barcode_dir}/*.fastq.gz") ] }
            .set { ch_cat_fastq_input }

    } else if ( merge_fastq_pass && barcodes_samplesheet ) {
        // map each barcode directory to the sample id given in the barcodes samplesheet
        Channel
            .fromPath(barcodes_samplesheet)
            .splitCsv(header: ['barcode', 'sample_id', 'control_type'])
            .filter { row -> row.barcode != 'barcode' }
            .filter { row ->
                if ( !file("${merge_fastq_pass}/${row.barcode}").exists() ) {
                    log.error "Barcode '${row.barcode}' not found in fastq directory '${file(merge_fastq_pass)}'"
                    return false
                }
                return true
            }
            .map { row -> [ [ id: row.sample_id, single_end: true, control_type: validateControlType(row) ], file("${merge_fastq_pass}/${row.barcode}/*.fastq.gz") ] }
            .set { ch_cat_fastq_input }

    } else if ( !merge_fastq_pass && !barcodes_samplesheet && samplesheet ) {
        channel.value(samplesheet)
            .flatMap { samplesheet_path ->
                samplesheetToList(samplesheet_path, "${projectDir}/assets/schema_input.json")
            }
            .map {
                meta, fastq_1, fastq_2 ->
                    if (!fastq_2) {
                        return [ meta.id, meta + [ single_end:true ], [ fastq_1 ] ]
                    } else {
                        return [ meta.id, meta + [ single_end:false ], [ fastq_1, fastq_2 ] ]
                    }
            }
            .groupTuple()
            .map { validateInputSamplesheet( it ) }
            .set { ch_cat_fastq_input }
    } else {
        error "Invalid input. Please specify either '--input' or '--merge_fastq_pass' (and '--barcodes_samplesheet' if available)."
    }

    //
    // MODULE: Concatenate input read files (per barcode/sample, or across runs of the same sample)
    //
    CAT_FASTQ(ch_cat_fastq_input)
    ch_versions = ch_versions.mix(CAT_FASTQ.out.versions_cat)
    CAT_FASTQ.out.reads.set { ch_reads }

    emit:
    reads       = ch_reads            // channel: [ val(meta), [ reads ] ]
    versions    = ch_versions         // channel: [ versions.yml ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    hook_url        //  string: hook URL for notifications
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: params.parameters_schema)

    workflow.onComplete {
        //
        // Completion email and summary
        //
        if (email || email_on_fail) {
            completionEmail(summary_params, email, email_on_fail, plaintext_email, outdir, monochrome_logs, multiqc_report)
        }
        completionSummary(monochrome_logs)
        //
        // Instant message notification
        //
        if (hook_url) {
            imNotification(summary_params, hook_url)
        }
    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs: https://nf-co.re/docs/usage/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Whether a yes/no parameter is on. From Nextflow 26.04, its value is text if it's given on the command line
//
def isEnabled(param) {
    return param.toString().toBoolean()
}

//
// Validate channels from input samplesheet
//
def validateControlType(row) {
    def control_type = row.control_type ?: ''
    if (!(control_type in ['', 'negative'])) {
        error("Please check barcodes samplesheet -> Control type must be 'negative', or empty for all other samples: ${row.sample_id}")
    }
    return control_type
}

def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ meta -> meta.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }

    def control_types = metas.collect{ meta -> meta.control_type ?: '' }.unique()
    if (control_types.size() != 1) {
        error("Please check input samplesheet -> Multiple runs of a sample must have the same control type: ${metas[0].id}")
    }

    // Flatten fastqs from all runs so CAT_FASTQ can merge them per sample
    return [ metas[0], fastqs.flatten() ]
}

//
// List the databases with a known version: the ones bundled with TRANA, and custom ones if the user gives their version
//
def databasesUsed(emu_db) {
    def bundled_databases = "${projectDir}/assets/databases"
    def bundled_emu_db_version = '2020-09-17'
    def bundled_krona_taxonomy_version = '2023-06'

    def emu_db_version = params.emu_db_version
    if (!emu_db_version && file(emu_db) == file("${bundled_databases}/emu_database")) {
        emu_db_version = bundled_emu_db_version
    }
    def krona_taxonomy_version = params.krona_taxonomy_version
    if (!krona_taxonomy_version && file(params.krona_taxonomy_tab) == file("${bundled_databases}/krona/taxonomy/taxonomy.tab")) {
        krona_taxonomy_version = bundled_krona_taxonomy_version
    }

    def databases = []
    if (emu_db_version) {
        databases << [software: 'emu', name: 'emu_database', version: emu_db_version]
    }
    if (isEnabled(params.run_krona) && krona_taxonomy_version) {
        databases << [software: 'krona', name: 'ncbi_taxonomy', version: krona_taxonomy_version]
    }
    return databases
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // TODO nf-core: Optionally add in-text citation tools to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "FastQC (Andrews 2010),",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // TODO nf-core: Optionally add bibliographic entries to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // TODO nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
