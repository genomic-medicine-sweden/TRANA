process GENERATE_YAML {
    tag "$meta.id"
    label 'process_single'

    // Requires `pyyaml` which does not have a dedicated container but is in the MultiQC container
    conda "${moduleDir}/env.yaml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/multiqc:1.28--pyhdfd78af_0' :
        'quay.io/biocontainers/multiqc:1.28--pyhdfd78af_0' }"

    // The files are staged in the directories they are published to in outdir
    input:
    tuple val(meta),
        path(rel_abundance, stageAs: 'results/*'),
        path(read_assignment, stageAs: 'results/*'),
        path(fastqc, stageAs: 'fastqc/*'),
        path(krona, stageAs: 'krona/*'),
        path(nanoplot_unprocessed_html, stageAs: 'nanoplot_unprocessed/*'),
        path(nanoplot_unprocessed_stats, stageAs: 'nanoplot_unprocessed/*'),
        path(nanoplot_processed_html, stageAs: 'nanoplot_processed/*'),
        path(nanoplot_processed_stats, stageAs: 'nanoplot_processed/*'),
        path(multiqc_report, stageAs: 'multiqc/*'),
        path(multiqc_data, stageAs: 'multiqc/*')
    val outdir
    path versions, stageAs: 'versions/*'
    val databases

    output:
    tuple val(meta), path(output), emit: yaml
    path "versions.yml"          , emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    output = "${prefix}.yaml"
    def optional_files = [
        '--read-assignment': read_assignment,
        '--fastqc': fastqc,
        '--krona': krona,
        '--nanoplot-unprocessed': [nanoplot_unprocessed_html, nanoplot_unprocessed_stats].flatten().join(' '),
        '--nanoplot-processed': [nanoplot_processed_html, nanoplot_processed_stats].flatten().join(' '),
        '--multiqc-report': multiqc_report,
        '--multiqc-data': multiqc_data
    ].findAll { _option, files -> files }.collect { option, files -> "${option} ${files}" }.join(' ')
    def database_options = databases.collect { database -> "--database '${database.software}' '${database.name}' '${database.version}'" }.join(' ')
    """
    generate_yaml.py \\
        --sample-id "${prefix}" \\
        --outdir "${outdir}" \\
        --output "${output}" \\
        --pipeline-version "${workflow.manifest.version}" \\
        --versions ${versions} \\
        --rel-abundance ${rel_abundance} \\
        ${database_options} \\
        ${optional_files}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        generate_yaml: \$(generate_yaml.py --version | sed 's/generate_yaml.py version //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    output = "${prefix}.yaml"
    """
    touch ${output}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        generate_yaml: \$(generate_yaml.py --version | sed 's/generate_yaml.py version //')
    END_VERSIONS
    """
}
