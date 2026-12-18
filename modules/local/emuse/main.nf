process EMUSE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
            'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f5/f508fdb203656686c8cff9f44536d1f1734a2d6cbde3dba11e17fee68a3fe125/data':
            'community.wave.seqera.io/library/emuse:1.3.0--86961790df10abcb' }"

    input:
    tuple val(meta), path(emu_files, stageAs: 'trana/results/*'), val(neg_controls), path(neg_control_files, stageAs: 'trana/results/*')
    path multiqc_data, stageAs: 'trana/multiqc/multiqc_data'
    path software_versions, stageAs: 'trana/pipeline_info/software_versions.yml'
    path emuse_config, stageAs: 'trana/emuse_config.toml'

    output:
    tuple val(meta), path("*_emuse_report.html"), emit: html
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def neg_control_args = neg_controls ? "--neg-control ${neg_controls.join(' ')}" : ''
    def config_args = emuse_config ? "--config ${emuse_config}" : ''

    """
    emuse \\
        ${args} \\
        --input-dir trana \\
        --output-file "${prefix}_emuse_report.html" \\
        --sample-name "${meta.id}" \\
        ${neg_control_args} \\
        ${config_args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        emuse: \$(emuse --version | sed 's/^.* //; s/^v//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_emuse_report.html

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        emuse: \$(emuse --version | sed 's/^.* //; s/^v//')
    END_VERSIONS
    """
}
