process REORDER_COLS_FOR_KRONA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/krona:2.8.1--pl5321hdfd78af_1':
        'quay.io/biocontainers/krona:2.8.1--pl5321hdfd78af_1' }"

    input:
    tuple val(meta), path(abundance_file)

    output:
    tuple val(meta), path("${meta.id}-reordered.tsv"), emit: reordered
    path "versions.yml"                              , emit: versions

    script:
    """
    awk 'BEGIN{
        # Set tab as separator
        FS=OFS="\\t"
    }
        NR==1 {
            # Identify estimated counts and taxonomic ranks from header
            for (i=1; i<=NF; i++) {
                if (\$i == "estimated counts") {
                    estimated_counts_col=i
                } else if (\$i != "tax_id" && \$i != "abundance") {
                    ranks[++n_ranks] = i
                }
            }

            # Check that estimated counts column exists
            if (!estimated_counts_col) {
                print "ERROR: Missing 'estimated counts' column" > "/dev/stderr"
                exit 1
            }
            next
        }
        {
            # Print estimated counts followed by taxonomic ranks in reverse order
            printf "%s", \$(estimated_counts_col)
            for (i=n_ranks; i>=1; i--) {
                printf "%s%s", OFS, \$(ranks[i])
            }
            printf "\\n"
        }' ${abundance_file} > ${meta.id}-reordered.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mawk: \$(mawk -W version 2>&1 | head -n 1 | sed 's/^mawk //')
    END_VERSIONS
    """
}
