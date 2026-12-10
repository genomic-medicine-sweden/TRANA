process REORDER_FOR_KRONA {
    tag "$meta.id"

    input:
    tuple val(meta), path(abundance_file)

    output:
    tuple val(meta), path("${meta.id}-reordered.tsv"), emit: reordered

    script:
    """
    awk 'BEGIN{FS=OFS="\\t"}
    NR==1 {
        for (i=1; i<=NF; i++) col[\$i]=i
    }
    {
        print \$(col["estimated counts"]), \$(col["superkingdom"]), \$(col["phylum"]), \$(col["class"]), \$(col["order"]), \$(col["family"]), \$(col["genus"]), \$(col["species"])
    }' ${abundance_file} > ${meta.id}-reordered.tsv
    """
}
