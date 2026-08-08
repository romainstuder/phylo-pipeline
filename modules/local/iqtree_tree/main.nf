process IQTREE_TREE {
    publishDir "${params.outdir}/tree", mode: 'copy'

    input:
    path trimmed_alignment

    output:
    path "iqtree_*"

    script:
    """
    iqtree3 -s ${trimmed_alignment} -m MFP -bb 1000 -T AUTO -pre iqtree_tree
    """
}
