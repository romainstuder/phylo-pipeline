process BEAST_TREE {
    tag "chain_${chain}"
    publishDir "${params.outdir}/beast/runs", mode: 'copy'

    input:
    val chain
    path beast_xml

    output:
    path "chain${chain}_*.log", emit: logs
    path "chain${chain}_*.trees", emit: trees

    script:
    // beast_xml is expected to be a BEAUTi-generated BEAST XML that already
    // references the trimmed alignment (see README: Bayesian gene tree
    // section) -- generating that XML from scratch is out of scope here.
    // Output file names come from the XML itself, so they're renamed with
    // the chain index to keep independent runs from colliding once collected.
    """
    beast -seed ${chain} -overwrite ${beast_xml}
    for f in *.log; do mv "\$f" "chain${chain}_\$f"; done
    for f in *.trees; do mv "\$f" "chain${chain}_\$f"; done
    """
}
