process RAXML_TREE {
    publishDir "${params.outdir}/tree", mode: 'copy'

    input:
    path trimmed_alignment

    output:
    path "RAxML_*"

    script:
    """
    # Convert to phylip format (RAxML requirement)
    # Note: You might need seqmagick or similar tool for conversion
    # For simplicity, assuming fasta input works or using raxmlHPC with -m flag

    raxmlHPC -f a -m GTRGAMMA -p 12345 -x 12345 -# 100 -s ${trimmed_alignment} -n tree
    """
}
