process MAFFT_ALIGN {
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    path sequences

    output:
    path "aligned.fasta"

    script:
    """
    mafft --auto ${sequences} > aligned.fasta
    """
}
