process MERGE_SEQUENCES {
    publishDir "${params.outdir}/sequences", mode: 'copy'

    input:
    path genbank_fasta
    path bold_fasta

    output:
    path "sequences.fasta"

    script:
    """
    cat ${genbank_fasta} ${bold_fasta} > sequences.fasta
    """
}
