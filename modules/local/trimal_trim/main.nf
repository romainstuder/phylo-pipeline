process TRIMAL_TRIM {
    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    path alignment

    output:
    path "trimmed.fasta"

    script:
    """
    trimal -in ${alignment} -out trimmed.fasta -automated1
    """
}
