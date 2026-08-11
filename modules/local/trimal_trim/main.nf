process TRIMAL_TRIM {
    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    path alignment

    output:
    path "trimmed.fasta", emit: fasta
    path "trimmed.html", emit: html

    script:
    """
    trimal -in ${alignment} -out trimmed.fasta -htmlout trimmed.html -automated1
    """
}
