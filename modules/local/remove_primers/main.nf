process REMOVE_PRIMERS {
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    path alignment

    output:
    path "alignment_trimmed.fasta", emit: fasta

    script:
    """
    remove-primers.py ${alignment}  \
       --write-inner alignment_trimmed.fasta \
       --jalview-features primers.features \
       --jalview-annotation primers.annotation
    """
}
