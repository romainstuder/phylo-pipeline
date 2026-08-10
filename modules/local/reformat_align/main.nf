process REFORMAT_ALIGN {
    publishDir "${params.outdir}/alignment", mode: 'copy'

    input:
    path sequences

    output:
    path "aligned_reformatted.fasta"

    script:
    """
    alignment-reformatter.py --input-fasta ${sequences} --output-fasta aligned_reformatted.fasta --change-letter-case upper --replace-gaps both
    """
}
