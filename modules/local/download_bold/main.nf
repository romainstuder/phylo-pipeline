process DOWNLOAD_BOLD {
    publishDir "${params.outdir}/sequences", mode: 'copy'

    input:
    val bold_taxon
    val bold_marker

    output:
    path "bold_sequences.fasta"

    script:
    """
    # Download sequences from BOLD v3 public API
    curl -s "http://v3.boldsystems.org/index.php/API_Public/sequence?taxon=${bold_taxon}&marker=${bold_marker}" \
        > bold_raw.fasta

    # Limit to max_seqs sequences (count FASTA headers)
    awk '/^>/ { count++ } count > ${params.max_seqs} { exit } { print }' \
        bold_raw.fasta > bold_sequences.fasta

    rm -f bold_raw.fasta

    # Check if we got any sequences
    if [ ! -s bold_sequences.fasta ]; then
        echo "No sequences found on BOLD for taxon: ${bold_taxon}, marker: ${bold_marker}"
        exit 1
    fi
    """
}
