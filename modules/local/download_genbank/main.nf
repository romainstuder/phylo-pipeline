process DOWNLOAD_GENBANK {
    publishDir "${params.outdir}/sequences", mode: 'copy'

    input:
    val keyword

    output:
    path "genbank_sequences.fasta"

    script:
    """
    # Search GenBank, then cap to max_seqs UIDs locally before fetching FASTA.
    # (efetch's own -stop/-start flags are not reliably honored by this edirect
    # version when piped from esearch, so truncate the UID list with `head`
    # instead -- this also lets the pipeline short-circuit early via SIGPIPE
    # rather than paginating the full result set for broad queries.)
    esearch -db nucleotide -query "${keyword}" | \
    efetch -format uid | \
    head -n ${params.max_seqs} | \
    efetch -db nucleotide -format fasta > genbank_sequences.fasta

    # Check if we got any sequences
    if [ ! -s genbank_sequences.fasta ]; then
        echo "No sequences found for: ${keyword}"
        exit 1
    fi
    """
}
