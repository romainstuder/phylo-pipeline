process TRACER_CHECK {
    publishDir "${params.outdir}/beast/combined", mode: 'copy'

    input:
    path combined_log

    output:
    path "tracer_summary.txt"

    script:
    // Tracer itself is GUI-only; loganalyser (bundled with BEAST) reports
    // the same per-parameter ESS/summary statistics from the command line,
    // used here as a scriptable stand-in for the usual manual convergence
    // check (paper's threshold: ESS > 200 for all parameters).
    // Burn-in is 0 here since LOGCOMBINER already discarded it.
    """
    loganalyser -burnin 0 ${combined_log} tracer_summary.txt
    """
}
