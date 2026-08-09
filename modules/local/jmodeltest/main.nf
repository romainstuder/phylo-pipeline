process JMODELTEST_MODEL {
    publishDir "${params.outdir}/beast/jmodeltest", mode: 'copy'

    input:
    path trimmed_alignment

    output:
    path "jmodeltest_results.txt"

    script:
    // Model selection only -- informs the substitution model chosen when
    // building the BEAST XML in BEAUTi (see --beast_xml); jModelTest does
    // not write the BEAST XML itself. Flags may need adjusting for the
    // installed jModelTest2 build/version.
    """
    jmodeltest -d ${trimmed_alignment} -s ${params.jmodeltest_schemes} -g ${params.jmodeltest_gamma_cat} -i -f -AICc > jmodeltest_results.txt
    """
}
