process LOGCOMBINER {
    publishDir "${params.outdir}/beast/combined", mode: 'copy'

    input:
    path logs
    path trees

    output:
    path "combined.log", emit: log
    path "combined.trees", emit: trees

    script:
    def log_args   = logs.collect { f -> "-log ${f}" }.join(' ')
    def trees_args = trees.collect { f -> "-log ${f}" }.join(' ')
    """
    logcombiner -burnin ${params.beast_burnin} ${log_args} -o combined.log
    logcombiner -trees -burnin ${params.beast_burnin} ${trees_args} -o combined.trees
    """
}
