process INFLATION {
    tag "${cohort} ${stratum} ${model}"
    label 'process_low'

    input:
    tuple val(cohort), val(stratum), val(model), path(stats)

    output:
    tuple val(cohort), val(stratum), val(model), path("*.corrected.tsv.gz"), emit: stats
    path "*.inflation.tsv", emit: table
    path "versions.yml"   , emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    inflation.R --stats ${stats} --id ${cohort}__${stratum}__${model} --process ${task.process} ${args}
    """
}
