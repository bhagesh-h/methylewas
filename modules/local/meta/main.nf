process META {
    tag "${model}"
    label 'process_low'

    input:
    tuple val(model), path(stats)

    output:
    tuple val(model), path("*.meta.tsv.gz"), emit: stats
    path "*.meta_summary.tsv", emit: summary
    path "versions.yml"      , emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    meta.R --files ${stats.join(',')} --model ${model} --process ${task.process} ${args}
    """
}
