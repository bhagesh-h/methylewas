process REPLICATE {
    tag "${model}"
    label 'process_low'

    input:
    tuple val(model), path(discovery, stageAs: 'discovery/*'), path(replication, stageAs: 'replication/*')

    output:
    tuple val(model), path("*.replication.tsv.gz"), emit: table
    path "*.replication_summary.tsv", emit: summary
    path "versions.yml"             , emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    replicate.R --discovery ${discovery} --replication ${replication} --model ${model} --process ${task.process} ${args}
    """
}
