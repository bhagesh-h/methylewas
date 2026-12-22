process MR {
    tag "${model} ${name}"
    label 'process_medium'

    input:
    tuple val(model), path(hits), val(name), path(outcome)
    path mqtl
    tuple val(panel), path(panel_files)

    output:
    tuple val(model), path("*.mr.tsv"), emit: table
    path "*.mr_instruments.tsv.gz", emit: instruments
    path "versions.yml"           , emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    mr.R --hits ${hits} --mqtl ${mqtl} --outcome ${outcome} --panel ${panel} --model ${model} --name ${name} --process ${task.process} ${args}
    """
}
