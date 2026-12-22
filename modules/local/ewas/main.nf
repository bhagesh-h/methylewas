process EWAS {
    tag "${cohort} ${stratum} ${model.model}"
    label 'process_low'

    input:
    tuple val(cohort), path(beta), path(cells), val(model), val(stratum)
    path phenotypes

    output:
    tuple val(cohort), val(stratum), val(model.model), path("*.stats.tsv.gz"), emit: stats, optional: true
    path "*.info.tsv"   , emit: info
    path "versions.yml" , emit: versions

    script:
    def cell_arg = cells ? "--cells ${cells}" : ''
    def optional = [
        covariates: model.covariates, engine: model.engine, scale: model.scale,
        block: model.block, stratum_column: model.stratum_column
    ].findResults { key, value -> value ? "--${key} '${value}'" : null }.join(' ')
    def args = task.ext.args ?: ''
    """
    ewas.R --beta ${beta} --phenotypes ${phenotypes} ${cell_arg} --cohort ${cohort} --stratum '${stratum}' \\
        --model ${model.model} --trait ${model.trait} ${optional} --process ${task.process} ${args}
    """
}
