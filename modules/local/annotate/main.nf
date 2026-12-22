process ANNOTATE {
    tag "${model}"
    label 'process_low'

    input:
    tuple val(model), path(meta)
    path catalog
    path catalog_studies

    output:
    tuple val(model), path("*.hits.tsv.gz"), emit: hits
    path "*.context.tsv"          , emit: context
    path "*.go.tsv.gz"            , emit: go
    path "*.ewas_catalog.tsv.gz"  , emit: catalog
    path "versions.yml"           , emit: versions

    script:
    def cat_arg = catalog ? "--catalog ${catalog} --catalog_studies ${catalog_studies}" : ''
    def args = task.ext.args ?: ''
    """
    annotate.R --meta ${meta} --model ${model} ${cat_arg} --process ${task.process} ${args}
    """
}
