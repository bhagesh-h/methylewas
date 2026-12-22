process PREPROCESS {
    tag "${cohort}"
    label 'process_high'

    input:
    tuple val(cohort), path(sheet), path(idats, stageAs: 'idat/*')
    path probe_mask

    output:
    tuple val(cohort), path("*_beta.rds"), path("*_cells.tsv"), emit: betas
    path "*_sample_qc.tsv"    , emit: sample_qc
    path "*_probe_filter.tsv" , emit: probe_filter
    path "*_cpgs.tsv.gz"      , emit: cpgs
    path "*_density.tsv.gz"   , emit: density
    path "versions.yml"       , emit: versions

    script:
    def mask = probe_mask ? "--probe_mask ${probe_mask}" : ''
    def args = task.ext.args ?: ''
    """
    preprocess.R --samples ${sheet} --cohort ${cohort} ${mask} --cpus ${task.cpus} --process ${task.process} ${args}
    """
}
