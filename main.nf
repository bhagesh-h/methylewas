#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    bhagesh-h/methylewas
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/bhagesh-h/methylewas
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { METHYLEWAS  } from './workflows/methylewas'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_methylewas_pipeline'
include { replicationCohorts      } from './subworkflows/local/utils_nfcore_methylewas_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_methylewas_pipeline'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// A path for a process input that may be empty
def optionalFile(path) {
    return path ? file(path, checkIfExists: true) : []
}

// Name and files of the reference panel
def ldPanel(prefix) {
    return prefix ? [ file("${prefix}.bed").baseName, [ 'bed', 'bim', 'fam' ].collect { ext -> file("${prefix}.${ext}", checkIfExists: true) } ] : [ '', [] ]
}

//
// WORKFLOW: Run main analysis pipeline
//
workflow BHAGESHH_METHYLEWAS {

    take:
    idats
    betas
    sumstats
    models
    outcomes

    main:
    METHYLEWAS (
        idats,
        betas,
        sumstats,
        models,
        outcomes,
        optionalFile(params.phenotypes),
        optionalFile(params.probe_mask),
        optionalFile(params.ewas_catalog),
        optionalFile(params.ewas_catalog_studies),
        optionalFile(params.mqtl),
        ldPanel(params.ld_panel),
        replicationCohorts(),
        params.outdir
    )
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    BHAGESHH_METHYLEWAS (
        PIPELINE_INITIALISATION.out.idats,
        PIPELINE_INITIALISATION.out.betas,
        PIPELINE_INITIALISATION.out.sumstats,
        PIPELINE_INITIALISATION.out.models,
        PIPELINE_INITIALISATION.out.outcomes
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.monochrome_logs,
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
