//
// Reads and checks the inputs of the pipeline, and reports its completion
//

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { samplesheetToList         } from 'plugin/nf-schema'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

// The names in --replication_cohorts as a list
def replicationCohorts() {
    return params.replication_cohorts ? params.replication_cohorts.tokenize(',')*.trim() : []
}

// A file named in a sheet. A relative path is relative to the folder of the sheet.
def sheetFile(sheet, path) {
    def absolute = path.startsWith('/') || path.contains('://')
    return file(absolute ? path : "${file(sheet).parent.toUriString()}/${path}", checkIfExists: true)
}

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Validate parameters against the schema at runtime
    _monochrome_logs  // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    UTILS_NEXTFLOW_PIPELINE ( version, true, outdir, workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1 )

    def command = "nextflow run ${workflow.manifest.name} -profile docker --input samplesheet.csv --phenotypes phenotypes.tsv --models models.csv --outdir <OUTDIR>"
    UTILS_NFSCHEMA_PLUGIN ( workflow, validate_params, null, help, help_full, show_hidden, '', '', command, null )
    UTILS_NFCORE_PIPELINE ( nextflow_cli_args )

    //
    // Checks that span several parameters
    //
    if (!params.input && !params.betas && !params.sumstats) {
        error("No data given. Use --input (IDAT files), --betas (normalised beta values) or --sumstats (EWAS statistics).")
    }
    if ((params.input || params.betas) && (!params.phenotypes || !params.models)) {
        error("--input and --betas need --phenotypes and --models.")
    }
    if ((params.ewas_catalog as boolean) != (params.ewas_catalog_studies as boolean)) {
        error("--ewas_catalog and --ewas_catalog_studies must be given together.")
    }

    def mr_inputs = [ params.mqtl, params.mr_outcomes, params.ld_panel ].findAll()
    if (mr_inputs && mr_inputs.size() < 3) {
        error("--mqtl, --mr_outcomes and --ld_panel must be given together.")
    }

    def idat_rows = params.input ? samplesheetToList(params.input, "${projectDir}/assets/schema_input.json") : []
    def beta_rows = params.betas ? samplesheetToList(params.betas, "${projectDir}/assets/schema_betas.json") : []
    def sumstat_rows = params.sumstats ? samplesheetToList(params.sumstats, "${projectDir}/assets/schema_sumstats.json") : []
    def model_rows = params.models ? samplesheetToList(params.models, "${projectDir}/assets/schema_models.json") : []

    def outcome_rows = params.mr_outcomes ? samplesheetToList(params.mr_outcomes, "${projectDir}/assets/schema_outcomes.json") : []

    def both = idat_rows.collect { row -> row[0].cohort }.unique().intersect(beta_rows.collect { row -> row[0].cohort })
    if (both) {
        error("Cohort given in both --input and --betas: ${both.join(', ')}")
    }
    def known = (idat_rows.collect { row -> row[0].cohort } + beta_rows.collect { row -> row[0].cohort } + sumstat_rows.collect { row -> row[0].cohort }).unique()
    def replication = replicationCohorts()
    def unknown = replication - known
    if (unknown) {
        error("--replication_cohorts names a cohort without data: ${unknown.join(', ')}")
    }
    if (replication && !(known - replication)) {
        error("--replication_cohorts leaves no discovery cohort.")
    }

    emit:
    idats               = channel.fromList(idat_rows.collect { meta, red, grn -> [ meta, sheetFile(params.input, red), sheetFile(params.input, grn) ] })
    betas               = channel.fromList(beta_rows.collect { meta, beta, cells -> [ meta.cohort, sheetFile(params.betas, beta), cells ? sheetFile(params.betas, cells) : [] ] })
    sumstats            = channel.fromList(sumstat_rows.collect { meta, stats -> [ meta.cohort, meta.stratum, meta.model, sheetFile(params.sumstats, stats) ] })
    models              = channel.fromList(model_rows.collect { row -> row[0] })
    outcomes            = channel.fromList(outcome_rows.collect { meta, gwas -> [ meta.name, sheetFile(params.mr_outcomes, gwas) ] })
}

workflow PIPELINE_COMPLETION {

    take:
    monochrome_logs // boolean: Disable ANSI colour codes in log output

    main:

    workflow.onComplete {
        completionSummary(monochrome_logs)
    }

    workflow.onError {
        log.error "Pipeline failed. See docs/usage.md and the .command.log of the failed task."
    }
}
