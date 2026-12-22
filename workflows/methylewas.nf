include { PREPROCESS                 } from '../modules/local/preprocess'
include { EWAS                       } from '../modules/local/ewas'
include { INFLATION                  } from '../modules/local/inflation'
include { META                       } from '../modules/local/meta'
include { META as META_REPLICATION   } from '../modules/local/meta'
include { REPLICATE                  } from '../modules/local/replicate'
include { ANNOTATE                   } from '../modules/local/annotate'
include { MR                         } from '../modules/local/mr'
include { REPORT                     } from '../modules/local/report'
include { softwareVersionsToYAML     } from '../subworkflows/nf-core/utils_nfcore_pipeline'

workflow METHYLEWAS {

    take:
    ch_idats       // [ meta(sample, cohort, reported_sex), red, grn ]
    ch_betas       // [ cohort, beta.rds, cells.tsv or [] ]
    ch_sumstats    // [ cohort, stratum, model, stats ]
    ch_models      // map with one row of the model table
    ch_outcomes    // [ name, gwas ]
    phenotypes     // path or []
    probe_mask     // path or []
    catalog        // path or []
    catalog_studies // path or []
    mqtl           // path or []
    ld_panel       // [ prefix, [ bed, bim, fam ] ]
    replication_cohorts // list of cohort names
    outdir

    main:

    //
    // Raw arrays to beta values, one task per cohort. The sheet lists the arrays in the order of their names.
    //
    def ch_cohorts = ch_idats
        .map { meta, red, grn -> [ meta.cohort, [ meta, red, grn ] ] }
        .groupTuple()
        .map { cohort, rows ->
            def sorted = rows.sort { row -> row[0].sample }
            def lines = sorted.collect { meta, red, _grn ->
                [ meta.sample, "idat/${red.name.replaceFirst(/_Red\.idat(\.gz)?$/, '')}", meta.reported_sex ?: '' ].join('\t')
            }
            [ cohort, (['sample\tprefix\treported_sex'] + lines).join('\n') + '\n', sorted.collectMany { _meta, red, grn -> [ red, grn ] } ]
        }
    def ch_sheets = ch_cohorts
        .collectFile { cohort, text, _idats -> [ "${cohort}.samples.tsv", text ] }
        .map { sheet -> [ sheet.name - '.samples.tsv', sheet ] }

    PREPROCESS (
        ch_sheets.join(ch_cohorts.map { cohort, _text, idats -> [ cohort, idats ] }),
        probe_mask
    )

    //
    // One EWAS per cohort, model and stratum
    //
    def ch_tests = PREPROCESS.out.betas
        .mix(ch_betas)
        .combine(ch_models)
        .filter { cohort, _beta, _cells, model -> !model.cohorts || cohort in model.cohorts.tokenize(';') }
        .flatMap { cohort, beta, cells, model ->
            (model.strata ? model.strata.tokenize(';') : ['all']).collect { stratum -> [ cohort, beta, cells, model, stratum ] }
        }
    EWAS ( ch_tests, phenotypes )

    INFLATION ( EWAS.out.stats.mix(ch_sumstats) )

    //
    // Meta-analysis of the discovery cohorts, and of the replication cohorts on their own
    //
    def ch_role = INFLATION.out.stats
        .branch { cohort, _stratum, _model, _stats ->
            replication: cohort in replication_cohorts
            discovery: true
        }
    META ( ch_role.discovery.map { _cohort, _stratum, model, stats -> [ model, stats ] }.groupTuple(sort: { file -> file.name }) )
    META_REPLICATION ( ch_role.replication.map { _cohort, _stratum, model, stats -> [ model, stats ] }.groupTuple(sort: { file -> file.name }) )
    REPLICATE ( META.out.stats.join(META_REPLICATION.out.stats) )

    ANNOTATE ( META.out.stats, catalog, catalog_studies )

    //
    // Mendelian randomization of the hits, one task per model and outcome
    //
    MR ( ANNOTATE.out.hits.combine(ch_outcomes), mqtl, ld_panel )

    //
    // Report and versions
    //
    def ch_tables = channel.empty()
        .mix(
            PREPROCESS.out.sample_qc, PREPROCESS.out.probe_filter, PREPROCESS.out.density,
            EWAS.out.info, INFLATION.out.table, META.out.summary, REPLICATE.out.summary,
            META.out.stats.map { _model, file -> file },
            REPLICATE.out.table.map { _model, file -> file },
            ANNOTATE.out.hits.map { _model, file -> file },
            MR.out.table.map { _model, file -> file },
            ANNOTATE.out.context, ANNOTATE.out.go, ANNOTATE.out.catalog
        )
    def settings = params.subMap('norm', 'detp', 'max_sample_fail', 'max_probe_fail', 'min_intensity', 'min_cases', 'correction',
        'lambda_threshold', 'hit_threshold', 'meta_probes', 'min_cohorts', 'replication_cohorts', 'mr_p_mqtl', 'mr_r2')
    REPORT (
        file("${projectDir}/assets/report.Rmd", checkIfExists: true),
        ch_tables.collect(sort: { file -> file.name }),
        settings + [ pipeline: workflow.manifest.version, nextflow: workflow.nextflow.version.toString() ]
    )

    def ch_versions = channel.empty()
        .mix(
            PREPROCESS.out.versions.first(), EWAS.out.versions.first(), INFLATION.out.versions.first(), META.out.versions.first(),
            REPLICATE.out.versions.first(), ANNOTATE.out.versions.first(), MR.out.versions.first(), REPORT.out.versions
        )
    softwareVersionsToYAML(ch_versions)
        .collectFile(storeDir: "${outdir}/pipeline_info", name: 'methylewas_software_versions.yml', sort: true, newLine: true)

    emit:
    report   = REPORT.out.html
    versions = ch_versions
}
