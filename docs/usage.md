# Usage

Give at least one of `--input`, `--betas` and `--sumstats`. They can be combined, for example raw arrays of one cohort with published statistics of another. A relative path in any of the sheets is relative to the folder of that sheet.

## Raw arrays: `--input`

```csv
sample,cohort,idat_red,idat_grn,reported_sex
S1,COHORT1,idat/200001_R01C01_Red.idat,idat/200001_R01C01_Grn.idat,F
S2,COHORT1,idat/200001_R02C01_Red.idat,idat/200001_R02C01_Grn.idat,M
```

`reported_sex` is optional. If it differs from the sex predicted from the array, the sample is flagged in the report. It is not removed. The prediction needs at least three arrays.

All arrays of a cohort are read together. 194 arrays needed 23 GB of memory and 7 minutes.

## Normalised values: `--betas`

```csv
cohort,beta,cells
COHORT2,cohort2_beta.rds,cohort2_cells.tsv
```

`beta` is an R matrix saved with `saveRDS()`: CpGs in rows, samples in columns, values from 0 to 1. `cells` is optional: a table with `sample`, `CD8T`, `CD4T`, `NK`, `Bcell`, `Mono` and `Gran`.

## Finished statistics: `--sumstats`

```csv
cohort,stratum,model,stats
COHORT3,all,DNMT3A,cohort3_dnmt3a.tsv.gz
```

Each file is tab-separated with the columns `cpg`, `beta` and `se`. `p`, `n` and `n_cases` are optional. Rows without a usable standard error and repeated CpGs are left out, and their number is reported. Give effects on the same scale in all cohorts: do not mix beta values and M-values.

## Phenotypes: `--phenotypes`

Tab-separated, one row per sample. The column `sample` is required; the others are yours. Code a yes/no trait as 1 and 0. Leave a value empty, or write `NA`, to keep a sample out of one model.

This matters for gene-specific CHIP models. In the code of Uddin 2022, a carrier of another CHIP gene is neither a case nor a control. Give such a sample `NA`, not 0.

## Models: `--models`

```csv
model,trait,covariates,engine,scale,block,stratum_column,strata,cohorts
DNMT3A,dnmt3a,age;age^2;sex;batch;@cells,ols,beta,,ancestry,AA;EA,COHORT1
```

| Column | Meaning |
| --- | --- |
| `model` | Name used in all results. Cohorts with the same model name are combined in the meta-analysis |
| `trait` | Column of the phenotype table |
| `covariates` | Separated by `;`. `age^2` adds the squared, centred value. `@cells` adds the fractions of CD8T, CD4T, NK, Bcell and Mono; granulocytes are left out because the fractions add up to about 1 |
| `engine` | `ols` (default), `limma` (moderated variance) or `mixed` (random intercept for repeated arrays of a person) |
| `scale` | `beta` (default) or `M`. Both CHIP studies used beta values. M-values have a more even variance, beta values are easier to read ([Du 2010](https://doi.org/10.1186/1471-2105-11-587)) |
| `block` | Person identifier, for `mixed` |
| `stratum_column`, `strata` | Run the model separately in these groups, for example by ancestry |
| `cohorts` | Limit the model to these cohorts |

A stratum with fewer than `--min_cases` cases or controls is skipped, and the report says so.

## Discovery and replication

By default all cohorts are combined. With `--replication_cohorts ARIC`, the named cohorts are kept out of the discovery meta-analysis and used to test its hits.

## Settings used by the two studies

| | CHS (Uddin 2022) | ARIC (Uddin 2022) | FHS (Kirmani 2025) | Default here |
| --- | --- | --- | --- | --- |
| Normalisation | SWAN | Noob and BMIQ | dasen | `--norm noob` |
| Failed probes allowed per sample | 0.5% | 5% | 1% | `--max_sample_fail 0.01` |
| Failed samples allowed per probe | | 5% | 20% | `--max_probe_fail 0.05` |
| Smallest median intensity (log2) | 10.5 | | | `--min_intensity 10.5` |

The default `noob` works on each array alone. Benchmarks of normalisation do not agree on the best method. [Welsh 2023](https://doi.org/10.1186/s13148-023-01459-z) found that BMIQ and SWAN did poorly in replicated EPIC samples; use `noob_bmiq` and `swan` to repeat the two studies.

Uddin 2022 did not correct for inflation. Kirmani 2025 multiplied standard errors by the square root of lambda in some cohorts; `--correction lambda --lambda_threshold 1.5` applies the rule written in that paper. The default is `bacon`, because lambda also rises when many CpGs are truly associated ([van Iterson 2017](https://doi.org/10.1186/s13059-016-1131-9)).

`--hit_threshold` sets the significance rule: `fdr` (Uddin 2022), `1e-7` (Kirmani 2025) or `bonferroni`.

`--probe_mask` takes a probe manifest with the columns `probeID` and `MASK_general`, for example [HM450.hg19.manifest](https://zwdzwd.github.io/InfiniumAnnotation) of [Zhou 2017](https://doi.org/10.1093/nar/gkw967). It removes probes with mapping problems, cross-hybridisation and common SNPs. Without it, these probes stay in.

## Mendelian randomization

Runs when all three are given, on the same genome build:

- `--mqtl`: tab-separated, `cpg chr pos ea oa eaf beta se p` (`ea` is the effect allele, `oa` the other allele, `eaf` the frequency of `ea`)
- `--mr_outcomes`: CSV with `name,gwas`; each GWAS file is tab-separated, `chr pos ea oa eaf beta se p`
- `--ld_panel`: prefix of PLINK bed, bim and fam files

`data_acquisition/prepare_mr.sh` converts GoDMC mQTLs and a GWAS of coronary artery disease. `--mr_r2` is 0.01 as in Kirmani 2025; Uddin 2022 used 0.05.

Use a reference panel of the same ancestry as the mQTL and GWAS studies.

## Limits

- 450K arrays only for raw data.
- The blood reference for cell fractions is for adult blood. Do not use the fractions for other tissues or for leukaemia samples.
- No surrogate variables or ComBat. Give batch as a covariate. Removing batch first and testing later can create false results when groups are unbalanced across batches ([Nygaard 2016](https://doi.org/10.1093/biostatistics/kxv027)).
- No model for relatedness between family members (FHS needed one).
- MR has no colocalization or HEIDI test. See [output.md](output.md#mr).
