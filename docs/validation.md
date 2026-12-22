# Validation

Each check has a script in `tests/validation`. The published files are not part of this repository; `data_acquisition/downloads.tsv` lists where they come from.

## 1. Statistics against reference packages

`compare_engines.R` runs the scripts of the pipeline and the reference packages on the same synthetic data (300 CpGs, 120 samples).

| Pipeline | Reference | Largest relative difference |
| --- | --- | --- |
| `ols`, effect and standard error | `lm()` | 5e-15 |
| `ols`, P value | CpGassoc 2.70 | 4e-12 |
| `mixed`, effect, standard error and P value | `nlme::lme`, 50 CpGs | 3e-15 |
| META, fixed and random effect, heterogeneity | `meta::metagen` 9.0.0 | 5e-15 |

## 2. Meta-analysis of Kirmani 2025

Input: the published statistics of the White and Black strata ([10.5281/zenodo.14712757](https://doi.org/10.5281/zenodo.14712757)), about 445,000 CpGs per model. Run with `--correction none --hit_threshold 1e-7`, then `compare_kirmani.R`.

| Model | Lambda, paper | Lambda, pipeline | CpGs with P < 1e-7, paper | Pipeline |
| --- | --- | --- | --- | --- |
| Any CHIP | 1.46 | 1.46 | 9,615 | 9,615 |
| DNMT3A | 1.33 | 1.33 | 5,990 | 5,989 |
| TET2 | 1.10 | 1.10 | 5,633 | 5,633 |

Effects agree to 1e-16 and standard errors to 1e-14 (relative). The DNMT3A counts differ because the published table lists one CpG, ch.7.102590751F, twice.

Three points matter to anyone who uses the published files:

- 668 to 753 CpGs per model are listed twice in the full files.
- Three columns do not hold what their names say, in the full files and in Supplementary Data 7 to 9. `all.Q` repeats the effect and `all.heterogeneity.p` repeats the standard error. `all.I2` holds the P value of the Q test with 2 degrees of freedom. A Q test of two strata has 1 degree of freedom.
- With the correct Q test, the effect differs between the strata (P < 0.05) for 2,656 of 9,615, 2,628 of 5,989 and 1,346 of 5,633 CpGs.

`check_kirmani_correction.R` recovers the inflation correction from Supplementary Data 1 to 6. The adjusted standard error is the standard error times the square root of lambda. The paper states that this was done for lambda above 1.5. The tables also show it for lambda 1.34 (JHS, any CHIP; ARIC White, any CHIP), 1.42 (FHS, DNMT3A) and 1.43 (ARIC Black, TET2).

## 3. Raw arrays to EWAS: acute myeloid leukaemia

Uddin 2022 tested DNMT3A and TET2 mutations in the TCGA leukaemia cohort (LAML). The raw arrays are public. The pipeline ran from the 194 IDAT pairs with `--norm noob --max_sample_fail 0.05 --correction none`, a probe mask, and age and sex as covariates. The published CHS statistics were the discovery set and LAML the replication set.

| | Uddin 2022 | Pipeline |
| --- | --- | --- |
| DNMT3A carriers / TET2 carriers / neither | 28 / 9 / 99 | 42 / 10 / 135 |
| CpGs tested in LAML | 396,065 | 411,725 |
| LAML, DNMT3A, FDR < 0.05 | 13,031 | 39,147 |
| LAML, TET2, FDR < 0.05 | 12 | 13 |
| Correlation of test statistics, LAML and CHIP, DNMT3A | 0.29 | 0.291 |
| Correlation of test statistics, LAML and CHIP, TET2 | 0.33 | 0.327 |
| Odds ratio: replicated DNMT3A CHIP CpGs among LAML DNMT3A hits | 19.6 | 13.7 |
| CHS, DNMT3A, FDR < 0.05 | 4,528 | 4,528 |
| CHS, TET2, FDR < 0.05 | 11,801 | 11,805 |

The correlations agree. The number of DNMT3A CpGs is three times higher here, because this run has more patients. `laml_sample_size.R` repeats the test 20 times with 28 random carriers and 99 random others, as many as in the paper:

| Beta values | All patients | 28 and 99 patients, median (range) |
| --- | --- | --- |
| This pipeline | 39,147 | 16,638 (6,978 to 33,531) |
| GDC, processed with SeSAMe | 39,851 | 18,855 (2,691 to 45,984) |

The 13,031 CpGs of the paper lie inside both ranges. The number of CpGs also depends strongly on which patients are drawn, so it is a poor measure of agreement at this sample size. The paper does not list its patients. The CHS P values are published with rounding, which can explain the difference of four TET2 CpGs.

One array failed the intensity limit. Six arrays have a predicted sex that differs from the clinical table, three in each direction. They were kept.

This check does not cover blood cell adjustment, because the blood reference does not fit leukaemia cells.

## 4. Mendelian randomization of Uddin 2022

`bin/mr.R` ran on the 2,579 CpGs of Supplementary Data 7, with GoDMC cis-mQTLs, the CAD GWAS of van der Harst 2017, r² < 0.05, and 503 European samples of the 1000 Genomes Project as reference panel. The paper used GSMR, which removes outlier SNPs and accounts for remaining correlation, with 20,000 UK Biobank participants. `compare_mr.R` gives:

| | |
| --- | --- |
| Correlation of log odds ratios | 0.91 |
| Correlation of z values | 0.91 |
| Published FDR < 0.05 | 104 CpGs |
| of these, same direction | 104 |
| of these, P < 0.05 in the pipeline | 90 |
| of these, FDR < 0.05 in the pipeline | 58 |
| FDR < 0.05 in the pipeline | 100 CpGs |
| Median number of SNPs per CpG | 8 in both |

Effects agree well. The lists of significant CpGs agree only in part, as expected from a different estimator and panel.

## 5. Normalisation

All five methods ran on eight LAML arrays. After `noob`, the upper peak of the beta values was at 0.98 for type I and 0.94 for type II probes. After `noob_bmiq` both were at 0.98, which is what BMIQ is meant to do ([Teschendorff 2013](https://doi.org/10.1093/bioinformatics/bts680)).

## Not validated

- EWAS from raw arrays in blood of the study cohorts. The arrays of FHS, JHS, CHS and ARIC are under controlled access in dbGaP.
- Blood cell fractions against measured cell counts.
- Gene ontology and EWAS Catalog results against the published tables.
