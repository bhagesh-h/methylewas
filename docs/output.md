# Output

Start with `report/methylewas_report.html`. It holds the main tables and plots of the run.

| Folder | Files | Content |
| --- | --- | --- |
| `preprocess` | `<cohort>_sample_qc.tsv` | Intensity, failed probes, predicted sex and status of each array. `FAIL` was removed, `FLAG` has a sex mismatch and was kept |
| | `<cohort>_probe_filter.tsv` | Number of probes removed by each rule |
| | `<cohort>_beta.rds`, `<cohort>_cells.tsv` | Normalised values and blood cell fractions. Both can be used again with `--betas` |
| `ewas` | `<cohort>__<stratum>__<model>.stats.tsv.gz` | Effect, standard error, t, P and sample size per CpG |
| | `*.info.tsv` | Formula, sample numbers, and models that were skipped |
| `inflation` | `*.corrected.tsv.gz` | Statistics after correction; `beta_raw` and `se_raw` hold the values before it |
| | `*.inflation.tsv` | Lambda, bacon inflation and bias |
| `meta`, `meta_replication` | `<model>.meta.tsv.gz` | Combined effect and tests, see below |
| `replicate` | `<model>.replication.tsv.gz` | Discovery hits with their result in the replication cohorts |
| `annotate` | `<model>.hits.tsv.gz` | Associated CpGs with position and genes |
| | `context`, `go`, `ewas_catalog` | Enrichment tables |
| `mr` | `<model>__<outcome>.mr.tsv` | Mendelian randomization |
| `pipeline_info` | | Software versions, parameters, run time and memory |

## Meta-analysis columns

- `beta`, `se`, `p`, `fdr`: fixed effect. A CpG from one cohort keeps the P value of that cohort.
- `k`: number of cohort strata. `direction`: sign in each of them, `?` when missing.
- `q`, `het_p`, `i2`: Cochran's Q test and I² over all cohort strata. A small `het_p` means that the effect differs between them.
- `het_p_strata`, `i2_strata`: the same, but between the strata after combining the cohorts in each.
- `beta_random`, `p_random`: DerSimonian-Laird random effects.

## MR

`method` is `Wald ratio` for one SNP and `IVW` for more. Before you trust a result, check:

- `snps`: one SNP cannot show whether it acts through the CpG. Such a result can come from a GWAS signal close to the CpG.
- `q_p` and `egger_intercept_p`: small values suggest that SNPs act on the outcome in other ways too. Kirmani 2025 excluded results with P < 0.05 in these tests.
- `min_f`: strength of the weakest SNP.

CpGs and traits often share genetic variants, but only a minority of these cases reflect a causal effect ([Min 2021](https://doi.org/10.1038/s41588-021-00923-x)). Test colocalization before you draw a conclusion.
