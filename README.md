# methylewas

A Nextflow pipeline for epigenome-wide association studies (EWAS). An EWAS tests, one CpG site at a time, whether DNA methylation differs with a trait. The pipeline starts from raw Illumina 450K arrays, from normalised methylation values, or from finished statistics of several cohorts. It ends with a meta-analysis, replication, annotation and Mendelian randomization.

The methods follow two studies of clonal haematopoiesis (CHIP): [Uddin et al. 2022](https://doi.org/10.1038/s41467-022-33093-3) and [Kirmani et al. 2025](https://doi.org/10.1038/s41467-025-59333-w). Their published results are used to check the pipeline: see [docs/validation.md](docs/validation.md).

> Status: version 0.1.0dev. Only the 450K array is supported for raw data. EPIC arrays are not tested and are refused.

```mermaid
flowchart TD
    idat["Raw arrays (IDAT)"] --> pre["PREPROCESS<br/>sample and probe QC, normalisation, blood cell fractions<br/>minfi, wateRmelon"]
    pre --> ewas["EWAS<br/>one model per CpG<br/>limma, CpGassoc"]
    beta["Normalised beta values"] --> ewas
    ewas --> infl["INFLATION<br/>lambda, bacon"]
    stats["Cohort statistics"] --> infl
    infl --> meta["META<br/>inverse-variance weighted, heterogeneity"]
    infl --> repl["META_REPLICATION<br/>replication cohorts"]
    meta --> rep["REPLICATE"]
    repl --> rep
    meta --> anno["ANNOTATE<br/>CpG islands, gene ontology, EWAS Catalog<br/>missMethyl"]
    anno --> mr["MR<br/>cis-mQTL, Wald ratio and IVW"]
    rep --> report["REPORT"]
    anno --> report
    mr --> report
```

## Steps

| Step | What it does | Choices |
| --- | --- | --- |
| PREPROCESS | Removes failed arrays and probes, normalises, estimates blood cell fractions ([Houseman 2012](https://doi.org/10.1186/1471-2105-13-86)) with [minfi](https://doi.org/10.1093/bioinformatics/btu049) | `raw`, `noob`, `swan`, `noob_bmiq`, `dasen` |
| EWAS | Tests `methylation ~ trait + covariates` for each CpG, in each cohort and stratum | `ols`, [`limma`](https://doi.org/10.1093/nar/gkv007), `mixed` ([CpGassoc](https://doi.org/10.1093/bioinformatics/bts124)) |
| INFLATION | Reports lambda and the [bacon](https://doi.org/10.1186/s13059-016-1131-9) estimates, and corrects the statistics | `bacon`, `lambda`, `none` |
| META | Inverse-variance weighted fixed effect, as in [METAL](https://doi.org/10.1093/bioinformatics/btq340), with heterogeneity tests and random effects next to it | |
| REPLICATE | FDR < 0.05 among the followed-up CpGs and the same direction (Uddin 2022) | |
| ANNOTATE | Island context, gene ontology corrected for probe number ([missMethyl](https://doi.org/10.1186/s13059-021-02388-x)), overlap with the [EWAS Catalog](https://doi.org/10.12688/wellcomeopenres.17598.2) | |
| MR | Two-sample Mendelian randomization with cis-mQTLs (genetic variants that affect a nearby CpG) | |

## Quick start

You need Docker. The image is not on a registry yet, so build it once:

```bash
git clone https://github.com/bhagesh-h/methylewas && cd methylewas
docker build -t methylewas-r:0.1.0 docker/r
```

Run the test with small synthetic data:

```bash
nextflow run . -profile test,docker --outdir results
```

Run your own data:

```bash
nextflow run . -profile docker \
    --input samplesheet.csv --phenotypes phenotypes.tsv --models models.csv \
    --outdir results
```

Without Nextflow on the machine, `dev/nf` runs it in a container; the settings are explained at the top of that file. The input files are described in [docs/usage.md](docs/usage.md), the results in [docs/output.md](docs/output.md).

## Licence and credits

MIT licence. The pipeline is written by [bhagesh-h](https://github.com/bhagesh-h). Its skeleton comes from the [nf-core](https://doi.org/10.1038/s41587-020-0439-x) template (MIT). It is not an nf-core pipeline. All tools and papers are listed in [CITATIONS.md](CITATIONS.md).
