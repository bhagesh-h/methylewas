# Data for the validation runs

Public data of [Uddin 2022](https://doi.org/10.1038/s41467-022-33093-3) and [Kirmani 2025](https://doi.org/10.1038/s41467-025-59333-w), and the databases for the follow-up steps.

```bash
docker build -t methylewas-fetch:1.0 docker/fetch
docker run --rm -u $(id -u):$(id -g) -v $PWD/data_acquisition:/code:ro -v <DATA_ROOT>:/data \
    methylewas-fetch:1.0 python3 /code/download.py /code/downloads.tsv /data
```

This needs about 20 GB. Files go to `CHIP`, `databases` and `references` below `<DATA_ROOT>`, each with a `MANIFEST.tsv`. To load only a part, add path prefixes, for example `CHIP/TCGA-LAML`.

| Folder in `CHIP` | Content |
| --- | --- |
| `TCGA-LAML/idat` | 450K raw arrays of 194 leukaemia patients. The SNP probes are masked by the GDC |
| `TCGA-LAML/beta_gdc` | Beta values of the same arrays, processed by the GDC with SeSAMe |
| `TCGA-LAML/clinical` | Supplemental Table 1 of [Ley 2013](https://doi.org/10.1056/NEJMoa1301689). `laml_2012_mutations.maf.txt` is a list of sample barcodes, despite its name |
| `GSE87196` | Whole-genome bisulfite sequencing of sorted blood cells. Not used yet |
| `Uddin2022` | Supplements and full CHS EWAS statistics |
| `Kirmani2025` | Supplements and full meta-analysis. Three columns are mislabelled, see [validation](../docs/validation.md) |

`prepare_laml.R`, `prepare_chs.R`, `prepare_kirmani.R` and `prepare_mr.sh` write the input tables of the pipeline.

Raw arrays and CHIP calls of FHS (phs000007), JHS (phs000964), CHS (phs001368) and ARIC (phs000668) are not public. They need an approved request in dbGaP.
