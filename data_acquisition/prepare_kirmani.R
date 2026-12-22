#!/usr/bin/env Rscript
# Full statistics of the White and Black strata of Kirmani 2025 (10.5281/zenodo.14712757) in the format of --sumstats.
#   Rscript prepare_kirmani.R <zenodo_14712757 folder> <output folder>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); out <- a[2]; dir.create(out, FALSE, TRUE)
n <- c(Any = "meta_anyCHIP_all", DNMT3A = "meta_dnmt3a_all", TET2 = "meta_tet2_all")
sheet <- rbindlist(lapply(names(n), function(m) {
    e <- new.env(); load(file.path(a[1], paste0(n[[m]], "_adjLam_annot.Rdata")), e)
    d <- as.data.table(e$file_all_annot)
    rbindlist(lapply(c(White = "EA", Black = "AA"), function(k) {
        g <- c(EA = "White", AA = "Black")[[k]]
        f <- file.path(normalizePath(out), paste0("Kirmani_", g, "_", m, ".tsv.gz"))
        x <- d[, .(cpg = CpG, beta = get(paste0(k, ".TE.fixed")), se = get(paste0(k, ".seTE.fixed")), p = get(paste0(k, ".pval.fixed")))][!is.na(beta) & !is.na(se)]
        fwrite(x, f, sep = "\t")
        data.table(cohort = "Kirmani2025", stratum = g, model = m, stats = f)
    }))
}))
fwrite(sheet, file.path(out, "sumstats.csv"))
