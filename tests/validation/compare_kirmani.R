#!/usr/bin/env Rscript
# Compares the meta-analysis of the pipeline with the published one (Kirmani 2025, 10.5281/zenodo.14712757).
#   Rscript compare_kirmani.R <zenodo_14712757 folder> <pipeline output folder>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
n <- c(Any = "meta_anyCHIP_all", DNMT3A = "meta_dnmt3a_all", TET2 = "meta_tet2_all")
print(rbindlist(lapply(names(n), function(m) {
    e <- new.env(); load(file.path(a[1], paste0(n[[m]], "_adjLam_annot.Rdata")), e)
    pub <- as.data.table(e$file_all_annot)
    dup <- duplicated(pub$CpG)
    x <- merge(pub[!dup], fread(file.path(a[2], "meta", paste0(m, ".meta.tsv.gz"))), by.x = "CpG", by.y = "cpg")
    data.table(model = m, published_rows = nrow(pub), repeated_rows = sum(dup), compared_cpgs = nrow(x),
               max_diff_effect = x[, max(abs(beta - all.TE.fixed))], max_rel_diff_se = x[, max(abs(se / all.seTE.fixed - 1))],
               # In the published tables all.I2 holds the P value of Q with 2 degrees of freedom, all.Q the effect
               # and all.heterogeneity.p the standard error
               max_diff_published_i2_vs_q_p_df2 = x[, max(abs(all.I2 - pchisq(q, 2, lower.tail = FALSE)))],
               published_rows_1e7 = pub[, sum(all.pval.fixed < 1e-7)], published_cpgs_1e7 = pub[!dup, sum(all.pval.fixed < 1e-7)],
               pipeline_cpgs_1e7 = x[, sum(p < 1e-7)], lambda = x[, median((beta / se)^2) / qchisq(0.5, 1)],
               heterogeneous_1e7 = x[p < 1e-7, sum(het_p < 0.05)])
})), row.names = FALSE)
