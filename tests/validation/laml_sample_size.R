#!/usr/bin/env Rscript
# Number of DNMT3A CpGs (FDR < 0.05) in TCGA-LAML for the sample size of Uddin 2022: 20 random draws of 28 carriers and 99 others.
#   Rscript laml_sample_size.R <pipeline output folder> <TCGA-LAML/beta_gdc folder> <tcga_laml_file_index.tsv>
suppressPackageStartupMessages({ library(data.table); library(limma) })
a <- commandArgs(TRUE)
ph <- fread(file.path(a[1], "inputs", "phenotypes.tsv"), na.strings = "NA")[!is.na(dnmt3a_only)]
hits <- function(y, s) {
    d <- model.matrix(~ dnmt3a_only + age + sex, ph[match(s, sample)])
    f <- suppressWarnings(lmFit(y[, s], d))
    p <- 2 * pt(-abs(f$coefficients[, 2] / (f$stdev.unscaled[, 2] * f$sigma)), f$df.residual)
    c(tested = sum(is.finite(p)), hits = sum(p.adjust(p, "BH") < 0.05, na.rm = TRUE))
}
set.seed(1)
run <- function(name, y) {
    s <- intersect(ph$sample, colnames(y)); ca <- s[ph[match(s, sample), dnmt3a_only] == 1]; co <- setdiff(s, ca)
    all <- hits(y, s)
    n <- replicate(20, hits(y, c(sample(ca, 28), sample(co, 99)))[["hits"]])
    data.table(values = name, carriers = length(ca), others = length(co), cpgs = all[["tested"]], hits_all = all[["hits"]], draws_median = median(n), draws_min = min(n), draws_max = max(n))
}
own <- readRDS(file.path(a[1], "preprocess", "LAML_beta.rds"))
res <- run("this pipeline (noob, probe mask)", own)
i <- fread(a[3])[grepl("level3betas", file_name) & patient %in% ph$sample][!duplicated(patient)]
first <- fread(file.path(a[2], i$file_name[1]), header = FALSE)$V1
g <- vapply(i$file_name, function(f) { d <- fread(file.path(a[2], f), header = FALSE); as.numeric(d$V2[match(first, d$V1)]) }, numeric(length(first)))
dimnames(g) <- list(first, i$patient)
g <- g[grepl("^cg", first) & rowMeans(is.na(g)) < 0.05, ]
print(rbind(res, run("GDC (SeSAMe)", g), run("GDC, same CpGs as this pipeline", g[intersect(rownames(g), rownames(own)), ])), row.names = FALSE)
