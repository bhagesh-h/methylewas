#!/usr/bin/env Rscript
# bin/mr.R against the published Mendelian randomization on coronary artery disease (Uddin 2022, Supplementary Data 7).
# The paper used GSMR with 20,000 UK Biobank participants as reference panel; here IVW with 503 European 1000 Genomes samples.
#   Rscript compare_mr.R <published table: cpg, nsnp, or, p, fdr> <mr.R output>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE)
u <- fread(a[1]); m <- fread(a[2])
u[, b := log(as.numeric(or))]
x <- merge(u[, .(cpg, b, nsnp = as.integer(nsnp), p_pub = as.numeric(p), fdr_pub = as.numeric(fdr))], m, by = "cpg")
cat("published CpGs", nrow(u), ", with a result here", nrow(x), "\n")
cat("correlation of log OR", round(cor(x$b, x$beta), 3), ", of z", round(x[, cor(sign(b) * qnorm(p_pub / 2, lower.tail = FALSE), beta / se)], 3), "\n")
s <- x[fdr_pub < 0.05]
cat("published FDR < 0.05:", nrow(s), "; same direction", s[, sum(sign(b) == sign(beta))], "; P < 0.05 here", s[, sum(p < 0.05 & sign(b) == sign(beta))], "; FDR < 0.05 here", s[, sum(fdr < 0.05)], "\n")
cat("FDR < 0.05 here:", x[, sum(fdr < 0.05)], "; of these published", x[fdr < 0.05, sum(fdr_pub < 0.05)], "\n")
cat("median number of SNPs: published", median(x$nsnp), ", here", median(x$snps), "\n")
