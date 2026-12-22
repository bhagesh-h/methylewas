#!/usr/bin/env Rscript
# Inflation of one set of EWAS statistics, and the correction chosen with --correction.
#
#   lambda  SE x sqrt(lambda) when lambda is above --threshold. This is the correction of Kirmani 2025: it
#           reproduces the published adjusted standard errors (docs/validation.md).
#   bacon   empirical null from a Bayesian mixture (van Iterson 2017, 10.1186/s13059-016-1131-9). That paper
#           shows that lambda overestimates inflation when many CpGs are truly associated.
#   none    statistics unchanged.
# lambda and the bacon estimates are always reported.
initial <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", initial, value = TRUE)[1])), "args.R"))
opt <- parse_args(list(stats = "", id = "", correction = "bacon", threshold = 1, process = "INFLATION"), required = c("stats", "id"))
suppressPackageStartupMessages({ library(data.table); library(bacon) })

lambda <- function(z) median(z^2, na.rm = TRUE) / qchisq(0.5, 1)
d <- fread(opt$stats)
absent <- setdiff(c("cpg", "beta", "se"), names(d))
if (length(absent)) stop("Column missing in ", basename(opt$stats), ": ", paste(absent, collapse = ", "))
unusable <- !is.finite(d$beta) | !is.finite(d$se) | d$se <= 0
d <- d[!unusable]
# A CpG listed twice would count twice in lambda and in the number of hits; the first row is kept
twice <- duplicated(d$cpg)
d <- d[!twice]
if (any(unusable) || any(twice)) message(opt$id, ": left out ", sum(unusable), " rows without a usable effect and ", sum(twice), " repeated CpGs")
if (!"p" %in% names(d)) d[, p := 2 * pnorm(-abs(beta / se))]
z <- qnorm(pmax(d$p, 1e-300) / 2, lower.tail = FALSE) * sign(d$beta)
set.seed(1)
bc <- bacon(teststatistics = z, na.exclude = TRUE)
l <- lambda(z)
d[, `:=`(se_raw = se, beta_raw = beta)]
applied <- "none"
if (opt$correction == "lambda" && l > opt$threshold) {
    d[, se := se * sqrt(l)]
    applied <- "lambda"
} else if (opt$correction == "bacon") {
    d[, beta := beta - bias(bc)[1] * se]
    d[, se := se * inflation(bc)[1]]
    applied <- "bacon"
} else if (!opt$correction %in% c("none", "lambda")) stop("--correction must be none, lambda or bacon")
if (applied != "none") d[, p := 2 * pnorm(-abs(beta / se))]
d[, fdr := p.adjust(p, "BH")]
z2 <- d[, qnorm(pmax(p, 1e-300) / 2, lower.tail = FALSE)]
k <- strsplit(opt$id, "__", fixed = TRUE)[[1]]
fwrite(d, paste0(opt$id, ".corrected.tsv.gz"), sep = "\t")
fwrite(data.table(cohort = k[1], stratum = k[2], model = k[3], cpgs = nrow(d), unusable_rows = sum(unusable), repeated_cpgs = sum(twice), lambda = l,
                  bacon_inflation = inflation(bc)[1], bacon_bias = bias(bc)[1], correction = applied,
                  lambda_after = lambda(z2), hits_bonferroni = sum(d$p < 0.05 / nrow(d)), hits_fdr = sum(d$fdr < 0.05)),
       paste0(opt$id, ".inflation.tsv"), sep = "\t")
write_versions(opt$process, c("bacon", "data.table"))
