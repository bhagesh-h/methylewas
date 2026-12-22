#!/usr/bin/env Rscript
# Inverse-variance weighted fixed-effect meta-analysis, first within each stratum, then across strata.
#
# Same estimator as METAL SCHEME STDERR (10.1093/bioinformatics/btq340) and meta::metagen (fixed effect).
# The two-step order gives the same fixed-effect estimate as one step, but another heterogeneity test:
# Kirmani 2025 tests the difference between the two strata, Uddin 2022 the difference between all cohorts. Both are written.
initial <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", initial, value = TRUE)[1])), "args.R"))
opt <- parse_args(list(
    files = "",          # comma-separated statistics files named <cohort>__<stratum>__<model>.*
    model = "model", min_cohorts = 2, probes = "all", process = "META"
), required = "files")
suppressPackageStartupMessages(library(data.table))

ivw <- function(b, s) {
    w <- 1 / s^2
    w[is.na(b)] <- NA
    k <- rowSums(!is.na(w))
    W <- rowSums(w, na.rm = TRUE)
    est <- rowSums(w * b, na.rm = TRUE) / W
    se <- sqrt(1 / W)
    q <- rowSums(w * (b - est)^2, na.rm = TRUE)
    # DerSimonian-Laird random effects, reported next to the fixed effect
    tau2 <- pmax(0, (q - (k - 1)) / (W - rowSums(w^2, na.rm = TRUE) / W))
    tau2[k < 2] <- 0
    wr <- 1 / (s^2 + tau2)
    wr[is.na(b)] <- NA
    data.table(beta = est, se = se, p = 2 * pnorm(-abs(est / se)), k = k, q = q,
               het_p = ifelse(k > 1, pchisq(q, k - 1, lower.tail = FALSE), NA_real_),
               i2 = ifelse(k > 1 & q > 0, pmax(0, (q - (k - 1)) / q), 0),
               beta_random = rowSums(wr * b, na.rm = TRUE) / rowSums(wr, na.rm = TRUE),
               p_random = 2 * pnorm(-abs(rowSums(wr * b, na.rm = TRUE) / sqrt(rowSums(wr, na.rm = TRUE)))))
}

files <- sort(strsplit(opt$files, ",")[[1]])
key <- tstrsplit(sub("\\..*$", "", basename(files)), "__", fixed = TRUE)
unit <- paste(key[[1]], key[[2]], sep = ".")
stats <- lapply(files, fread)
cpgs <- if (opt$probes == "shared") Reduce(intersect, lapply(stats, `[[`, "cpg")) else unique(unlist(lapply(stats, `[[`, "cpg")))
cpgs <- sort(cpgs)
grab <- function(col) { m <- vapply(stats, function(d) as.numeric(d[[col]])[match(cpgs, d$cpg)], numeric(length(cpgs))); matrix(m, nrow = length(cpgs), dimnames = list(NULL, unit)) }
b <- grab("beta"); s <- grab("se"); n <- grab("n"); nc <- grab("n_cases")

all <- ivw(b, s)
# A CpG from one cohort keeps the P value of that cohort, which comes from a t distribution
own <- grab("p")
single <- all$k == 1 & rowSums(!is.na(own) & !is.na(b)) == 1
own[is.na(b)] <- 0
all[single, p := rowSums(own)[single]]
out <- data.table(cpg = cpgs, all)
# Unknown if one of the cohorts does not state it
total <- function(m) { m[is.na(b)] <- 0; rowSums(m) }
out[, `:=`(n = total(n), n_cases = total(nc))]
out[, direction := apply(b, 1, function(v) paste(ifelse(is.na(v), "?", ifelse(v > 0, "+", "-")), collapse = ""))]
strata <- unique(key[[2]])
if (length(strata) > 1) {
    per <- lapply(strata, function(g) ivw(b[, key[[2]] == g, drop = FALSE], s[, key[[2]] == g, drop = FALSE]))
    sb <- vapply(per, function(d) ifelse(d$k > 0, d$beta, NA_real_), numeric(length(cpgs)))
    ss <- vapply(per, function(d) ifelse(d$k > 0, d$se, NA_real_), numeric(length(cpgs)))
    two <- ivw(matrix(sb, nrow = length(cpgs)), matrix(ss, nrow = length(cpgs)))
    out[, `:=`(het_p_strata = two$het_p, i2_strata = two$i2)]
    for (i in seq_along(strata)) out[, paste0(c("beta.", "se.", "p."), strata[i]) := list(sb[, i], ss[, i], 2 * pnorm(-abs(sb[, i] / ss[, i])))]
}
out <- out[k >= min(opt$min_cohorts, length(files))]
out[, fdr := p.adjust(p, "BH")]
setorder(out, p)
fwrite(out, paste0(opt$model, ".meta.tsv.gz"), sep = "\t")
z2 <- qnorm(pmax(out$p, 1e-300) / 2, lower.tail = FALSE)^2
fwrite(data.table(model = opt$model, inputs = paste(unit, collapse = ","), cpgs = nrow(out), lambda = median(z2) / qchisq(0.5, 1),
                  threshold_bonferroni = 0.05 / nrow(out), hits_bonferroni = sum(out$p < 0.05 / nrow(out)), hits_1e7 = sum(out$p < 1e-7),
                  hits_fdr = sum(out$fdr < 0.05), hits_het = sum(out$fdr < 0.05 & out$het_p < 0.05, na.rm = TRUE),
                  up = sum(out$fdr < 0.05 & out$beta > 0), down = sum(out$fdr < 0.05 & out$beta < 0)),
       paste0(opt$model, ".meta_summary.tsv"), sep = "\t")
write_versions(opt$process, "data.table")
