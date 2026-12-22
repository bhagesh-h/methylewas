#!/usr/bin/env Rscript
# Association of one trait with every CpG in one cohort stratum.
#
# beta value ~ trait + covariates (Uddin 2022 and Kirmani 2025 use beta values, not M-values).
#   ols    ordinary least squares, t-test (as CpGassoc without random effects, 10.1093/bioinformatics/bts124)
#   limma  the same model with moderated variance (10.1093/nar/gkv007)
#   mixed  random intercept per value of --block, for repeated arrays of one person (CpGassoc, random = TRUE)
# Samples with a missing trait or covariate are left out. In the CHIP models, carriers of another CHIP
# gene must have an empty trait value, so that they are not counted as controls (authors' code, MMesbahU/CHIP-EWAS).
initial <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", initial, value = TRUE)[1])), "args.R"))
opt <- parse_args(list(
    beta = "", phenotypes = "", cells = "", trait = "", covariates = "", block = "",
    stratum_column = "", stratum = "all", cohort = "cohort", model = "model",
    engine = "ols", scale = "beta", min_cases = 5, process = "EWAS"
), required = c("beta", "phenotypes", "trait"))
suppressPackageStartupMessages({ library(data.table); library(limma) })

beta <- readRDS(opt$beta)
pheno <- fread(opt$phenotypes, colClasses = list(character = "sample"), na.strings = c("", "NA"))
if (nzchar(opt$cells)) {
    cells <- fread(opt$cells, colClasses = list(character = "sample"))
    pheno <- merge(pheno, cells, by = "sample", suffixes = c("", ".cells"))
}
covs <- trimws(strsplit(opt$covariates, "[;,]")[[1]])
covs <- covs[nzchar(covs)]
if ("@cells" %in% covs) {
    # One fraction is left out, because the fractions add up to about 1
    covs <- c(setdiff(covs, "@cells"), c("CD8T", "CD4T", "NK", "Bcell", "Mono"))
}
squares <- grepl("\\^2$", covs)
for (v in sub("\\^2$", "", covs[squares])) pheno[, paste0(v, "_sq") := (get(v) - mean(get(v), na.rm = TRUE))^2]
covs <- sub("\\^2$", "_sq", covs)
need <- c(opt$trait, covs, if (nzchar(opt$block)) opt$block)
absent <- setdiff(c(need, if (nzchar(opt$stratum_column)) opt$stratum_column), names(pheno))
if (length(absent)) stop("Not in the phenotype table: ", paste(absent, collapse = ", "))

if (nzchar(opt$stratum_column)) pheno <- pheno[as.character(get(opt$stratum_column)) == opt$stratum]
pheno <- pheno[sample %in% colnames(beta)]
n_available <- nrow(pheno)
pheno <- pheno[complete.cases(pheno[, ..need])]
binary <- all(pheno[[opt$trait]] %in% c(0, 1))
n_cases <- if (binary) sum(pheno[[opt$trait]]) else NA_integer_
id <- paste(opt$cohort, opt$stratum, opt$model, sep = "__")
enough <- nrow(pheno) > 0 && (!binary || min(n_cases, nrow(pheno) - n_cases) >= opt$min_cases)
if (!enough) {
    # Reported, not hidden: the run goes on without this stratum
    message("Skipped ", id, ": ", n_cases, " cases among ", nrow(pheno), " samples (--min_cases ", opt$min_cases, ")")
    fwrite(data.table(cohort = opt$cohort, stratum = opt$stratum, model = opt$model, status = "skipped: too few cases", engine = opt$engine,
                      scale = opt$scale, n_available = n_available, n = nrow(pheno), n_cases = n_cases), paste0(id, ".info.tsv"), sep = "\t")
    write_versions(opt$process, c("limma", "CpGassoc", "data.table"))
    quit(status = 0)
}
y <- beta[, pheno$sample, drop = FALSE]
if (opt$scale == "M") {
    y <- pmin(pmax(y, 1e-3), 1 - 1e-3)
    y <- log2(y / (1 - y))
}
for (v in covs) if (is.character(pheno[[v]])) pheno[, (v) := factor(get(v))]
const <- covs[vapply(covs, function(v) uniqueN(pheno[[v]]) < 2, logical(1))]
if (length(const)) { message("Constant in this stratum, left out: ", paste(const, collapse = ", ")); covs <- setdiff(covs, const) }
design <- model.matrix(reformulate(c(opt$trait, covs)), pheno)
colnames(design)[2] <- "trait"
dropped <- nonEstimable(design)
if ("trait" %in% dropped) stop("The trait cannot be separated from the covariates in ", id)
if (!is.null(dropped)) design <- design[, setdiff(colnames(design), dropped)]

if (opt$engine %in% c("ols", "limma")) {
    fit <- suppressWarnings(lmFit(y, design))
    b <- fit$coefficients[, "trait"]
    if (opt$engine == "limma") {
        fit <- eBayes(fit)
        se <- fit$stdev.unscaled[, "trait"] * sqrt(fit$s2.post)
        df <- fit$df.total
    } else {
        se <- fit$stdev.unscaled[, "trait"] * fit$sigma
        df <- fit$df.residual
    }
    t <- b / se
    p <- 2 * pt(-abs(t), df)
} else if (opt$engine == "mixed") {
    if (!nzchar(opt$block)) stop("--engine mixed needs --block")
    suppressPackageStartupMessages(library(CpGassoc))
    fit <- cpg.assoc(y, pheno[[opt$trait]], covariates = as.data.frame(design[, -(1:2), drop = FALSE]),
                     chip.id = factor(pheno[[opt$block]]), random = TRUE, large.data = FALSE)
    o <- match(rownames(y), fit$results$CPG.Labels)
    b <- fit$coefficients$effect.size[match(rownames(y), rownames(fit$coefficients))]
    se <- fit$coefficients$std.error[match(rownames(y), rownames(fit$coefficients))]
    t <- fit$results$T.statistic[o]; p <- fit$results$P.value[o]
    df <- fit$coefficients$df[match(rownames(y), rownames(fit$coefficients))]
    if (is.null(df)) df <- NA_real_
} else stop("--engine must be ols, limma or mixed")

res <- data.table(cpg = rownames(y), beta = b, se = se, t = t, df = df, p = p,
                  n = rowSums(!is.na(y)), n_cases = n_cases, mean_beta = rowMeans(beta[, pheno$sample], na.rm = TRUE))
res <- res[is.finite(beta) & is.finite(se) & se > 0]
fwrite(res, paste0(id, ".stats.tsv.gz"), sep = "\t")
info <- data.table(cohort = opt$cohort, stratum = opt$stratum, model = opt$model, status = "tested", engine = opt$engine, scale = opt$scale,
                   n_available = n_available, n = nrow(pheno), n_cases = n_cases, cpgs = nrow(res),
                   parameters = ncol(design), formula = paste("CpG ~", paste(c(opt$trait, covs), collapse = " + ")),
                   left_out = paste(c(const, dropped), collapse = ","))
fwrite(info, paste0(id, ".info.tsv"), sep = "\t")
write_versions(opt$process, c("limma", "CpGassoc", "data.table"))
