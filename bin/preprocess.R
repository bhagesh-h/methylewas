#!/usr/bin/env Rscript
# Raw 450K IDATs of one cohort to filtered, normalised beta values, with sample and probe QC.
#
# QC rules follow the cohorts of Uddin 2022 (10.1038/s41467-022-33093-3, Supplementary Note 1) and
# Kirmani 2025 (10.1038/s41467-025-59333-w, Supplementary Methods). Each threshold is an argument.
initial <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", initial, value = TRUE)[1])), "args.R"))
opt <- parse_args(list(
    samples = "",            # TSV: sample, prefix (IDAT path without _Red.idat / _Grn.idat), optional reported_sex
    cohort = "cohort",
    norm = "noob",           # raw, noob, swan, noob_bmiq, dasen
    detp = 0.01,             # a value with detection P above this is missing
    max_sample_fail = 0.01,  # FHS 1 %, CHS 0.5 %, ARIC 5 %
    max_probe_fail = 0.05,   # ARIC 5 %, FHS 20 %
    min_intensity = 10.5,    # CHS: median log2 intensity
    probe_mask = "",         # Zhou lab manifest with MASK_general, optional
    keep_sex_chr = FALSE,
    cell_types = "houseman", # houseman or none
    cpus = 1,
    process = "PREPROCESS"
), required = "samples")

suppressPackageStartupMessages({
    library(minfi)
    library(data.table)
})
set.seed(1)
norms <- c("raw", "noob", "swan", "noob_bmiq", "dasen")
if (!opt$norm %in% norms) stop("--norm must be one of ", paste(norms, collapse = ", "))

samples <- fread(opt$samples, colClasses = list(character = "sample"))[order(sample)]
rg <- read.metharray(samples$prefix, extended = FALSE, force = TRUE)
colnames(rg) <- samples$sample
array_type <- annotation(rg)[["array"]]
if (array_type != "IlluminaHumanMethylation450k") {
    stop("Array type ", array_type, " is not supported in this version; only the 450K array is tested")
}
message(ncol(rg), " arrays read")

# --- Sample QC. Autosomal and sex-chromosome probes both count towards the failed fraction.
det <- detectionP(rg)
raw <- preprocessRaw(rg)
qc_int <- getQC(raw)
# getSex() splits the arrays into two clusters, which needs at least three arrays
sex <- if (ncol(rg) > 2) getSex(mapToGenome(raw)) else data.frame(predictedSex = NA_character_, xMed = NA_real_, yMed = NA_real_)[rep(1, ncol(rg)), ]
qc <- data.table(
    cohort = opt$cohort, sample = samples$sample,
    median_meth = qc_int$mMed, median_unmeth = qc_int$uMed,
    failed_probes = colMeans(det > opt$detp),
    predicted_sex = sex$predictedSex, xy_diff = sex$yMed - sex$xMed
)
qc[, reported_sex := if ("reported_sex" %in% names(samples)) samples$reported_sex else NA_character_]
qc[, low_intensity := median_meth < opt$min_intensity | median_unmeth < opt$min_intensity]
qc[, low_detection := failed_probes > opt$max_sample_fail]
qc[, sex_mismatch := !is.na(reported_sex) & reported_sex %in% c("M", "F") & !is.na(predicted_sex) & reported_sex != predicted_sex]
qc[, status := fifelse(low_intensity | low_detection, "FAIL", fifelse(sex_mismatch, "FLAG", "PASS"))]
keep_s <- qc$status != "FAIL"
if (sum(keep_s) < 2) stop("Fewer than two arrays pass sample QC")

# --- Cell fractions (Houseman 2012, 10.1186/1471-2105-13-86) with sorted blood cells as reference
cells <- NULL
if (opt$cell_types == "houseman") {
    suppressPackageStartupMessages(library(FlowSorted.Blood.450k))
    est <- estimateCellCounts(rg[, keep_s], compositeCellType = "Blood", processMethod = "preprocessNoob",
                              cellTypes = c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Gran"), verbose = FALSE)
    cells <- data.table(sample = colnames(rg)[keep_s], as.data.table(est))
}

# --- Normalisation
rg <- rg[, keep_s]
det <- det[, keep_s]
raw <- raw[, keep_s]
beta <- switch(opt$norm,
    raw = getBeta(raw, offset = 100),
    noob = getBeta(preprocessNoob(rg, dyeMethod = "single")),
    swan = getBeta(preprocessSWAN(rg, mSet = raw)),
    dasen = {
        d <- wateRmelon::dasen(getMeth(raw), getUnmeth(raw), getProbeType(raw))
        rownames(d) <- rownames(raw); colnames(d) <- colnames(raw); d
    },
    noob_bmiq = {
        m <- preprocessNoob(rg, dyeMethod = "single")
        b <- getBeta(m)
        design <- ifelse(getProbeType(m) == "I", 1, 2)
        fit <- parallel::mclapply(seq_len(ncol(b)), function(i) {
            set.seed(1)
            v <- b[, i]; ok <- is.finite(v)
            v[ok] <- wateRmelon::BMIQ(v[ok], design[ok], plots = FALSE, pri = FALSE)$nbeta
            v
        }, mc.cores = opt$cpus)
        bad <- vapply(fit, inherits, logical(1), "try-error")
        if (any(bad)) stop("BMIQ failed for ", paste(colnames(b)[bad], collapse = ", "), ": ", conditionMessage(attr(fit[[which(bad)[1]]], "condition")))
        out <- do.call(cbind, fit); dimnames(out) <- dimnames(b); out
    }
)
det <- det[rownames(beta), ]
beta[det > opt$detp] <- NA

# --- Probe filter, in a fixed order; a probe is counted at the first rule that removes it
anno <- getAnnotation(rg)[rownames(beta), c("chr", "pos", "strand", "Type", "Relation_to_Island", "UCSC_RefGene_Name")]
reason <- rep("kept", nrow(beta)); names(reason) <- rownames(beta)
mark <- function(hit, label) { hit[is.na(hit)] <- FALSE; reason[reason == "kept" & hit] <<- label }
mark(!grepl("^cg", rownames(beta)), "not a CpG probe")
if (nzchar(opt$probe_mask)) {
    m <- fread(opt$probe_mask, select = c("probeID", "MASK_general"))
    mark(rownames(beta) %in% m[as.logical(MASK_general), probeID], "MASK_general (SNP, mapping or cross-hybridisation)")
}
mark(rowMeans(is.na(beta)) > opt$max_probe_fail, "failed detection")
if (!opt$keep_sex_chr) mark(anno$chr %in% c("chrX", "chrY"), "sex chromosome")
beta <- beta[reason == "kept", ]
anno <- anno[rownames(beta), ]

attrition <- data.table(cohort = opt$cohort, reason = names(table(reason)), probes = as.integer(table(reason)))
saveRDS(beta, paste0(opt$cohort, "_beta.rds"))
fwrite(data.table(cpg = rownames(anno), as.data.table(as.data.frame(anno))), paste0(opt$cohort, "_cpgs.tsv.gz"), sep = "\t")
fwrite(qc, paste0(opt$cohort, "_sample_qc.tsv"), sep = "\t")
fwrite(attrition, paste0(opt$cohort, "_probe_filter.tsv"), sep = "\t")
if (is.null(cells)) cells <- data.table(sample = colnames(beta))
fwrite(cells, paste0(opt$cohort, "_cells.tsv"), sep = "\t")
grid <- seq(0, 1, length.out = 201)
dens <- apply(beta, 2, function(v) density(v, from = 0, to = 1, n = 201, na.rm = TRUE)$y)
fwrite(data.table(beta = grid, dens), paste0(opt$cohort, "_density.tsv.gz"), sep = "\t")
write_versions(opt$process, c("minfi", "wateRmelon", "data.table"))
