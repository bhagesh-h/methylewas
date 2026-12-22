#!/usr/bin/env Rscript
# Two-sample Mendelian randomization of the associated CpGs on one outcome, with cis-mQTLs as instruments.
#
#   instruments  SNPs with P < --p_mqtl, thinned to r2 < --r2 in the reference panel, strongest first
#                (r2 0.05 in Uddin 2022, 0.01 in Kirmani 2025)
#   estimate     one SNP: Wald ratio. Two or more: inverse-variance weighted (IVW) with a standard error that
#                grows with heterogeneity (10.1002/sim.7221)
#   checks       Cochran Q for two or more SNPs, MR-Egger intercept for three or more (10.1093/ije/dyv080)
#
# A result says that genetic effects on the CpG and on the outcome agree. It does not prove that methylation is
# the cause: one variant can act on both, or two variants close to each other can (10.1038/s41588-021-00923-x).
initial <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", initial, value = TRUE)[1])), "args.R"))
opt <- parse_args(list(
    hits = "",      # table with the column cpg
    mqtl = "",      # tab-separated: cpg, chr, pos, ea, oa, eaf, beta, se, p
    outcome = "",   # tab-separated: chr, pos, ea, oa, eaf, beta, se, p
    panel = "",     # PLINK bed/bim/fam prefix, same genome build
    model = "model", name = "outcome", p_mqtl = 5e-8, r2 = 0.01, max_freq_diff = 0.2, process = "MR"
), required = c("hits", "mqtl", "outcome", "panel"))
suppressPackageStartupMessages(library(data.table))

cpgs <- unique(fread(opt$hits, select = "cpg")$cpg)
empty <- data.table(cpg = character(), outcome = character(), method = character(), snps = integer(), beta = numeric(), se = numeric(), p = numeric(),
                    q_p = numeric(), egger_intercept_p = numeric(), min_f = numeric(), dropped_harmonise = integer(), fdr = numeric())
finish <- function(res, used = data.table()) {
    fwrite(res, paste0(opt$model, "__", opt$name, ".mr.tsv"), sep = "\t")
    fwrite(used, paste0(opt$model, "__", opt$name, ".mr_instruments.tsv.gz"), sep = "\t")
    write_versions(opt$process, "data.table")
    quit(status = 0)
}
writeLines(c("cpg", cpgs), "wanted.txt")
# The mQTL table has millions of rows, so it is filtered before it is loaded
x <- fread(cmd = sprintf("gzip -dcf %s | awk -F'\\t' 'NR==FNR {w[$1]; next} $1 in w' wanted.txt -", shQuote(opt$mqtl)), colClasses = list(character = "chr"))
x <- x[p < opt$p_mqtl]
if (!nrow(x)) finish(empty)
x[, `:=`(ea = toupper(ea), oa = toupper(oa), key = paste(chr, pos))]

y <- fread(opt$outcome, colClasses = list(character = "chr"))[, key := paste(chr, pos)][key %in% x$key]
y[, `:=`(ea = toupper(ea), oa = toupper(oa))]
m <- merge(x, y, by = "key", suffixes = c("", ".y"), allow.cartesian = TRUE)
swap <- m$ea == m$oa.y & m$oa == m$ea.y
m <- m[swap | (ea == ea.y & oa == oa.y)]
m[ea == oa.y, `:=`(beta.y = -beta.y, eaf.y = 1 - eaf.y)]
# A/T and C/G SNPs near a frequency of 0.5 cannot be aligned; a large frequency difference points to a strand or population error
ambiguous <- m[, paste0(ea, oa) %in% c("AT", "TA", "CG", "GC") & abs(eaf - 0.5) < 0.08]
m[, bad := ambiguous | abs(eaf - eaf.y) > opt$max_freq_diff]
dropped <- m[, .(dropped_harmonise = sum(bad)), by = cpg]
m <- m[bad == FALSE]

# Genotypes of the reference panel, read SNP by SNP from the PLINK file
bim <- fread(paste0(opt$panel, ".bim"), header = FALSE, col.names = c("chr", "snp", "cm", "pos", "a1", "a2"), colClasses = list(character = 1))
n <- length(readLines(paste0(opt$panel, ".fam")))
bim[, `:=`(row = .I, key = paste(chr, pos))]
bim <- bim[key %in% m$key][!duplicated(key)]
m <- merge(m, bim[, .(key, row, a1, a2)], by = "key")
m <- m[(ea == a1 & oa == a2) | (ea == a2 & oa == a1)]
if (!nrow(m)) finish(empty)
con <- file(paste0(opt$panel, ".bed"), "rb")
if (!identical(readBin(con, "raw", 3), as.raw(c(0x6c, 0x1b, 0x01)))) stop("Not a SNP-major PLINK bed file: ", opt$panel, ".bed")
bytes <- ceiling(n / 4)
code <- c(2, NA, 1, 0)                      # 00, 01, 10, 11
rows <- sort(unique(m$row))
geno <- matrix(NA_real_, n, length(rows))
for (i in seq_along(rows)) {
    seek(con, 3 + (rows[i] - 1) * bytes)
    b <- as.integer(readBin(con, "raw", bytes))
    g <- code[rbind(b %% 4, b %/% 4 %% 4, b %/% 16 %% 4, b %/% 64) + 1][seq_len(n)]
    g[is.na(g)] <- mean(g, na.rm = TRUE)
    geno[, i] <- g - mean(g)
}
close(con)
len <- sqrt(colSums(geno^2))
geno <- sweep(geno, 2, pmax(len, 1e-12), "/")
m <- m[row %in% rows[len > 1e-8]]
m[, col := match(row, rows)]

clump <- function(col, z) {
    left <- order(-abs(z)); kept <- integer()
    while (length(left)) {
        top <- left[1]; kept <- c(kept, top); left <- left[-1]
        if (length(left)) left <- left[drop(crossprod(geno[, col[left], drop = FALSE], geno[, col[top]]))^2 < opt$r2]
    }
    kept
}
estimate <- function(bx, by, sy) {
    k <- length(bx)
    if (k == 1) return(list(method = "Wald ratio", b = by / bx, s = sy / abs(bx), q = NA_real_, e = NA_real_))
    w <- bx^2 / sy^2
    b <- sum(w * by / bx) / sum(w)
    q <- sum(w * (by / bx - b)^2)
    s <- sqrt(1 / sum(w)) * max(1, sqrt(q / (k - 1)))
    e <- NA_real_
    if (k >= 3) {
        s1 <- sign(bx); f <- summary(lm(I(by * s1) ~ I(bx * s1), weights = 1 / sy^2))
        if (nrow(f$coefficients) == 2) e <- 2 * pt(-abs(f$coefficients[1, 1] / (f$coefficients[1, 2] / min(1, f$sigma))), k - 2)
    }
    list(method = "IVW", b = b, s = s, q = pchisq(q, k - 1, lower.tail = FALSE), e = e)
}
used <- m[, .SD[clump(col, beta / se)], by = cpg]
res <- used[, {
    r <- estimate(beta, beta.y, se.y)
    list(outcome = opt$name, method = r$method, snps = .N, beta = r$b, se = r$s, p = 2 * pnorm(-abs(r$b / r$s)), q_p = r$q, egger_intercept_p = r$e, min_f = min((beta / se)^2))
}, by = cpg]
res <- merge(res, dropped, by = "cpg", all.x = TRUE)
res[, fdr := p.adjust(p, "BH")]
setorder(res, p)
finish(res, used[, .(cpg, chr, pos, ea, oa, eaf, beta, se, p, beta_outcome = beta.y, se_outcome = se.y, p_outcome = p.y)])
