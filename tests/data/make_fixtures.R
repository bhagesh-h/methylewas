#!/usr/bin/env Rscript
# Synthetic data for the tests: 3 cohorts, 3000 CpGs, 60 of them with a planted effect of -0.05.
# CpG names come from the 450K annotation, so that the annotation step can run. No study data is used.
suppressPackageStartupMessages({ library(data.table); library(IlluminaHumanMethylation450kanno.ilmn12.hg19) })
out <- commandArgs(TRUE)[1]
set.seed(20260101)
loc <- as.data.frame(Locations)
cpgs <- sort(sample(rownames(loc)[loc$chr %in% paste0("chr", 1:22) & grepl("^cg", rownames(loc))], 3000))
effect <- setNames(numeric(3000), cpgs); effect[1:60] <- -0.05
base <- rbeta(3000, 2, 2) * 0.7 + 0.15
pheno <- list()
for (co in c("ONE", "TWO")) {
    n <- 120
    d <- data.table(sample = sprintf("%s_%03d", co, seq_len(n)), group = rep(c("G1", "G2"), n / 2), sex = sample(c("F", "M"), n, TRUE), age = round(rnorm(n, 65, 8), 1))
    d[, carrier := rbinom(n, 1, 0.3)]
    # Three carriers of another gene: neither case nor control
    d[, carrier_gene := carrier][which(carrier == 1)[1:3], carrier_gene := NA]
    d[, rare := as.integer(seq_len(n) <= 2)]
    y <- base + outer(effect, d$carrier) + outer(rnorm(3000, 0, 1e-3), d$age - 65) + matrix(rnorm(3000 * n, 0, 0.03), 3000)
    y <- pmin(pmax(y, 0.001), 0.999); dimnames(y) <- list(cpgs, d$sample)
    y[sample(length(y), 500)] <- NA
    saveRDS(round(y, 4), file.path(out, paste0(co, "_beta.rds")), compress = "xz")
    cf <- matrix(rgamma(n * 6, rep(c(5, 8, 3, 3, 4, 25), each = n)), n); cf <- round(cf / rowSums(cf), 4)
    fwrite(data.table(sample = d$sample, CD8T = cf[, 1], CD4T = cf[, 2], NK = cf[, 3], Bcell = cf[, 4], Mono = cf[, 5], Gran = cf[, 6]), file.path(out, paste0(co, "_cells.tsv")), sep = "\t")
    pheno[[co]] <- d
}
fwrite(rbindlist(pheno), file.path(out, "phenotypes.tsv"), sep = "\t", na = "NA", quote = FALSE)
se <- runif(3000, 0.004, 0.006)
fwrite(data.table(cpg = cpgs, beta = signif(rnorm(3000, effect, se), 5), se = signif(se, 5), n = 200, n_cases = 60), file.path(out, "REP_stats.tsv.gz"), sep = "\t")

# Mendelian randomization: a reference panel of 200 people with 3 blocks of 4 linked SNPs for each of 5 CpGs.
# The outcome changes by 0.8 per unit of methylation of the first 3 CpGs, and not with the other 2.
n <- 200; bim <- list(); mq <- list(); gw <- list(); G <- NULL
for (i in 1:5) for (b in 1:3) {
    lead <- rbinom(n, 2, 0.35)
    for (j in 1:4) {
        g <- if (j == 1) lead else ifelse(runif(n) < 0.95, lead, rbinom(n, 2, 0.35))
        G <- cbind(G, g)
        pos <- i * 1e6 + b * 1e5 + j * 1000; a <- c("A", "G"); freq <- mean(g) / 2
        bim[[length(bim) + 1]] <- data.table(1, sprintf("rs%d%d%d", i, b, j), 0, pos, a[1], a[2])
        r <- cor(g, lead); bx <- 0.3 * b / 3 * r + rnorm(1, 0, 0.002); by <- (if (i <= 3) 0.8 else 0) * 0.3 * b / 3 * r + rnorm(1, 0, 0.004)
        mq[[length(mq) + 1]] <- data.table(cpg = cpgs[i], chr = 1, pos = pos, ea = a[1], oa = a[2], eaf = round(freq, 4), beta = signif(bx, 4), se = 0.01, p = 2 * pnorm(-abs(bx / 0.01)))
        # Every second SNP is reported for the other allele, to test the alignment
        flip <- j %% 2 == 0
        gw[[length(gw) + 1]] <- data.table(chr = 1, pos = pos, ea = a[1 + flip], oa = a[2 - flip], eaf = round(if (flip) 1 - freq else freq, 4), beta = signif(if (flip) -by else by, 4), se = 0.004, p = 2 * pnorm(-abs(by / 0.004)))
    }
}
fwrite(rbindlist(mq), file.path(out, "mqtl.tsv.gz"), sep = "\t")
fwrite(rbindlist(gw), file.path(out, "outcome.tsv.gz"), sep = "\t")
fwrite(rbindlist(bim), file.path(out, "panel.bim"), sep = "\t", col.names = FALSE)
fwrite(data.table(1:n, 1:n, 0, 0, 0, -9), file.path(out, "panel.fam"), sep = " ", col.names = FALSE)
con <- file(file.path(out, "panel.bed"), "wb"); writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
for (k in seq_len(ncol(G))) { v <- c(3L, 2L, 0L)[G[, k] + 1]; writeBin(as.raw(colSums(matrix(v, 4) * c(1, 4, 16, 64))), con) }
close(con)
