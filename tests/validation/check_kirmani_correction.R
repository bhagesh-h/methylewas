#!/usr/bin/env Rscript
# Which inflation correction did Kirmani 2025 apply, and to which cohorts?
# Supplementary Data 1-6 list se and se.adj of the hits of each cohort. A constant ratio per cohort gives lambda = (se.adj / se)^2.
#   Rscript check_kirmani_correction.R <folder with 41467_2025_59333_MOESM3..8_ESM.xlsx>
suppressPackageStartupMessages({ library(data.table); library(readxl) })
dir <- commandArgs(TRUE)[1]
tab <- c(`Black any` = 3, `Black DNMT3A` = 4, `Black TET2` = 5, `White any` = 6, `White DNMT3A` = 7, `White TET2` = 8)
res <- lapply(names(tab), function(n) {
    x <- as.data.table(suppressMessages(read_excel(file.path(dir, sprintf("41467_2025_59333_MOESM%d_ESM.xlsx", tab[[n]])), guess_max = 20000)))
    co <- sub("^beta\\.", "", grep("^beta\\.", names(x), value = TRUE))
    num <- function(v) if (v %in% names(x)) as.numeric(x[[v]]) else rep(NA_real_, nrow(x))
    B <- sapply(co, function(k) num(paste0("beta.", k))); S <- sapply(co, function(k) num(paste0("se.", k))); A <- sapply(co, function(k) num(paste0("se.adj.", k)))
    lam <- rbindlist(lapply(co, function(k) { r <- (A[, k] / S[, k])^2; if (all(is.na(r))) NULL else data.table(table = n, cohort = k, lambda = median(r, na.rm = TRUE), spread = diff(range(r, na.rm = TRUE))) }))
    use <- ifelse(is.na(A), S, A); te <- num("all.TE.fixed"); se <- num("all.seTE.fixed")
    ivw <- function(s) { w <- 1 / s^2; w[is.na(B)] <- NA; list(b = rowSums(w * B, na.rm = TRUE) / rowSums(w, na.rm = TRUE), s = 1 / sqrt(rowSums(w, na.rm = TRUE))) }
    a <- ivw(use); r <- ivw(S)
    list(lam, data.table(table = n, cpgs = sum(!is.na(te)), adjusted_max_diff_effect = max(abs(a$b - te), na.rm = TRUE), adjusted_max_rel_diff_se = max(abs(a$s / se - 1), na.rm = TRUE), raw_max_rel_diff_se = max(abs(r$s / se - 1), na.rm = TRUE)))
})
print(rbindlist(lapply(res, `[[`, 1)), row.names = FALSE); print(rbindlist(lapply(res, `[[`, 2)), row.names = FALSE)
