#!/usr/bin/env Rscript
# bin/ewas.R against CpGassoc and lm(), and bin/meta.R against meta::metagen, on the synthetic test data.
#   Rscript tests/validation/compare_engines.R      (from the repository folder)
suppressPackageStartupMessages({ library(data.table); library(CpGassoc); library(meta) })
root <- getwd(); tmp <- tempfile(); dir.create(tmp); setwd(tmp)
run <- function(script, ...) { r <- system2(file.path(root, "bin", script), c(...), stdout = FALSE, stderr = FALSE); if (r != 0) stop(script, " failed") }
dat <- file.path(root, "tests", "data")
b <- readRDS(file.path(dat, "ONE_beta.rds"))[1:300, ]
saveRDS(b, "b.rds")
ph <- merge(fread(file.path(dat, "phenotypes.tsv"), na.strings = "NA"), fread(file.path(dat, "ONE_cells.tsv")), by = "sample")
ph[, person := paste0("P", (seq_len(.N) + 1) %/% 2)]       # two arrays per person
ph[, age_sq := (age - mean(age))^2]
fwrite(ph, "p.tsv", sep = "\t", na = "NA")
y <- b[, ph$sample]
cov <- as.data.frame(ph[, .(age, age_sq, sexM = as.integer(sex == "M"), CD8T, CD4T, NK, Bcell, Mono)])
res <- list()
add <- function(what, x) res[[length(res) + 1]] <<- data.table(comparison = what, largest_relative_difference = max(abs(x)))
common <- c("--beta", "b.rds", "--phenotypes", "p.tsv", "--trait", "carrier", "--covariates", shQuote("age;age^2;sex;@cells"))

run("ewas.R", common, "--model", "ols", "--engine", "ols")
o <- fread("cohort__all__ols.stats.tsv.gz")
cg <- cpg.assoc(y, ph$carrier, cov, large.data = FALSE)
add("ols, P value, CpGassoc", o$p / cg$results$P.value[match(o$cpg, cg$results$CPG.Labels)] - 1)
one <- t(vapply(o$cpg, function(k) summary(lm(y[k, ] ~ ph$carrier + ., data = cov))$coefficients[2, 1:2], numeric(2)))
add("ols, effect, lm()", o$beta / one[, 1] - 1)
add("ols, standard error, lm()", o$se / one[, 2] - 1)

run("ewas.R", common, "--model", "mixed", "--engine", "mixed", "--block", "person")
m <- fread("cohort__all__mixed.stats.tsv.gz")
lme1 <- t(vapply(m$cpg[1:50], function(k) {
    d <- na.omit(data.frame(v = y[k, ], trait = ph$carrier, cov, person = ph$person))
    summary(nlme::lme(reformulate(c("trait", names(cov)), "v"), random = ~ 1 | person, data = d))$tTable["trait", c("Value", "Std.Error", "p-value")]
}, numeric(3)))
add("mixed, effect, nlme::lme (50 CpGs)", m$beta[1:50] / lme1[, 1] - 1)
add("mixed, standard error, nlme::lme (50 CpGs)", m$se[1:50] / lme1[, 2] - 1)
add("mixed, P value, nlme::lme (50 CpGs)", m$p[1:50] / lme1[, 3] - 1)

for (g in c("G1", "G2")) run("ewas.R", common, "--model", "g", "--stratum_column", "group", "--stratum", g)
run("meta.R", "--files", "cohort__G1__g.stats.tsv.gz,cohort__G2__g.stats.tsv.gz", "--model", "g")
w <- fread("g.meta.tsv.gz")
s <- lapply(c("G1", "G2"), function(g) fread(paste0("cohort__", g, "__g.stats.tsv.gz"))[match(w$cpg, cpg)])
mg <- rbindlist(lapply(seq_len(nrow(w)), function(i) {
    x <- metagen(c(s[[1]]$beta[i], s[[2]]$beta[i]), c(s[[1]]$se[i], s[[2]]$se[i]), method.tau = "DL")
    data.table(te = x$TE.common, se = x$seTE.common, het = x$pval.Q, re = x$TE.random)
}))
add("meta, effect, metagen", w$beta / mg$te - 1)
add("meta, standard error, metagen", w$se / mg$se - 1)
add("meta, heterogeneity P, metagen", w$het_p / mg$het - 1)
add("meta, random effect, metagen", w$beta_random / mg$re - 1)
print(rbindlist(res), row.names = FALSE)
