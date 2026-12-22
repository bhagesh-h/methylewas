#!/usr/bin/env Rscript
# Published full EWAS statistics of the CHS cohort (Uddin 2022) in the format of --sumstats.
#   Rscript prepare_chs.R <Uddin2022_EWAS_CHIP_DNMT3A_TET2.zip> <output folder>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(TRUE); out <- a[2]; dir.create(out, FALSE, TRUE)
tmp <- tempfile(); utils::unzip(a[1], exdir = tmp)
n <- c(Any = "CHS_OverallCHIP", DNMT3A = "CHS_DNMT3A_CHIP", TET2 = "CHS_TET2_CHIP", Expanded = "CHS_expandedCHIP")
sheet <- rbindlist(lapply(names(n), function(m) {
    d <- fread(file.path(tmp, paste0(n[[m]], "_EWAS_2022.txt.gz")))
    f <- file.path(normalizePath(out), paste0("CHS_", m, ".tsv.gz"))
    # The published values have four decimals; a standard error of 0.0000 cannot be used
    fwrite(d[StdErr > 0, .(cpg = MarkerName, beta = Effect, se = StdErr, p = `P-value`)], f, sep = "\t")
    message(m, ": ", nrow(d), " CpGs, ", sum(d$StdErr <= 0), " with a standard error rounded to zero")
    data.table(cohort = "CHS", stratum = "all", model = m, stats = f)
}))
fwrite(sheet[model %in% c("DNMT3A", "TET2")], file.path(out, "sumstats_gene.csv"))
fwrite(sheet, file.path(out, "sumstats_all.csv"))
