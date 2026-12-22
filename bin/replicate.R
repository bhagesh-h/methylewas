#!/usr/bin/env Rscript
# Replication of discovery hits: FDR < alpha within the followed-up CpGs and the same effect direction (Uddin 2022).
initial <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", initial, value = TRUE)[1])), "args.R"))
opt <- parse_args(list(discovery = "", replication = "", model = "model", alpha = 0.05, process = "REPLICATE"),
                  required = c("discovery", "replication"))
suppressPackageStartupMessages(library(data.table))
d <- fread(opt$discovery); r <- fread(opt$replication)
hits <- d[fdr < opt$alpha]
m <- merge(hits[, .(cpg, beta, se, p, fdr)], r[, .(cpg, beta, se, p)], by = "cpg", suffixes = c(".discovery", ".replication"))
m[, fdr.replication := p.adjust(p.replication, "BH")]
m[, same_direction := sign(beta.discovery) == sign(beta.replication)]
m[, replicated := fdr.replication < opt$alpha & same_direction]
setorder(m, p.discovery)
fwrite(m, paste0(opt$model, ".replication.tsv.gz"), sep = "\t")
all <- merge(d[, .(cpg, z = beta / se)], r[, .(cpg, z = beta / se)], by = "cpg")
fwrite(data.table(model = opt$model, discovery_hits = nrow(hits), tested = nrow(m), replicated = sum(m$replicated),
                  rate = if (nrow(m)) mean(m$replicated) else NA_real_, same_direction = if (nrow(m)) mean(m$same_direction) else NA_real_,
                  z_correlation_all = cor(all$z.x, all$z.y),
                  z_correlation_hits = if (nrow(m) > 2) cor(m$beta.discovery / m$se.discovery, m$beta.replication / m$se.replication) else NA_real_),
       paste0(opt$model, ".replication_summary.tsv"), sep = "\t")
write_versions(opt$process, "data.table")
