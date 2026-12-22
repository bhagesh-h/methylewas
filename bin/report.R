#!/usr/bin/env Rscript
# Renders the HTML report from the tables of one run.
initial <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", initial, value = TRUE)[1])), "args.R"))
opt <- parse_args(list(template = "", tables = "tables", settings = "settings.json", process = "REPORT"), required = "template")
file.copy(opt$template, "run_report.Rmd")
rmarkdown::render("run_report.Rmd", output_file = "methylewas_report.html", quiet = TRUE,
                  params = list(tables = normalizePath(opt$tables), settings = normalizePath(opt$settings)),
                  intermediates_dir = tempfile("render"), envir = new.env())
write_versions(opt$process, c("rmarkdown", "ggplot2", "data.table"))
