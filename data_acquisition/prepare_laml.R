#!/usr/bin/env Rscript
# Input tables for the TCGA-LAML run: samplesheet, phenotypes and models.
#   Rscript prepare_laml.R <TCGA-LAML folder> <output folder>
# Mutation status comes from the DNMT3A and TET2 columns of Supplemental Table 1 of the TCGA LAML paper
# (10.1056/NEJMoa1301689). As in Uddin 2022, carriers of the other gene are neither cases nor controls.
suppressPackageStartupMessages({ library(data.table); library(readxl) })
a <- commandArgs(TRUE); src <- normalizePath(a[1]); out <- a[2]
idx <- fread(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "tcga_laml_file_index.tsv"))
idat <- idx[grepl("_(Red|Grn)\\.idat$", file_name)]
idat[, prefix := sub("_(Red|Grn)\\.idat$", "", file_name)]
arrays <- unique(idat[, .(prefix, patient, sample, sample_type, aliquot)])
message(nrow(arrays), " arrays of ", uniqueN(arrays$patient), " patients; sample types: ", paste(unique(arrays$sample_type), collapse = "; "))
arrays <- arrays[order(sample, aliquot)][!duplicated(patient)]
cl <- as.data.table(suppressMessages(read_excel(file.path(src, "clinical", "laml_2012_supplement_table01.xlsx"))))
mutated <- function(x) as.integer(!is.na(x) & nzchar(trimws(x)))
cl <- cl[!is.na(`TCGA Patient ID`), .(patient = paste0("TCGA-AB-", `TCGA Patient ID`), sex = substr(Sex, 1, 1), age = as.numeric(Age), race = Race,
             dnmt3a = mutated(DNMT3A), tet2 = mutated(TET2))]
d <- merge(arrays, cl, by = "patient")
d[, dnmt3a_only := fcase(dnmt3a == 1 & tet2 == 0, 1L, dnmt3a == 0 & tet2 == 0, 0L, default = NA_integer_)]
d[, tet2_only := fcase(dnmt3a == 0 & tet2 == 1, 1L, dnmt3a == 0 & tet2 == 0, 0L, default = NA_integer_)]
message("DNMT3A only: ", sum(d$dnmt3a_only == 1, na.rm = TRUE), ", TET2 only: ", sum(d$tet2_only == 1, na.rm = TRUE), ", both: ", d[, sum(dnmt3a & tet2)],
        ", neither: ", d[, sum(!dnmt3a & !tet2)])
dir.create(out, FALSE, TRUE)
fwrite(d[, .(sample = patient, cohort = "LAML", idat_red = file.path(src, "idat", paste0(prefix, "_Red.idat")), idat_grn = file.path(src, "idat", paste0(prefix, "_Grn.idat")), reported_sex = sex)],
       file.path(out, "samplesheet.csv"))
fwrite(d[, .(sample = patient, age, sex, race, dnmt3a_only, tet2_only)], file.path(out, "phenotypes.tsv"), sep = "\t", na = "NA", quote = FALSE)
writeLines(c("model,trait,covariates,engine", "DNMT3A,dnmt3a_only,age;sex,ols", "TET2,tet2_only,age;sex,ols"), file.path(out, "models.csv"))
