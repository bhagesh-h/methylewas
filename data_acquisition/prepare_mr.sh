#!/usr/bin/env bash
# Converts GoDMC mQTLs (10.1038/s41588-021-00923-x) and the CAD GWAS of van der Harst 2017
# (10.1161/CIRCRESAHA.117.312086) to the formats of --mqtl and --mr_outcomes. Both are on hg19.
#   prepare_mr.sh <assoc_meta_all.csv.gz> <CAD_META.gz> <output folder>
set -euo pipefail
# cis associations with P < 5e-8, SNPs only
gzip -dc "$1" | awk -F, 'BEGIN { OFS = "\t"; print "cpg", "chr", "pos", "ea", "oa", "eaf", "beta", "se", "p", "n" }
    NR > 1 && $11 == "TRUE" && $5 + 0 < 5e-8 {
        gsub(/"/, ""); split($2, a, ":"); if (a[3] != "SNP") next
        sub("chr", "", a[1]); print $1, a[1], a[2], $7, $8, $9, $3, $4, $5, $6
    }' | gzip -1 > "$3/godmc_cis_p5e-8.tsv.gz"
gzip -dc "$2" | awk -F'\t' 'BEGIN { OFS = "\t"; print "chr", "pos", "ea", "oa", "eaf", "beta", "se", "p" }
    NR > 1 { print $17, $18, toupper($2), toupper($3), $4, $8, $9, $10 }' | gzip -1 > "$3/cad_vanderharst2017.tsv.gz"
