#!/usr/bin/env Rscript
# What the associated CpGs have in common: CpG island context, gene ontology, EWAS Catalog traits.
#
#   context   two-sided Fisher tests against all tested CpGs (Uddin 2022)
#   go        missMethyl::gometh, which corrects for the number of probes per gene and for probes shared
#             by genes (10.1186/s13059-021-02388-x)
#   catalog   one-sided Fisher tests against the traits of the EWAS Catalog (10.12688/wellcomeopenres.17598.2).
#             The background is the set of CpGs tested here, not a fixed number.
initial <- commandArgs(FALSE)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", initial, value = TRUE)[1])), "args.R"))
opt <- parse_args(list(meta = "", model = "model", alpha = 0.05, threshold = "fdr", catalog = "", catalog_studies = "",
                       catalog_min = 5, catalog_p = 1e-7, go = TRUE, process = "ANNOTATE"), required = "meta")
suppressPackageStartupMessages({
    library(data.table)
    library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
d <- fread(opt$meta)
cut <- if (opt$threshold == "fdr") d$fdr < opt$alpha else if (opt$threshold == "bonferroni") d$p < 0.05 / nrow(d) else d$p < as.numeric(opt$threshold)
isl <- as.data.table(as.data.frame(Islands.UCSC), keep.rownames = "cpg")
oth <- as.data.table(as.data.frame(Other), keep.rownames = "cpg")[, .(cpg, gene = UCSC_RefGene_Name, group = UCSC_RefGene_Group)]
loc <- as.data.table(as.data.frame(Locations), keep.rownames = "cpg")[, .(cpg, chr, pos)]
one <- function(x) vapply(strsplit(x, ";", fixed = TRUE), function(v) paste(unique(v), collapse = ";"), "")
d[, hit := cut]
d <- merge(d, loc, by = "cpg", all.x = TRUE)
d <- merge(d, isl[, .(cpg, relation = Relation_to_Island)], by = "cpg", all.x = TRUE)
d <- merge(d, oth, by = "cpg", all.x = TRUE)
d[, relation := sub("^[NS]_", "", relation)]
setorder(d, p)
top <- d[hit == TRUE]
top[, `:=`(gene = one(gene), group = one(group))]
fwrite(top[, -"hit"], paste0(opt$model, ".hits.tsv.gz"), sep = "\t")

sets <- list(all = d$hit, up = d$hit & d$beta > 0, down = d$hit & d$beta < 0)
context <- rbindlist(lapply(names(sets), function(s) {
    h <- sets[[s]]
    if (sum(h) < 5) return(NULL)
    rbindlist(lapply(c("Island", "Shore", "Shelf", "OpenSea"), function(k) {
        f <- fisher.test(table(factor(h, c(TRUE, FALSE)), factor(d$relation == k, c(TRUE, FALSE))))
        data.table(set = s, context = k, hits = sum(h & d$relation == k, na.rm = TRUE), hits_total = sum(h),
                   background = mean(d$relation == k, na.rm = TRUE), odds_ratio = f$estimate, ci_low = f$conf.int[1], ci_high = f$conf.int[2], p = f$p.value)
    }))
}))
if (!nrow(context)) context <- data.table(set = character(), context = character(), hits = integer(), hits_total = integer(), background = numeric(), odds_ratio = numeric(), ci_low = numeric(), ci_high = numeric(), p = numeric())
fwrite(context, paste0(opt$model, ".context.tsv"), sep = "\t")

go <- data.table(ontology = character(), term = character(), n = integer(), de = numeric(), p = numeric(), fdr = numeric(), id = character())
if (opt$go && sum(d$hit) >= 10) {
    suppressPackageStartupMessages(library(missMethyl))
    g <- as.data.table(gometh(d[hit == TRUE, cpg], all.cpg = d$cpg, collection = "GO", array.type = "450K", plot.bias = FALSE), keep.rownames = "id")
    go <- g[order(P.DE), .(ontology = ONTOLOGY, term = TERM, n = N, de = DE, p = P.DE, fdr = FDR, id)]
}
fwrite(go, paste0(opt$model, ".go.tsv.gz"), sep = "\t")

cat_out <- data.table(trait = character(), trait_cpgs = integer(), overlap = integer(), hits = integer(), tested = integer(), odds_ratio = numeric(), p = numeric(), p_bonferroni = numeric())
if (nzchar(opt$catalog) && sum(d$hit) >= 5) {
    res <- fread(opt$catalog, quote = "")
    st <- fread(opt$catalog_studies, quote = "")
    setnames(res, tolower(names(res))); setnames(st, tolower(names(st)))
    key <- intersect(c("studyid", "study_id"), names(res))[1]
    ct <- merge(res[p < opt$catalog_p & cpg %in% d$cpg, c(key, "cpg"), with = FALSE], unique(st[, c(key, "trait"), with = FALSE]), by = key)
    ct <- unique(ct[, .(trait = toupper(trait), cpg)])
    H <- d[hit == TRUE, cpg]; N <- nrow(d)
    cnt <- ct[, .(trait_cpgs = .N, overlap = sum(cpg %in% H)), by = trait][trait_cpgs >= opt$catalog_min]
    cnt[, `:=`(hits = length(H), tested = N)]
    cnt[, odds_ratio := (overlap * (N - hits - trait_cpgs + overlap)) / ((hits - overlap) * (trait_cpgs - overlap))]
    cnt[, p := phyper(overlap - 1, trait_cpgs, N - trait_cpgs, hits, lower.tail = FALSE)]
    cnt[, p_bonferroni := pmin(1, p * .N)]
    cat_out <- cnt[order(p, -odds_ratio)]
}
fwrite(cat_out, paste0(opt$model, ".ewas_catalog.tsv.gz"), sep = "\t")
write_versions(opt$process, c("missMethyl", "data.table"))
