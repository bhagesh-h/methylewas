#!/usr/bin/env python3
"""Write downloads.tsv: every public file used by Uddin 2022 and Kirmani 2025.

Columns: root (CHIP, databases or references), path below that root, url, md5, note.
"""
import csv
import json
import sys
import urllib.request

UA = {"User-Agent": "methylewas-download/0.1"}
rows = []


def add(root, path, url, md5="", note=""):
    rows.append((root, path, url, md5, note))


def get(url, body=None):
    head = dict(UA)
    if body is not None:
        head["Content-Type"] = "application/json"
        body = json.dumps(body).encode()
    with urllib.request.urlopen(urllib.request.Request(url, body, head), timeout=120) as r:
        return r.read().decode()


# --- TCGA-LAML 450K: raw IDATs and GDC beta values (open access)
GDC = "https://api.gdc.cancer.gov/"
flt = {"op": "and", "content": [
    {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TCGA-LAML"]}},
    {"op": "in", "content": {"field": "data_category", "value": ["DNA Methylation"]}},
    {"op": "in", "content": {"field": "platform", "value": ["illumina human methylation 450"]}},
    {"op": "in", "content": {"field": "access", "value": ["open"]}}]}
fields = ("file_id,file_name,file_size,md5sum,data_type,channel,cases.submitter_id,"
          "cases.samples.submitter_id,cases.samples.sample_type,"
          "cases.samples.portions.analytes.aliquots.submitter_id")
hits = json.loads(get(GDC + "files", {"filters": flt, "size": 2000, "fields": fields}))["data"]["hits"]
index = []
for h in hits:
    sub = "idat" if h["data_type"] == "Masked Intensities" else "beta_gdc"
    case = h["cases"][0]
    add("CHIP", f"TCGA-LAML/{sub}/{h['file_name']}", GDC + "data/" + h["file_id"], h["md5sum"], "GDC TCGA-LAML HM450")
    sample = case["samples"][0]
    index.append((h["file_name"], h["data_type"], h.get("channel") or "", case["submitter_id"],
                  sample["submitter_id"], sample["sample_type"],
                  sample["portions"][0]["analytes"][0]["aliquots"][0]["submitter_id"]))
with open(sys.argv[1] + "/tcga_laml_file_index.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["file_name", "data_type", "channel", "patient", "sample", "sample_type", "aliquot"])
    w.writerows(sorted(index))
add("CHIP", "TCGA-LAML/clinical/laml_2012_supplement_table01.xlsx", GDC + "data/b9196563-a05d-40b8-80dc-640ec712eb06", "", "TCGA 2013 NEJM patient table: sex, age, DNMT3A, TET2")
add("CHIP", "TCGA-LAML/clinical/laml_2012_mutations.maf.txt", GDC + "data/0e64f19f-504e-4edc-9cca-c67e9ea63354", "", "candidate, role checked after download")

# --- GSE87196 WGBS (Farlik 2016): 1000-cell pools of the cell types used in Uddin 2022
geo = "https://ftp.ncbi.nlm.nih.gov/geo/"
for line in get(geo + "series/GSE87nnn/GSE87196/suppl/filelist.txt").splitlines():
    f = line.split("\t")
    if f[0] != "File":
        continue
    parts = f[1].split("_")
    if parts[1] in {"HSC", "CD4", "CD8", "Bcell", "NK", "Mono", "Neut"} and parts[2] == "1000":
        gsm = parts[0]
        add("CHIP", f"GSE87196/{f[1]}", f"{geo}samples/{gsm[:-3]}nnn/{gsm}/suppl/{f[1]}", "", "WGBS counts per CpG")

# --- Published results of the two papers
for rec, sub in (("14712758", "zenodo_14712757"), ("14712523", "zenodo_14712522")):
    for f in json.loads(get(f"https://zenodo.org/api/records/{rec}/files"))["entries"]:
        add("CHIP", f"Kirmani2025/{sub}/{f['key']}", f["links"]["content"], f["checksum"].replace("md5:", ""), "full meta-EWAS statistics")
esm = "https://static-content.springer.com/esm/art%3A10.1038%2F"
for i, ext in [(1, "docx"), (2, "pdf")] + [(k, "xlsx") for k in range(3, 32)] + [(32, "pdf"), (33, "pdf"), (34, "zip")]:
    n = f"41467_2025_59333_MOESM{i}_ESM.{ext}"
    add("CHIP", f"Kirmani2025/supplementary/{n}", f"{esm}s41467-025-59333-w/MediaObjects/{n}")
for i, ext in ((1, "pdf"), (2, "pdf"), (3, "pdf"), (4, "xlsx"), (5, "pdf")):
    n = f"41467_2022_33093_MOESM{i}_ESM.{ext}"
    add("CHIP", f"Uddin2022/supplementary/{n}", f"{esm}s41467-022-33093-3/MediaObjects/{n}")
n = "Uddin2022_EWAS_CHIP_DNMT3A_TET2.zip"
add("CHIP", f"Uddin2022/ewas_full/{n}", "https://personal.broadinstitute.org/ryank/" + n, "", "full CHS discovery EWAS (CVDKP)")

# --- Databases
fhs = "https://ftp.ncbi.nlm.nih.gov/eqtl/original_submissions/FHS_meQTLs/"
for c in range(1, 23):
    n = f"cisPe6_chr{c}_clean.csv-2e11.csv.gz"
    add("databases", f"fhs_mqtl_huan2019/{n}", fhs + n, "", "FHS cis-mQTL, P < 2e-11")
add("databases", "fhs_mqtl_huan2019/trans_mQTLs_exclintra5Mb.csv.gz", fhs + "trans_mQTLs_exclintra5Mb.csv.gz", "", "FHS trans-mQTL")
eq = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-023-39936-3/MediaObjects/"
for n in ("41598_2023_39936_MOESM1_ESM.xlsx", "41598_2023_39936_MOESM2_ESM.docx"):
    add("databases", f"fhs_eqtm_keshawarz2023/{n}", eq + n, "", "FHS eQTM supplement")
add("databases", "godmc_min2021/assoc_meta_all.csv.gz", "http://fileserve.mrcieu.ac.uk/mqtl/assoc_meta_all.csv.gz", "", "GoDMC mQTL meta-analysis, all associations released")
n = "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
add("databases", f"eqtlgen_vosa2021/{n}", "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/" + n, "", "eQTLGen cis-eQTL, FDR < 0.05")
n = "2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz"
add("databases", f"eqtlgen_vosa2021/{n}", "https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/" + n, "", "eQTLGen allele frequencies")
for n in ("ewascatalog-results.txt.gz", "ewascatalog-studies.txt.gz"):
    add("databases", f"ewas_catalog/{n}", "https://www.ewascatalog.org/static//docs/" + n, "", "EWAS Catalog, release current at download date")
n = "gwas-catalog-associations_ontology-annotated-full.zip"
add("databases", f"gwas_catalog/{n}", "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/" + n, "", "GWAS Catalog, 2026-12-08 release")
cad = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/"
add("databases", "gwas_sumstats/cad_vanderharst2017/CAD_META.gz", cad + "GCST005194/CAD_META.gz", "", "CARDIoGRAMplusC4D + UKB, N = 547,261")
add("databases", "gwas_sumstats/cad_vanderharst2017/CAD_META.readme.txt", cad + "GCST005194/CAD_META.readme.txt")
add("databases", "gwas_sumstats/cad_vanderharst2017/CAD_UKBIOBANK.gz", cad + "GCST005195/CAD_UKBIOBANK.gz", "", "file named in the authors' GSMR script")

# --- References
zl = "https://zhouserver.research.chop.edu/InfiniumAnnotation/20180909/"
add("references", "infinium/hm450/HM450.hg19.manifest.tsv.gz", zl + "HM450/HM450.hg19.manifest.tsv.gz", "", "Zhou lab annotation 2018-09-09")
add("references", "infinium/epic/EPIC.hg19.manifest.tsv.gz", zl + "EPIC/EPIC.hg19.manifest.tsv.gz", "", "Zhou lab annotation 2018-09-09")
n = "humanmethylation450_15017482_v1-2.csv"
add("references", f"infinium/hm450/{n}", "https://webdata.illumina.com/downloads/productfiles/humanmethylation450/" + n, "", "Illumina manifest v1.2, used by both papers")
add("references", "ld_panel/1kg_v3/1kg.v3.tgz", "http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz", "", "1000 Genomes phase 3 PLINK files per super-population, hg19")

with open(sys.argv[1] + "/downloads.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["root", "path", "url", "md5", "note"])
    w.writerows(rows)
print(len(rows), "files")
