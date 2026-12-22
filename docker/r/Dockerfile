# R and Bioconductor packages for all processes of the pipeline. Build: docker build -t methylewas-r:0.1.0 docker/r
FROM rocker/r2u:24.04@sha256:cba79a1ae43bc489581624a88d70944e33038b7997c6d58776fc41073c275360
RUN apt-get update && apt-get install -y --no-install-recommends pandoc && rm -rf /var/lib/apt/lists/*
RUN Rscript -e 'install.packages(c("BiocManager","data.table","jsonlite","readxl","meta","CpGassoc","ggplot2","R.utils","nlme","sandwich"))'
RUN Rscript -e 'BiocManager::install(c("minfi","limma","bacon","wateRmelon","missMethyl","sva","IlluminaHumanMethylation450kmanifest","IlluminaHumanMethylation450kanno.ilmn12.hg19","FlowSorted.Blood.450k","DMRcate"), ask=FALSE, update=FALSE)'
RUN Rscript -e 'for (p in c("minfi","limma","bacon","wateRmelon","missMethyl","sva","CpGassoc","meta","IlluminaHumanMethylation450kmanifest","IlluminaHumanMethylation450kanno.ilmn12.hg19","FlowSorted.Blood.450k","DMRcate")) { suppressMessages(library(p, character.only=TRUE)); cat(p, as.character(packageVersion(p)), "\n") }'
# BMIQ needs RPMM, which wateRmelon only suggests
RUN Rscript -e 'install.packages("RPMM"); library(RPMM)'
# bspm installs system packages at run time, which is neither possible nor wanted in the finished image
RUN sed -i '/bspm/d' /etc/R/Rprofile.site
