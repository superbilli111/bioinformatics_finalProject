# 00_setup.R
# Install/load all packages needed for the project. Print sessionInfo() at
# the end and save it to results/sessionInfo.txt so every later script can
# assume packages already exist.
#
# Run once: Rscript scripts/00_setup.R

## ---- settings ---------------------------------------------------------
cran_packages <- c(
  "BiocManager",
  "data.table",
  "dplyr",
  "tidyr",
  "ggplot2",
  "ggrepel",
  "matrixStats",
  "UpSetR",
  "pheatmap",
  "pROC"            # 11_bench_prot.R, 12_bench_rna.R: AUC vs known truth
)

bioc_packages <- c(
  "GEOquery",       # 01_download.R: fetch GEO series + supplementary files
  "tximport",       # 02c_tximport.R: Salmon transcript -> gene counts
  "GenomicFeatures", # 02c_tximport.R: build tx2gene map from GTF
  "DESeq2",         # 03_rna_de.R
  "edgeR",          # 02_rna_prep.R, 03_rna_de.R
  "limma",          # 03_rna_de.R, 05_prot_de.R
  "apeglm",         # 03_rna_de.R: lfcShrink
  "org.Mm.eg.db",   # 02_rna_prep.R: Ensembl -> symbol mapping
  "AnnotationDbi",
  "MSstats",        # 05_prot_de.R
  "DEqMS",          # 05_prot_de.R
  "fgsea",          # 09_pathways.R
  "msigdbr"         # 09_pathways.R
)

results_dir <- "results"

## ---- install -----------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

installed <- rownames(installed.packages())

to_install_cran <- setdiff(cran_packages, installed)
if (length(to_install_cran) > 0) {
  install.packages(to_install_cran, repos = "https://cloud.r-project.org")
}

to_install_bioc <- setdiff(bioc_packages, installed)
if (length(to_install_bioc) > 0) {
  BiocManager::install(to_install_bioc, update = FALSE, ask = FALSE)
}

## ---- load and verify -----------------------------------------------------
all_packages <- c(cran_packages, bioc_packages)
load_status <- vapply(all_packages, function(pkg) {
  requireNamespace(pkg, quietly = TRUE)
}, logical(1))

## ---- save sessionInfo ----------------------------------------------------
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)
invisible(lapply(all_packages[load_status], library, character.only = TRUE))
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))

## ---- self-checks ----------------------------------------------------------
cat("\n==== 00_setup.R self-checks ====\n")
for (pkg in all_packages) {
  status <- if (load_status[[pkg]]) "PASS" else "WARN"
  cat(sprintf("%s: package '%s' available\n", status, pkg))
}
if (all(load_status)) {
  cat("PASS: all packages installed and loaded\n")
} else {
  cat("WARN: some packages failed to install/load, see above\n")
}
cat(sprintf("PASS: sessionInfo saved to %s\n", file.path(results_dir, "sessionInfo.txt")))
