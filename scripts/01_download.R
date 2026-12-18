# 01_download.R
# Fetch the RNA-seq gene count matrix from GEO (GSE264294) via GEOquery.
# The MaxQuant protein files (proteinGroups.txt, evidence.txt) from
# PXD051806 / iProX IPX0008667000 cannot be fetched programmatically
# (iProX has no stable REST/FTP API for scripted download); the user must
# download `Database_search_result.rar`, extract it, and place
# proteinGroups.txt and evidence.txt in data/raw/ before running later
# scripts. This script checks for their presence and WARNs if missing.
#
# Run: Rscript scripts/01_download.R

## ---- settings ---------------------------------------------------------
geo_acc      <- "GSE264294"
raw_dir      <- "data/raw"
geo_dir      <- file.path(raw_dir, "geo")
counts_out   <- file.path(raw_dir, "rna_counts.csv")
protein_groups_path <- file.path(raw_dir, "proteinGroups.txt")
evidence_path       <- file.path(raw_dir, "evidence.txt")

suppressPackageStartupMessages({
  library(GEOquery)
  library(data.table)
})

if (!dir.exists(raw_dir)) dir.create(raw_dir, recursive = TRUE)
if (!dir.exists(geo_dir)) dir.create(geo_dir, recursive = TRUE)

## ---- fetch GEO supplementary files --------------------------------------
cat(sprintf("Fetching supplementary files for %s ...\n", geo_acc))
supp_files <- tryCatch(
  getGEOSuppFiles(geo_acc, baseDir = geo_dir, makeDirectory = TRUE),
  error = function(e) {
    cat(sprintf("WARN: getGEOSuppFiles failed: %s\n", conditionMessage(e)))
    NULL
  }
)

supp_dir <- file.path(geo_dir, geo_acc)
supp_listing <- if (dir.exists(supp_dir)) list.files(supp_dir, full.names = TRUE) else character(0)

if (length(supp_listing) == 0) {
  cat(sprintf(
    "WARN: no supplementary files found under %s. Download manually from\n  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s\n  and place the gene count matrix in %s, then re-run this script.\n",
    supp_dir, geo_acc, raw_dir
  ))
} else {
  cat("Found supplementary files:\n")
  print(supp_listing)

  # Identify the count matrix file: look for something with "count" in the
  # name (case-insensitive). If there are multiple candidates, pick the
  # first and WARN so the user can confirm manually.
  count_candidates <- supp_listing[grepl("count", basename(supp_listing), ignore.case = TRUE)]
  if (length(count_candidates) == 0) {
    cat("WARN: could not auto-identify a count-matrix file by name. Inspect the files above manually.\n")
  } else {
    if (length(count_candidates) > 1) {
      cat("WARN: multiple candidate count files found, using the first:\n")
      print(count_candidates)
    }
    chosen <- count_candidates[1]
    cat(sprintf("Using candidate count file: %s\n", chosen))

    # Read (handles .csv/.tsv/.txt, gzipped or not) and write out a clean
    # copy at a predictable path for 02_rna_prep.R.
    counts_raw <- tryCatch(fread(chosen), error = function(e) NULL)
    if (is.null(counts_raw)) {
      cat(sprintf("WARN: failed to read %s with fread(). Inspect the file format manually.\n", chosen))
    } else {
      fwrite(counts_raw, counts_out)
      cat(sprintf("PASS: wrote count matrix copy to %s (%d rows x %d cols)\n",
                   counts_out, nrow(counts_raw), ncol(counts_raw)))
    }
  }
}

## ---- check for MaxQuant protein files ------------------------------------
cat("\nChecking for MaxQuant protein output files (manual download required)...\n")
protein_groups_present <- file.exists(protein_groups_path)
evidence_present       <- file.exists(evidence_path)

if (!protein_groups_present || !evidence_present) {
  cat(sprintf(
    paste0(
      "WARN: MaxQuant files not found in %s.\n",
      "  Needed: proteinGroups.txt, evidence.txt\n",
      "  Source: PXD051806 / iProX IPX0008667000\n",
      "  https://www.iprox.cn/page/project.html?id=IPX0008667000\n",
      "  Download 'Database_search_result.rar' (NOT Original_data.rar), extract it,\n",
      "  and copy proteinGroups.txt and evidence.txt into %s\n"
    ),
    raw_dir, raw_dir
  ))
} else {
  cat(sprintf("PASS: found %s\n", protein_groups_path))
  cat(sprintf("PASS: found %s\n", evidence_path))
}

## ---- self-checks ----------------------------------------------------------
cat("\n==== 01_download.R self-checks ====\n")
cat(sprintf("%s: RNA count matrix present at %s\n",
            if (file.exists(counts_out)) "PASS" else "WARN", counts_out))
cat(sprintf("%s: proteinGroups.txt present at %s\n",
            if (protein_groups_present) "PASS" else "WARN", protein_groups_path))
cat(sprintf("%s: evidence.txt present at %s\n",
            if (evidence_present) "PASS" else "WARN", evidence_path))
