#!/usr/bin/env Rscript
# 14_report_fixes.R
# Fixes found while reviewing report_numbers.md. Reads saved results and the two
# benchmark inputs; never touches the IL-10 raw data.
#   A. Signed-statistic correlations, using sign(log2FC) * -log10(p) for every method
#      (edgeR's saved stat is an unsigned F).
#   B. Protein overlap by gene symbol (checks the MSstats ID mismatch).
#   C. Gene vs pathway Jaccard, within-omics pairs only, methods with >= 1 hit.
#   D. PXD000279 benchmark with 3 normalization versions.
#   E. Schurch benchmark with a strict reference (padj < 0.05 and |log2FC| >= 1 in both
#      DESeq2 and edgeR on all samples) and a true-null set (padj > 0.5 in both).
# Output: results/report_fixes.md plus CSVs in results/bench/.
# Run from the project root:  Rscript scripts/14_report_fixes.R

# ===== SETTINGS =====
DE_DIR        <- "results/de"
OUT_MD        <- "results/report_fixes.md"
BENCH_DIR     <- "results/bench"
PXD_PG        <- "data/raw/bench_prot/proteinGroups.txt"
SCHURCH_RDS   <- "data/raw/bench_rna/schurch16_se.rds"
PADJ_CUT      <- 0.05
REF_LFC       <- 1        # strict Schurch reference |log2FC|
NULL_PADJ     <- 0.5      # Schurch true-null: padj > this in both
N_VALUES      <- c(3, 5, 10)
N_REPS        <- 10
SEED          <- 871
MIN_VALID     <- 2        # protein filter: valid values per group
RUN_D         <- TRUE
RUN_E         <- TRUE
# ====================

suppressPackageStartupMessages({
  library(limma); library(edgeR)
})
dir.create(BENCH_DIR, showWarnings = FALSE, recursive = TRUE)
md <- c("# Report fixes", "", paste("Generated", format(Sys.time())), "")
say <- function(...) cat(..., "\n", sep = "")

md_table <- function(df, digits = 3) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  for (j in seq_along(df)) if (is.numeric(df[[j]])) df[[j]] <- signif(df[[j]], digits)
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")), "")
}
add <- function(title, df, note = NULL) {
  md <<- c(md, paste("##", title), "", if (!is.null(note)) c(note, ""), md_table(df))
}

auc_fun <- function(score, truth) {          # Mann-Whitney AUC, higher score = more DE
  ok <- !is.na(score) & !is.na(truth)
  s <- score[ok]; t <- truth[ok]
  n1 <- sum(t); n0 <- sum(!t)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(s)
  (sum(r[t]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# ---------- load saved DE tables ----------
de_files <- list.files(DE_DIR, pattern = "\\.csv$", full.names = TRUE)
de <- lapply(de_files, read.csv, stringsAsFactors = FALSE)
names(de) <- sub("\\.csv$", "", basename(de_files))
de <- de[sapply(de, function(d) all(c("feature_id", "log2FC", "pvalue", "padj") %in% names(d)))]
say("Loaded DE tables: ", paste(names(de), collapse = ", "))

# ===================== A. signed statistic correlations =====================
signed <- function(d) sign(d$log2FC) * -log10(pmax(d$pvalue, 1e-300))
for (om in c("rna", "protein")) {
  keys <- grep(paste0("^", om, "_"), names(de), value = TRUE)
  if (length(keys) < 2) next
  idcol <- if (om == "protein") "gene_symbol" else "feature_id"
  vecs <- lapply(keys, function(k) {
    d <- de[[k]]; d <- d[!is.na(d[[idcol]]) & d[[idcol]] != "", ]
    d <- d[!duplicated(d[[idcol]]), ]
    setNames(signed(d), d[[idcol]])
  })
  common <- Reduce(intersect, lapply(vecs, names))
  m <- sapply(vecs, function(v) v[common])
  colnames(m) <- sub(paste0("^", om, "_"), "", keys)
  cm <- round(cor(m, method = "spearman", use = "pairwise.complete.obs"), 3)
  add(paste0("A. ", om, ": Spearman of sign(log2FC) * -log10(p)"),
      cbind(method = rownames(cm), as.data.frame(cm)),
      paste0("Matched on ", idcol, "; ", length(common), " features in all methods."))
  if (om == "rna" && "edgeR_QL" %in% colnames(m)) {
    e <- de[[paste0(om, "_edgeR_QL")]]
    say(if (all(e$stat >= 0, na.rm = TRUE)) "CONFIRMED: saved edgeR stat is unsigned (all >= 0)"
        else "NOTE: saved edgeR stat has negative values")
  }
}

# ===================== B. protein overlap by gene symbol =====================
pkeys <- grep("^protein_", names(de), value = TRUE)
sig_sets <- function(keys, idcol) lapply(setNames(keys, keys), function(k) {
  d <- de[[k]]; unique(na.omit(d[[idcol]][!is.na(d$padj) & d$padj < PADJ_CUT & d[[idcol]] != ""]))
})
jac <- function(a, b) if (length(union(a, b)) == 0) NA else length(intersect(a, b)) / length(union(a, b))
if (length(pkeys) >= 2) {
  rows <- list()
  for (idcol in c("feature_id", "gene_symbol")) {
    s <- sig_sets(pkeys, idcol)
    pr <- combn(pkeys, 2)
    for (i in seq_len(ncol(pr))) {
      a <- pr[1, i]; b <- pr[2, i]
      rows[[length(rows) + 1]] <- data.frame(
        matched_on = idcol, method_a = sub("protein_", "", a), method_b = sub("protein_", "", b),
        n_a = length(s[[a]]), n_b = length(s[[b]]), shared = length(intersect(s[[a]], s[[b]])),
        jaccard = jac(s[[a]], s[[b]]))
    }
  }
  add("B. Protein overlap of significant sets, by feature_id vs gene_symbol",
      do.call(rbind, rows),
      "If the gene_symbol Jaccard for MSstats is much higher than the feature_id one, the saved table used mismatched IDs.")
  if ("protein_MSstats" %in% pkeys && "protein_limma" %in% pkeys) {
    ex <- data.frame(limma = head(de$protein_limma$feature_id, 5),
                     MSstats = head(de$protein_MSstats$feature_id, 5))
    add("B2. Example feature_id values (limma vs MSstats)", ex)
    tested_shared <- length(intersect(de$protein_limma$gene_symbol, de$protein_MSstats$gene_symbol))
    md <<- c(md, paste0("Proteins tested by both limma and MSstats (by gene symbol): ", tested_shared), "")
  }
}

# ===================== C. gene vs pathway Jaccard, within omics =====================
gene_rows <- list()
for (om in c("rna", "protein")) {
  keys <- grep(paste0("^", om, "_"), names(de), value = TRUE)
  idcol <- if (om == "protein") "gene_symbol" else "feature_id"
  s <- sig_sets(keys, idcol)
  keys <- keys[sapply(s[keys], length) > 0]
  if (length(keys) < 2) next
  pr <- combn(keys, 2)
  for (i in seq_len(ncol(pr))) gene_rows[[length(gene_rows) + 1]] <- data.frame(
    omics = om, pair = paste(sub(paste0(om, "_"), "", pr[1, i]), sub(paste0(om, "_"), "", pr[2, i]), sep = " vs "),
    key_a = pr[1, i], key_b = pr[2, i], gene_jaccard = jac(s[[pr[1, i]]], s[[pr[2, i]]]))
}
gene_tab <- do.call(rbind, gene_rows)
pw_files <- list.files("results", pattern = "^(hallmark|gobp)_jaccard\\.csv$", recursive = TRUE, full.names = TRUE)
if (!is.null(gene_tab) && length(pw_files) > 0) {
  for (pf in pw_files) {
    pw <- read.csv(pf, stringsAsFactors = FALSE)
    coll <- sub("_jaccard\\.csv$", "", basename(pf))
    gene_tab[[paste0(coll, "_jaccard")]] <- mapply(function(a, b) {
      hit <- pw$jaccard[(pw$method_a == a & pw$method_b == b) | (pw$method_a == b & pw$method_b == a)]
      if (length(hit)) hit[1] else NA
    }, gene_tab$key_a, gene_tab$key_b)
  }
  out <- gene_tab[, setdiff(names(gene_tab), c("key_a", "key_b"))]
  add("C. Gene vs pathway Jaccard (within omics, methods with >= 1 significant gene)", out)
  means <- data.frame(level = c("gene", grep("_jaccard$", names(out), value = TRUE)[-1]),
                      mean_jaccard = c(mean(out$gene_jaccard, na.rm = TRUE),
                                       sapply(grep("_jaccard$", names(out), value = TRUE)[-1],
                                              function(cn) mean(out[[cn]], na.rm = TRUE))))
  add("C2. Mean Jaccard over the same pairs", means)
} else say("WARN: section C skipped (no pathway Jaccard files or <2 methods with hits)")

# ===================== D. PXD000279, 3 normalization versions =====================
if (RUN_D && file.exists(PXD_PG)) {
  suppressPackageStartupMessages(library(DEqMS))
  pg <- read.delim(PXD_PG, stringsAsFactors = FALSE, check.names = FALSE)
  flag <- function(col) if (col %in% names(pg)) pg[[col]] == "+" else rep(FALSE, nrow(pg))
  pg <- pg[!(flag("Reverse") | flag("Potential contaminant") | flag("Only identified by site")), ]
  lfq_cols <- grep("^LFQ intensity ", names(pg), value = TRUE)
  samp <- sub("^LFQ intensity ", "", lfq_cols)
  grp <- ifelse(grepl("^H", samp, ignore.case = TRUE), "H", ifelse(grepl("^L", samp, ignore.case = TRUE), "L", NA))
  say("PXD000279 samples: ", paste(samp, grp, sep = "=", collapse = ", "))
  if (any(is.na(grp)) || sum(grp == "H") != 3 || sum(grp == "L") != 3)
    stop("Could not assign 3 H + 3 L samples from LFQ column names; edit grp in section D.")
  txt <- paste(pg[["Protein IDs"]], if ("Fasta headers" %in% names(pg)) pg[["Fasta headers"]] else "",
               if ("Species" %in% names(pg)) pg[["Species"]] else "")
  ecoli <- grepl("ECOLI|Escherichia", txt, ignore.case = TRUE)
  human <- grepl("HUMAN|Homo sapiens", txt, ignore.case = TRUE)
  keep_sp <- xor(ecoli, human)
  say("PXD000279 species: E. coli ", sum(ecoli & !human), ", human ", sum(human & !ecoli),
      ", mixed/unknown dropped ", sum(!keep_sp))
  pg <- pg[keep_sp, ]; ecoli <- ecoli[keep_sp]
  x <- as.matrix(pg[, lfq_cols]); x[x == 0] <- NA; x <- log2(x)
  okH <- rowSums(!is.na(x[, grp == "H"])) >= MIN_VALID
  okL <- rowSums(!is.na(x[, grp == "L"])) >= MIN_VALID
  x <- x[okH & okL, ]; truth <- ecoli[okH & okL]; pg <- pg[okH & okL, ]
  cnt <- if ("Razor + unique peptides" %in% names(pg)) pg[["Razor + unique peptides"]] else pg[["Peptides"]]
  cnt <- pmax(as.numeric(cnt), 1)
  rownames(x) <- make.unique(pg[["Protein IDs"]])
  say("PXD000279 after filter: ", nrow(x), " proteins (", sum(truth), " E. coli = true DE)")

  norms <- list(
    no_centering = x,
    median_all = sweep(x, 2, apply(x, 2, median, na.rm = TRUE)),
    median_human_only = sweep(x, 2, apply(x[!truth, ], 2, median, na.rm = TRUE)))
  g <- factor(grp, levels = c("L", "H"))
  design <- model.matrix(~ g)
  welch <- function(m) {
    a <- m[, g == "H", drop = FALSE]; b <- m[, g == "L", drop = FALSE]
    na <- rowSums(!is.na(a)); nb <- rowSums(!is.na(b))
    ma <- rowMeans(a, na.rm = TRUE); mb <- rowMeans(b, na.rm = TRUE)
    va <- apply(a, 1, var, na.rm = TRUE); vb <- apply(b, 1, var, na.rm = TRUE)
    se2 <- va / na + vb / nb
    t <- (ma - mb) / sqrt(se2)
    df <- se2^2 / ((va / na)^2 / (na - 1) + (vb / nb)^2 / (nb - 1))
    data.frame(log2FC = ma - mb, p = 2 * pt(-abs(t), df))
  }
  res_rows <- list()
  for (nm in names(norms)) {
    m <- norms[[nm]]
    fit <- eBayes(lmFit(m, design))
    lim <- data.frame(log2FC = fit$coefficients[, 2], p = fit$p.value[, 2])
    fit$count <- cnt
    fq <- spectraCounteBayes(fit)
    deq <- data.frame(log2FC = fq$coefficients[, 2], p = fq$sca.p[, 2])
    wl <- welch(m)
    for (meth in c("limma", "DEqMS", "Welch_t")) {
      r <- switch(meth, limma = lim, DEqMS = deq, Welch_t = wl)
      padj <- p.adjust(r$p, "BH"); call <- !is.na(padj) & padj < PADJ_CUT
      tp <- sum(call & truth); fp <- sum(call & !truth)
      res_rows[[length(res_rows) + 1]] <- data.frame(
        normalization = nm, method = meth, n_called = sum(call), tp = tp, fp = fp,
        sensitivity = tp / sum(truth), precision = if (tp + fp) tp / (tp + fp) else NA,
        observed_fdr = if (tp + fp) fp / (tp + fp) else NA,
        auc = auc_fun(-log10(r$p), truth),
        median_log2FC_human = median(r$log2FC[!truth], na.rm = TRUE),
        median_log2FC_ecoli = median(r$log2FC[truth], na.rm = TRUE))
    }
  }
  bench_p <- do.call(rbind, res_rows)
  write.csv(bench_p, file.path(BENCH_DIR, "protein_bench_normalization.csv"), row.names = FALSE)
  add("D. PXD000279 by normalization version", bench_p,
      "Human proteins should have median log2FC near 0. E. coli should be near log2(3) = 1.58 in absolute value.")
} else if (RUN_D) say("WARN: ", PXD_PG, " not found, section D skipped")

# ===================== E. Schurch strict reference =====================
if (RUN_E && file.exists(SCHURCH_RDS)) {
  suppressPackageStartupMessages({ library(DESeq2); library(SummarizedExperiment) })
  se <- readRDS(SCHURCH_RDS)
  counts <- round(as.matrix(assay(se, "counts")))
  cond <- factor(ifelse(grepl("^wild", se$condition, ignore.case = TRUE), "WT", "KO"), levels = c("WT", "KO"))
  say("Schurch: ", sum(cond == "WT"), " WT, ", sum(cond == "KO"), " KO, ", nrow(counts), " genes")

  run_deseq <- function(cnt, gr) {
    dds <- DESeqDataSetFromMatrix(cnt, data.frame(g = gr), ~ g)
    dds <- DESeq(dds, quiet = TRUE)
    r <- results(dds, independentFiltering = FALSE)
    data.frame(id = rownames(r), log2FC = r$log2FoldChange, p = r$pvalue, padj = r$padj)
  }
  run_edger <- function(cnt, gr) {
    y <- calcNormFactors(DGEList(cnt))
    d <- model.matrix(~ gr); y <- estimateDisp(y, d)
    t <- glmQLFTest(glmQLFit(y, d), coef = 2)$table
    data.frame(id = rownames(t), log2FC = t$logFC, p = t$PValue, padj = p.adjust(t$PValue, "BH"))
  }
  run_voom <- function(cnt, gr) {
    y <- calcNormFactors(DGEList(cnt)); d <- model.matrix(~ gr)
    fit <- eBayes(lmFit(voom(y, d), d))
    data.frame(id = rownames(cnt), log2FC = fit$coefficients[, 2], p = fit$p.value[, 2],
               padj = p.adjust(fit$p.value[, 2], "BH"))
  }
  run_welch <- function(cnt, gr) {
    y <- calcNormFactors(DGEList(cnt)); lc <- log2(cpm(y) + 1)
    a <- lc[, gr == "KO", drop = FALSE]; b <- lc[, gr == "WT", drop = FALSE]
    na <- ncol(a); nb <- ncol(b)
    va <- apply(a, 1, var); vb <- apply(b, 1, var); se2 <- va / na + vb / nb
    t <- (rowMeans(a) - rowMeans(b)) / sqrt(se2)
    df <- se2^2 / ((va / na)^2 / (na - 1) + (vb / nb)^2 / (nb - 1))
    p <- 2 * pt(-abs(t), df); p[!is.finite(p)] <- 1
    data.frame(id = rownames(cnt), log2FC = rowMeans(a) - rowMeans(b), p = p, padj = p.adjust(p, "BH"))
  }
  methods <- list(DESeq2 = run_deseq, edgeR_QL = run_edger, limma_voom = run_voom, Welch_t = run_welch)

  keep <- filterByExpr(DGEList(counts), group = cond)
  full <- counts[keep, ]
  say("Schurch full-data reference: running DESeq2 and edgeR on ", ncol(full), " samples (a few minutes)...")
  fd <- run_deseq(full, cond); fe <- run_edger(full, cond)
  stopifnot(identical(fd$id, fe$id))
  pos <- fd$padj < PADJ_CUT & fe$padj < PADJ_CUT & abs(fd$log2FC) >= REF_LFC & abs(fe$log2FC) >= REF_LFC
  nul <- fd$padj > NULL_PADJ & fe$padj > NULL_PADJ
  pos[is.na(pos)] <- FALSE; nul[is.na(nul)] <- FALSE
  ref <- data.frame(id = fd$id, truth = ifelse(pos, "DE", ifelse(nul, "null", "excluded")))
  write.csv(ref, file.path(BENCH_DIR, "rna_bench_strict_reference.csv"), row.names = FALSE)
  add("E1. Schurch strict reference sizes",
      data.frame(set = c("tested after filter", "true DE (padj<0.05 & |LFC|>=1, both)",
                         "true null (padj>0.5, both)", "excluded (in between)"),
                 n = c(nrow(ref), sum(pos), sum(nul), sum(!pos & !nul))))
  pos_ids <- ref$id[pos]; nul_ids <- ref$id[nul]

  set.seed(SEED)
  wt <- which(cond == "WT"); ko <- which(cond == "KO")
  rows <- list()
  for (n in N_VALUES) for (rep in seq_len(N_REPS)) {
    idx <- c(sample(wt, n), sample(ko, n))
    cnt <- counts[, idx]; gr <- droplevels(cond[idx])
    cnt <- cnt[filterByExpr(DGEList(cnt), group = gr), ]
    for (meth in names(methods)) {
      r <- tryCatch(methods[[meth]](cnt, gr), error = function(e) NULL)
      if (is.null(r)) { say("WARN: ", meth, " failed at n=", n, " rep=", rep); next }
      called <- r$id[!is.na(r$padj) & r$padj < PADJ_CUT]
      tp <- length(intersect(called, pos_ids)); fp <- length(intersect(called, nul_ids))
      sc <- r[r$id %in% c(pos_ids, nul_ids), ]
      rows[[length(rows) + 1]] <- data.frame(
        method = meth, n_per_group = n, rep = rep, n_called = length(called), tp = tp, fp = fp,
        sensitivity = tp / length(pos_ids), precision = if (tp + fp) tp / (tp + fp) else NA,
        observed_fdr = if (tp + fp) fp / (tp + fp) else NA,
        auc = auc_fun(-log10(sc$p), sc$id %in% pos_ids))
    }
    say("done n=", n, " rep=", rep)
  }
  raw <- do.call(rbind, rows)
  write.csv(raw, file.path(BENCH_DIR, "rna_bench_strict_raw.csv"), row.names = FALSE)
  summ <- do.call(rbind, lapply(split(raw, list(raw$method, raw$n_per_group), drop = TRUE), function(d) {
    data.frame(method = d$method[1], n_per_group = d$n_per_group[1], reps = nrow(d),
               n_called_mean = mean(d$n_called),
               sensitivity_mean = mean(d$sensitivity), sensitivity_sd = sd(d$sensitivity),
               precision_mean = mean(d$precision, na.rm = TRUE),
               observed_fdr_mean = mean(d$observed_fdr, na.rm = TRUE), observed_fdr_sd = sd(d$observed_fdr, na.rm = TRUE),
               auc_mean = mean(d$auc, na.rm = TRUE), auc_sd = sd(d$auc, na.rm = TRUE))
  }))
  summ <- summ[order(summ$n_per_group, summ$method), ]
  write.csv(summ, file.path(BENCH_DIR, "rna_bench_strict_summary.csv"), row.names = FALSE)
  add("E2. Schurch benchmark, strict reference (mean over subsamples)", summ,
      "FDR = calls that are true nulls / (true DE + true null calls). Calls in the excluded band are not scored.")
} else if (RUN_E) say("WARN: ", SCHURCH_RDS, " not found, section E skipped")

writeLines(md, OUT_MD)
say("PASS: wrote ", OUT_MD)
writeLines(capture.output(sessionInfo()), file.path(BENCH_DIR, "sessionInfo_14.txt"))
