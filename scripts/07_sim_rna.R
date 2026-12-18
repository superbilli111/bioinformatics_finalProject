# 07_sim_rna.R
# RNA simulation: known DE truth, measure sensitivity/precision/observed
# FDR/AUC/calibration per method at n = 3, 5, 10 per group. Parameters
# (gene-wise mean, dispersion, library sizes) estimated from the real WT
# samples. Runs every method through the same wrapper functions used for
# real data (03_rna_de.R logic, refactored into functions here).
#
# Run: Rscript scripts/07_sim_rna.R

## ---- settings ---------------------------------------------------------
filtered_counts_path <- "data/processed/rna_counts_filtered.csv"
samples_path         <- "data/metadata/samples.csv"
sim_dir              <- "results/sim"
fig_dir              <- "figures"

sample_sizes   <- c(3, 5, 10)
n_replicates   <- 30
pct_de         <- 0.10
lfc_range      <- c(0.5, 2)     # uniform magnitude, random sign
padj_cutoff    <- 0.05
nominal_fdrs   <- c(0.01, 0.05, 0.10)
group_levels   <- c("WT", "KO")

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(ggplot2)
})

if (!dir.exists(sim_dir)) dir.create(sim_dir, recursive = TRUE)

if (!file.exists(filtered_counts_path)) {
  stop(sprintf("WARN: %s not found. Run 02_rna_prep.R first.", filtered_counts_path))
}

## ---- estimate parameters from real WT samples --------------------------------
counts_dt <- fread(filtered_counts_path)
samples <- fread(samples_path)
samples <- samples[group %in% group_levels]
wt_cols <- samples$rna_column[samples$group == "WT"]
stopifnot(all(wt_cols %in% names(counts_dt)))

wt_counts <- as.matrix(counts_dt[, ..wt_cols])
rownames(wt_counts) <- counts_dt$feature_id

dge_wt <- DGEList(counts = wt_counts)
dge_wt <- normLibSizes(dge_wt)
dummy_group <- factor(rep("WT", ncol(wt_counts)))
dge_wt <- estimateDisp(dge_wt, model.matrix(~1, data = data.frame(dummy_group)))

gene_mean <- rowMeans(cpm(dge_wt, normalized.lib.sizes = TRUE)) * mean(dge_wt$samples$lib.size) / 1e6
gene_disp <- dge_wt$tagwise.dispersion
names(gene_disp) <- rownames(wt_counts)
real_lib_sizes <- dge_wt$samples$lib.size

n_genes <- length(gene_mean)

## ---- simulate one dataset -----------------------------------------------------
simulate_dataset <- function(n_per_group, seed, pct_de_setting = pct_de) {
  set.seed(seed)
  n_total <- 2 * n_per_group
  group <- factor(rep(group_levels, each = n_per_group), levels = group_levels)

  lib_sizes <- sample(real_lib_sizes, n_total, replace = TRUE) *
    runif(n_total, 0.9, 1.1)  # vary library sizes around real ones

  n_de <- round(n_genes * pct_de_setting)
  de_idx <- sample(seq_len(n_genes), n_de)
  log2fc_true <- rep(0, n_genes)
  mags <- runif(n_de, lfc_range[1], lfc_range[2])
  signs <- sample(c(-1, 1), n_de, replace = TRUE)
  log2fc_true[de_idx] <- mags * signs

  mu_base <- gene_mean
  mu_mat <- matrix(mu_base, nrow = n_genes, ncol = n_total)
  fc_mult <- matrix(1, nrow = n_genes, ncol = n_total)
  ko_cols <- which(group == "KO")
  fc_mult[de_idx, ko_cols] <- 2^log2fc_true[de_idx]
  mu_mat <- mu_mat * fc_mult
  mu_mat <- sweep(mu_mat, 2, lib_sizes / mean(real_lib_sizes), FUN = "*")

  size_param <- 1 / gene_disp
  size_param[!is.finite(size_param) | size_param <= 0] <- 100  # fallback for genes with ~0 dispersion

  counts_sim <- matrix(
    rnbinom(n_genes * n_total, mu = as.vector(mu_mat), size = rep(size_param, n_total)),
    nrow = n_genes, ncol = n_total
  )
  rownames(counts_sim) <- rownames(wt_counts)
  colnames(counts_sim) <- paste0(group, "_", seq_len(n_total))

  list(counts = counts_sim, group = group, truth_de = de_idx, log2fc_true = log2fc_true)
}

## ---- wrapper functions (same as 03_rna_de.R, reused here) ---------------------
run_deseq2 <- function(counts, group) {
  dds <- DESeqDataSetFromMatrix(countData = round(counts), colData = DataFrame(group = group), design = ~group)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res <- results(dds, contrast = c("group", "KO", "WT"), independentFiltering = FALSE)
  data.table(feature_id = rownames(res), pvalue = res$pvalue, padj = res$padj)
}

run_edger_ql <- function(counts, group) {
  design <- model.matrix(~group)
  dge <- DGEList(counts = round(counts), group = group)
  dge <- normLibSizes(dge)
  dge <- estimateDisp(dge, design)
  fit <- glmQLFit(dge, design)
  qlf <- glmQLFTest(fit, coef = 2)
  tt <- topTags(qlf, n = Inf, sort.by = "none")$table
  data.table(feature_id = rownames(tt), pvalue = tt$PValue, padj = tt$FDR)
}

run_limma_voom <- function(counts, group) {
  design <- model.matrix(~group)
  dge <- DGEList(counts = round(counts))
  dge <- normLibSizes(dge)
  v <- suppressWarnings(voom(dge, design))
  fit <- eBayes(lmFit(v, design))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  data.table(feature_id = rownames(tt), pvalue = tt$P.Value, padj = tt$adj.P.Val)
}

run_welch <- function(counts, group) {
  dge <- DGEList(counts = round(counts))
  dge <- normLibSizes(dge)
  log_cpm <- cpm(dge, log = TRUE, prior.count = 1)
  is_ko <- group == "KO"; is_wt <- group == "WT"
  res <- apply(log_cpm, 1, function(x) {
    tt <- tryCatch(t.test(x[is_ko], x[is_wt], var.equal = FALSE), error = function(e) NULL)
    if (is.null(tt)) return(NA_real_)
    tt$p.value
  })
  padj <- p.adjust(res, method = "BH")
  data.table(feature_id = rownames(log_cpm), pvalue = res, padj = padj)
}

methods <- list(DESeq2 = run_deseq2, edgeR_QL = run_edger_ql, limma_voom = run_limma_voom, Welch_t = run_welch)

## ---- metrics -------------------------------------------------------------------
# NOTE: truth is keyed by feature_id (not row position), because some
# methods (notably DEqMS's outputResult()) re-sort their output table, so a
# positional truth vector would silently misalign with the p-values.
compute_metrics <- function(result_dt, truth_de_idx, feature_ids) {
  truth_lookup <- setNames(rep(FALSE, length(feature_ids)), feature_ids)
  truth_lookup[feature_ids[truth_de_idx]] <- TRUE
  truth <- unname(truth_lookup[result_dt$feature_id])
  stopifnot(!anyNA(truth))

  called <- !is.na(result_dt$padj) & result_dt$padj < padj_cutoff
  tp <- sum(called & truth)
  fp <- sum(called & !truth)
  n_called <- sum(called)
  sensitivity <- tp / sum(truth)
  precision <- if (n_called > 0) tp / n_called else NA_real_
  observed_fdr <- if (n_called > 0) fp / n_called else 0

  # threshold-free AUC via pvalue ranking
  pvals <- result_dt$pvalue
  pvals[is.na(pvals)] <- 1
  ord <- order(pvals)
  truth_ord <- truth[ord]
  # simple AUC via rank-sum (Mann-Whitney U / (n_pos*n_neg))
  ranks <- rank(-pvals)  # higher rank = lower p-value = more likely DE
  n_pos <- sum(truth); n_neg <- length(truth) - n_pos
  auc <- if (n_pos > 0 && n_neg > 0) {
    (sum(ranks[truth]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
  } else NA_real_

  # partial AUC (FPR < 0.1): restrict to top 10% of negatives by p-value rank
  fpr_cutoff <- 0.1
  thresholds <- sort(unique(pvals))
  partial_auc <- NA_real_
  tryCatch({
    tpr_fpr <- t(sapply(thresholds, function(th) {
      call <- pvals <= th
      tpr <- sum(call & truth) / n_pos
      fpr <- sum(call & !truth) / n_neg
      c(fpr = fpr, tpr = tpr)
    }))
    tpr_fpr <- tpr_fpr[order(tpr_fpr[, "fpr"]), , drop = FALSE]
    keep <- tpr_fpr[, "fpr"] <= fpr_cutoff
    if (sum(keep) >= 2) {
      partial_auc <<- sum(diff(tpr_fpr[keep, "fpr"]) * zoo_mean(tpr_fpr[keep, "tpr"]))
    }
  }, error = function(e) {})

  # FDR calibration at nominal thresholds
  calib <- sapply(nominal_fdrs, function(nf) {
    call <- !is.na(result_dt$padj) & result_dt$padj < nf
    if (sum(call) == 0) return(0)
    sum(call & !truth) / sum(call)
  })
  names(calib) <- paste0("obs_fdr_at_", nominal_fdrs)

  c(sensitivity = sensitivity, precision = precision, observed_fdr = observed_fdr,
    auc = auc, partial_auc = partial_auc, n_called = n_called, calib)
}

zoo_mean <- function(x) (head(x, -1) + tail(x, -1)) / 2

## ---- run simulation grid ---------------------------------------------------
all_results <- list()
null_check <- list()

for (n_per_group in sample_sizes) {
  cat(sprintf("\n== Simulating n = %d per group ==\n", n_per_group))
  for (rep_i in seq_len(n_replicates)) {
    seed <- 1000 * n_per_group + rep_i
    sim <- simulate_dataset(n_per_group, seed)
    for (method_name in names(methods)) {
      res <- tryCatch(methods[[method_name]](sim$counts, sim$group),
                       error = function(e) { cat(sprintf("WARN: %s failed at n=%d rep=%d: %s\n", method_name, n_per_group, rep_i, conditionMessage(e))); NULL })
      if (is.null(res)) next
      m <- compute_metrics(res, sim$truth_de, rownames(wt_counts))
      all_results[[length(all_results) + 1]] <- as.list(c(
        method = method_name, n_per_group = n_per_group, replicate = rep_i, seed = seed, m
      ))
    }
  }

  # null-only check (0% DE), once per sample size
  sim_null <- simulate_dataset(n_per_group, seed = 999000 + n_per_group, pct_de_setting = 0)
  for (method_name in names(methods)) {
    res <- tryCatch(methods[[method_name]](sim_null$counts, sim_null$group), error = function(e) NULL)
    if (is.null(res)) next
    called <- !is.na(res$padj) & res$padj < padj_cutoff
    fp_rate <- sum(called) / length(called)
    null_check[[length(null_check) + 1]] <- data.table(method = method_name, n_per_group = n_per_group, fp_rate = fp_rate)
  }
}

results_dt <- rbindlist(all_results)
for (col in c("n_per_group", "replicate", "seed", "sensitivity", "precision", "observed_fdr",
              "auc", "partial_auc", "n_called", paste0("obs_fdr_at_", nominal_fdrs))) {
  results_dt[[col]] <- as.numeric(results_dt[[col]])
}
fwrite(results_dt, file.path(sim_dir, "rna_sim_results.csv"))

null_dt <- rbindlist(null_check)
fwrite(null_dt, file.path(sim_dir, "rna_sim_null_check.csv"))

## ---- summarize mean/SD over replicates ------------------------------------------
summary_dt <- results_dt[, .(
  sensitivity_mean = mean(sensitivity, na.rm = TRUE), sensitivity_sd = sd(sensitivity, na.rm = TRUE),
  precision_mean = mean(precision, na.rm = TRUE), precision_sd = sd(precision, na.rm = TRUE),
  observed_fdr_mean = mean(observed_fdr, na.rm = TRUE), observed_fdr_sd = sd(observed_fdr, na.rm = TRUE),
  auc_mean = mean(auc, na.rm = TRUE), auc_sd = sd(auc, na.rm = TRUE),
  partial_auc_mean = mean(partial_auc, na.rm = TRUE), partial_auc_sd = sd(partial_auc, na.rm = TRUE)
), by = .(method, n_per_group)]
fwrite(summary_dt, file.path(sim_dir, "rna_sim_summary.csv"))

## ---- plots: each metric vs sample size, one line per method --------------------
for (metric in c("sensitivity", "precision", "observed_fdr", "auc")) {
  mean_col <- paste0(metric, "_mean")
  sd_col <- paste0(metric, "_sd")
  p <- ggplot(summary_dt, aes(x = n_per_group, y = .data[[mean_col]], color = method)) +
    geom_line() + geom_point() +
    geom_errorbar(aes(ymin = .data[[mean_col]] - .data[[sd_col]], ymax = .data[[mean_col]] + .data[[sd_col]]), width = 0.3) +
    theme_bw() +
    labs(title = sprintf("RNA simulation: %s vs sample size", metric), x = "n per group", y = metric)
  ggsave(file.path(fig_dir, sprintf("rna_sim_%s.pdf", metric)), p, width = 6, height = 5)
}

## ---- self-checks ----------------------------------------------------------
cat("\n==== 07_sim_rna.R self-checks ====\n")
for (i in seq_len(nrow(null_dt))) {
  row <- null_dt[i]
  cat(sprintf("%s: %s at n=%d null-only false positive rate = %.3f (expect <= ~0.05)\n",
              if (row$fp_rate <= 0.07) "PASS" else "WARN", row$method, row$n_per_group, row$fp_rate))
}
cat(sprintf("PASS: wrote %d simulation result rows to %s\n", nrow(results_dt), file.path(sim_dir, "rna_sim_results.csv")))
cat(sprintf("PASS: wrote summary to %s\n", file.path(sim_dir, "rna_sim_summary.csv")))
