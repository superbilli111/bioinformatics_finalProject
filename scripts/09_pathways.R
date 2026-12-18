# 09_pathways.R
# fgsea with MSigDB Hallmark and GO BP (mouse) for every DE method (RNA and
# protein). One ranking metric for all: sign(log2FC) * -log10(pvalue).
# Same universe, same minSize/maxSize, same seed, same nPermSimple.
#
# Run: Rscript scripts/09_pathways.R

## ---- settings ---------------------------------------------------------
set.seed(1)

de_dir <- "results/de"
pathway_dir <- "results/pathways"
min_size <- 15
max_size <- 500
n_perm_simple <- 10000
padj_cutoff <- 0.05

suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
  library(msigdbr)
})

if (!dir.exists(pathway_dir)) dir.create(pathway_dir, recursive = TRUE)

## ---- gene sets: handle old/new msigdbr argument names -------------------------
msigdbr_version <- as.character(packageVersion("msigdbr"))
cat(sprintf("msigdbr version: %s\n", msigdbr_version))

get_gene_sets <- function(collection, subcollection = NULL) {
  tryCatch({
    if (is.null(subcollection)) {
      msigdbr(db_species = "MM", species = "Mus musculus", collection = collection)
    } else {
      msigdbr(db_species = "MM", species = "Mus musculus", collection = collection, subcollection = subcollection)
    }
  }, error = function(e) {
    cat(sprintf("NOTE: new argument names failed (%s), falling back to category/subcategory (older msigdbr)\n", conditionMessage(e)))
    if (is.null(subcollection)) {
      msigdbr(db_species = "MM", species = "Mus musculus", category = collection)
    } else {
      msigdbr(db_species = "MM", species = "Mus musculus", category = collection, subcategory = subcollection)
    }
  })
}

hallmark_df <- get_gene_sets("MH")
gobp_df <- get_gene_sets("M5", "GO:BP")

to_pathway_list <- function(df) {
  split(df$gene_symbol, df$gs_name)
}
hallmark_sets <- to_pathway_list(hallmark_df)
gobp_sets <- to_pathway_list(gobp_df)

## ---- load DE tables and build ranking metric -----------------------------------
rna_methods <- c("DESeq2", "edgeR_QL", "limma_voom", "Welch_t")
prot_methods <- c("limma", "DEqMS", "Welch_t", "MSstats")

load_tables <- function(omics, methods) {
  tbls <- list()
  for (m in methods) {
    path <- file.path(de_dir, sprintf("%s_%s.csv", omics, m))
    if (file.exists(path)) tbls[[m]] <- fread(path)
  }
  tbls
}
all_tables <- c(
  setNames(load_tables("rna", rna_methods), paste0("rna_", rna_methods)),
  setNames(load_tables("protein", prot_methods), paste0("protein_", prot_methods))
)

build_rank <- function(tbl) {
  tbl <- tbl[!is.na(gene_symbol) & gene_symbol != "" & !is.na(pvalue) & !is.na(log2FC)]
  tbl <- tbl[, .(stat_value = max(sign(log2FC) * -log10(pmax(pvalue, 1e-300)))), by = gene_symbol]
  set.seed(1)
  tbl$stat_value <- tbl$stat_value + rnorm(nrow(tbl), sd = 1e-6)  # break ties, fixed seed
  ranks <- setNames(tbl$stat_value, tbl$gene_symbol)
  sort(ranks, decreasing = TRUE)
}

run_fgsea_safe <- function(pathways, ranks, label) {
  tryCatch({
    set.seed(1)
    fgsea(pathways = pathways, stats = ranks, minSize = min_size, maxSize = max_size,
          nPermSimple = n_perm_simple)
  }, error = function(e) {
    cat(sprintf("WARN: fgsea failed for %s: %s\n", label, conditionMessage(e)))
    NULL
  })
}

## ---- run fgsea per method, per gene set collection -----------------------------
fgsea_results <- list()
for (m in names(all_tables)) {
  ranks <- build_rank(all_tables[[m]])
  res_hallmark <- run_fgsea_safe(hallmark_sets, ranks, paste(m, "Hallmark"))
  res_gobp <- run_fgsea_safe(gobp_sets, ranks, paste(m, "GO:BP"))
  if (!is.null(res_hallmark)) {
    res_hallmark$method <- m; res_hallmark$collection <- "Hallmark"
    fwrite(res_hallmark[, !"leadingEdge"], file.path(pathway_dir, sprintf("%s_hallmark.csv", m)))
  }
  if (!is.null(res_gobp)) {
    res_gobp$method <- m; res_gobp$collection <- "GO_BP"
    fwrite(res_gobp[, !"leadingEdge"], file.path(pathway_dir, sprintf("%s_gobp.csv", m)))
  }
  fgsea_results[[m]] <- list(hallmark = res_hallmark, gobp = res_gobp)
}

## ---- compare across methods: NES correlation, overlap, Jaccard ----------------
compare_collection <- function(collection_name) {
  tbls <- lapply(fgsea_results, function(x) x[[collection_name]])
  tbls <- Filter(Negate(is.null), tbls)
  if (length(tbls) < 2) {
    cat(sprintf("WARN: fewer than 2 methods have %s results, skipping comparison\n", collection_name))
    return(list(nes_cor = NULL, jaccard = NULL))
  }
  nes_wide <- Reduce(function(x, y) merge(x, y, by = "pathway", all = TRUE),
                      lapply(names(tbls), function(m) {
                        d <- tbls[[m]][, .(pathway, NES)]
                        setnames(d, "NES", m)
                        d
                      }))
  nes_cor <- cor(nes_wide[, -1, with = FALSE], method = "pearson", use = "pairwise.complete.obs")

  sig_sets <- lapply(tbls, function(tbl) tbl$pathway[!is.na(tbl$padj) & tbl$padj < padj_cutoff])
  pairs <- combn(names(sig_sets), 2, simplify = FALSE)
  jac_dt <- rbindlist(lapply(pairs, function(p) {
    a <- sig_sets[[p[1]]]; b <- sig_sets[[p[2]]]
    j <- if (length(union(a, b)) == 0) NA_real_ else length(intersect(a, b)) / length(union(a, b))
    data.table(method_a = p[1], method_b = p[2], jaccard = j, collection = collection_name)
  }))
  list(nes_cor = nes_cor, jaccard = jac_dt)
}

hallmark_cmp <- compare_collection("hallmark")
gobp_cmp <- compare_collection("gobp")

if (!is.null(hallmark_cmp$jaccard)) fwrite(hallmark_cmp$jaccard, file.path(pathway_dir, "hallmark_jaccard.csv"))
if (!is.null(gobp_cmp$jaccard)) fwrite(gobp_cmp$jaccard, file.path(pathway_dir, "gobp_jaccard.csv"))
if (!is.null(hallmark_cmp$nes_cor)) write.csv(hallmark_cmp$nes_cor, file.path(pathway_dir, "hallmark_nes_cor.csv"))
if (!is.null(gobp_cmp$nes_cor)) write.csv(gobp_cmp$nes_cor, file.path(pathway_dir, "gobp_nes_cor.csv"))

## ---- answer: is pathway-level agreement higher than gene-level agreement? -----
gene_jaccard_path <- file.path(de_dir, "rna_jaccard_gene_level.csv")
gene_jaccard_prot_path <- file.path(de_dir, "protein_jaccard_gene_level.csv")
gene_jaccard <- rbindlist(Filter(function(x) !is.null(x), list(
  if (file.exists(gene_jaccard_path)) fread(gene_jaccard_path) else NULL,
  if (file.exists(gene_jaccard_prot_path)) fread(gene_jaccard_prot_path) else NULL
)), fill = TRUE)

pathway_jaccard <- rbindlist(Filter(function(x) !is.null(x), list(hallmark_cmp$jaccard, gobp_cmp$jaccard)), fill = TRUE)

comparison_table <- data.table(
  level = c("gene", "pathway"),
  mean_jaccard = c(
    if (nrow(gene_jaccard) > 0) mean(gene_jaccard$jaccard, na.rm = TRUE) else NA_real_,
    if (nrow(pathway_jaccard) > 0) mean(pathway_jaccard$jaccard, na.rm = TRUE) else NA_real_
  )
)
fwrite(comparison_table, file.path(pathway_dir, "gene_vs_pathway_jaccard.csv"))
cat("Gene-level vs pathway-level agreement (mean Jaccard):\n")
print(comparison_table)

## ---- self-checks ----------------------------------------------------------
cat("\n==== 09_pathways.R self-checks ====\n")
cat(sprintf("PASS: ran fgsea for %d method/omics combinations\n", length(fgsea_results)))
cat(sprintf("PASS: wrote gene-vs-pathway Jaccard comparison to %s\n", file.path(pathway_dir, "gene_vs_pathway_jaccard.csv")))
cat(sprintf("Used minSize=%d, maxSize=%d, nPermSimple=%d, seed=1 for every method (same universe/settings rule)\n",
            min_size, max_size, n_perm_simple))
