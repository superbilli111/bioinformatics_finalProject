# Report fixes

Generated 2026-12-17 18:14:09

## A. rna: Spearman of sign(log2FC) * -log10(p)

Matched on feature_id; 16880 features in all methods.

| method | DESeq2_with_strict_sig | DESeq2 | edgeR_QL_with_strict_sig | edgeR_QL | limma_voom_with_strict_sig | limma_voom | Welch_t_with_strict_sig | Welch_t |
|---|---|---|---|---|---|---|---|---|
| DESeq2_with_strict_sig | 1.000 | 1.000 | 0.998 | 0.998 | 0.975 | 0.975 | 0.971 | 0.971 |
| DESeq2 | 1.000 | 1.000 | 0.998 | 0.998 | 0.975 | 0.975 | 0.971 | 0.971 |
| edgeR_QL_with_strict_sig | 0.998 | 0.998 | 1.000 | 1.000 | 0.971 | 0.971 | 0.967 | 0.967 |
| edgeR_QL | 0.998 | 0.998 | 1.000 | 1.000 | 0.971 | 0.971 | 0.967 | 0.967 |
| limma_voom_with_strict_sig | 0.975 | 0.975 | 0.971 | 0.971 | 1.000 | 1.000 | 0.983 | 0.983 |
| limma_voom | 0.975 | 0.975 | 0.971 | 0.971 | 1.000 | 1.000 | 0.983 | 0.983 |
| Welch_t_with_strict_sig | 0.971 | 0.971 | 0.967 | 0.967 | 0.983 | 0.983 | 1.000 | 1.000 |
| Welch_t | 0.971 | 0.971 | 0.967 | 0.967 | 0.983 | 0.983 | 1.000 | 1.000 |

## A. protein: Spearman of sign(log2FC) * -log10(p)

Matched on gene_symbol; 4266 features in all methods.

| method | DEqMS_with_strict_sig | DEqMS | limma_with_strict_sig | limma | MSstats_with_strict_sig | MSstats | Welch_t_with_strict_sig | Welch_t |
|---|---|---|---|---|---|---|---|---|
| DEqMS_with_strict_sig | 1.000 | 1.000 | 0.998 | 0.998 | 0.919 | 0.919 | 0.982 | 0.982 |
| DEqMS | 1.000 | 1.000 | 0.998 | 0.998 | 0.919 | 0.919 | 0.982 | 0.982 |
| limma_with_strict_sig | 0.998 | 0.998 | 1.000 | 1.000 | 0.918 | 0.918 | 0.982 | 0.982 |
| limma | 0.998 | 0.998 | 1.000 | 1.000 | 0.918 | 0.918 | 0.982 | 0.982 |
| MSstats_with_strict_sig | 0.919 | 0.919 | 0.918 | 0.918 | 1.000 | 1.000 | 0.915 | 0.915 |
| MSstats | 0.919 | 0.919 | 0.918 | 0.918 | 1.000 | 1.000 | 0.915 | 0.915 |
| Welch_t_with_strict_sig | 0.982 | 0.982 | 0.982 | 0.982 | 0.915 | 0.915 | 1.000 | 1.000 |
| Welch_t | 0.982 | 0.982 | 0.982 | 0.982 | 0.915 | 0.915 | 1.000 | 1.000 |

## B. Protein overlap of significant sets, by feature_id vs gene_symbol

If the gene_symbol Jaccard for MSstats is much higher than the feature_id one, the saved table used mismatched IDs.

| matched_on | method_a | method_b | n_a | n_b | shared | jaccard |
|---|---|---|---|---|---|---|
| feature_id | DEqMS_with_strict_sig | DEqMS | 510 | 510 | 510 | 1.0000 |
| feature_id | DEqMS_with_strict_sig | limma_with_strict_sig | 510 | 434 | 417 | 0.7910 |
| feature_id | DEqMS_with_strict_sig | limma | 510 | 434 | 417 | 0.7910 |
| feature_id | DEqMS_with_strict_sig | MSstats_with_strict_sig | 510 | 143 |  10 | 0.0156 |
| feature_id | DEqMS_with_strict_sig | MSstats | 510 | 143 |  10 | 0.0156 |
| feature_id | DEqMS_with_strict_sig | Welch_t_with_strict_sig | 510 |   0 |   0 | 0.0000 |
| feature_id | DEqMS_with_strict_sig | Welch_t | 510 |   0 |   0 | 0.0000 |
| feature_id | DEqMS | limma_with_strict_sig | 510 | 434 | 417 | 0.7910 |
| feature_id | DEqMS | limma | 510 | 434 | 417 | 0.7910 |
| feature_id | DEqMS | MSstats_with_strict_sig | 510 | 143 |  10 | 0.0156 |
| feature_id | DEqMS | MSstats | 510 | 143 |  10 | 0.0156 |
| feature_id | DEqMS | Welch_t_with_strict_sig | 510 |   0 |   0 | 0.0000 |
| feature_id | DEqMS | Welch_t | 510 |   0 |   0 | 0.0000 |
| feature_id | limma_with_strict_sig | limma | 434 | 434 | 434 | 1.0000 |
| feature_id | limma_with_strict_sig | MSstats_with_strict_sig | 434 | 143 |   9 | 0.0158 |
| feature_id | limma_with_strict_sig | MSstats | 434 | 143 |   9 | 0.0158 |
| feature_id | limma_with_strict_sig | Welch_t_with_strict_sig | 434 |   0 |   0 | 0.0000 |
| feature_id | limma_with_strict_sig | Welch_t | 434 |   0 |   0 | 0.0000 |
| feature_id | limma | MSstats_with_strict_sig | 434 | 143 |   9 | 0.0158 |
| feature_id | limma | MSstats | 434 | 143 |   9 | 0.0158 |
| feature_id | limma | Welch_t_with_strict_sig | 434 |   0 |   0 | 0.0000 |
| feature_id | limma | Welch_t | 434 |   0 |   0 | 0.0000 |
| feature_id | MSstats_with_strict_sig | MSstats | 143 | 143 | 143 | 1.0000 |
| feature_id | MSstats_with_strict_sig | Welch_t_with_strict_sig | 143 |   0 |   0 | 0.0000 |
| feature_id | MSstats_with_strict_sig | Welch_t | 143 |   0 |   0 | 0.0000 |
| feature_id | MSstats | Welch_t_with_strict_sig | 143 |   0 |   0 | 0.0000 |
| feature_id | MSstats | Welch_t | 143 |   0 |   0 | 0.0000 |
| feature_id | Welch_t_with_strict_sig | Welch_t |   0 |   0 |   0 | NA |
| gene_symbol | DEqMS_with_strict_sig | DEqMS | 506 | 506 | 506 | 1.0000 |
| gene_symbol | DEqMS_with_strict_sig | limma_with_strict_sig | 506 | 431 | 414 | 0.7920 |
| gene_symbol | DEqMS_with_strict_sig | limma | 506 | 431 | 414 | 0.7920 |
| gene_symbol | DEqMS_with_strict_sig | MSstats_with_strict_sig | 506 |  22 |  10 | 0.0193 |
| gene_symbol | DEqMS_with_strict_sig | MSstats | 506 |  22 |  10 | 0.0193 |
| gene_symbol | DEqMS_with_strict_sig | Welch_t_with_strict_sig | 506 |   0 |   0 | 0.0000 |
| gene_symbol | DEqMS_with_strict_sig | Welch_t | 506 |   0 |   0 | 0.0000 |
| gene_symbol | DEqMS | limma_with_strict_sig | 506 | 431 | 414 | 0.7920 |
| gene_symbol | DEqMS | limma | 506 | 431 | 414 | 0.7920 |
| gene_symbol | DEqMS | MSstats_with_strict_sig | 506 |  22 |  10 | 0.0193 |
| gene_symbol | DEqMS | MSstats | 506 |  22 |  10 | 0.0193 |
| gene_symbol | DEqMS | Welch_t_with_strict_sig | 506 |   0 |   0 | 0.0000 |
| gene_symbol | DEqMS | Welch_t | 506 |   0 |   0 | 0.0000 |
| gene_symbol | limma_with_strict_sig | limma | 431 | 431 | 431 | 1.0000 |
| gene_symbol | limma_with_strict_sig | MSstats_with_strict_sig | 431 |  22 |   9 | 0.0203 |
| gene_symbol | limma_with_strict_sig | MSstats | 431 |  22 |   9 | 0.0203 |
| gene_symbol | limma_with_strict_sig | Welch_t_with_strict_sig | 431 |   0 |   0 | 0.0000 |
| gene_symbol | limma_with_strict_sig | Welch_t | 431 |   0 |   0 | 0.0000 |
| gene_symbol | limma | MSstats_with_strict_sig | 431 |  22 |   9 | 0.0203 |
| gene_symbol | limma | MSstats | 431 |  22 |   9 | 0.0203 |
| gene_symbol | limma | Welch_t_with_strict_sig | 431 |   0 |   0 | 0.0000 |
| gene_symbol | limma | Welch_t | 431 |   0 |   0 | 0.0000 |
| gene_symbol | MSstats_with_strict_sig | MSstats |  22 |  22 |  22 | 1.0000 |
| gene_symbol | MSstats_with_strict_sig | Welch_t_with_strict_sig |  22 |   0 |   0 | 0.0000 |
| gene_symbol | MSstats_with_strict_sig | Welch_t |  22 |   0 |   0 | 0.0000 |
| gene_symbol | MSstats | Welch_t_with_strict_sig |  22 |   0 |   0 | 0.0000 |
| gene_symbol | MSstats | Welch_t |  22 |   0 |   0 | 0.0000 |
| gene_symbol | Welch_t_with_strict_sig | Welch_t |   0 |   0 |   0 | NA |

## B2. Example feature_id values (limma vs MSstats)

| limma | MSstats |
|---|---|
| A1L314 | A0A0B4J1G0 |
| A2A432 | A0A0U1RPR8 |
| A2A5R2 | A1L314 |
| A2A7S8 | A2A432 |
| A2A863 | A2A5R2 |

Proteins tested by both limma and MSstats (by gene symbol): 4267

## C. Gene vs pathway Jaccard (within omics, methods with >= 1 significant gene)

| omics | pair | gene_jaccard | gobp_jaccard | hallmark_jaccard |
|---|---|---|---|---|
| rna | DESeq2_with_strict_sig vs DESeq2 | 1.0000 | NA | NA |
| rna | DESeq2_with_strict_sig vs edgeR_QL_with_strict_sig | 0.0153 | NA | NA |
| rna | DESeq2_with_strict_sig vs edgeR_QL | 0.0153 | NA | NA |
| rna | DESeq2 vs edgeR_QL_with_strict_sig | 0.0153 | NA | NA |
| rna | DESeq2 vs edgeR_QL | 0.0153 | 0.616 | 0.800 |
| rna | edgeR_QL_with_strict_sig vs edgeR_QL | 1.0000 | NA | NA |
| protein | DEqMS_with_strict_sig vs DEqMS | 1.0000 | NA | NA |
| protein | DEqMS_with_strict_sig vs limma_with_strict_sig | 0.7920 | NA | NA |
| protein | DEqMS_with_strict_sig vs limma | 0.7920 | NA | NA |
| protein | DEqMS_with_strict_sig vs MSstats_with_strict_sig | 0.0193 | NA | NA |
| protein | DEqMS_with_strict_sig vs MSstats | 0.0193 | NA | NA |
| protein | DEqMS vs limma_with_strict_sig | 0.7920 | NA | NA |
| protein | DEqMS vs limma | 0.7920 | 0.920 | 1.000 |
| protein | DEqMS vs MSstats_with_strict_sig | 0.0193 | NA | NA |
| protein | DEqMS vs MSstats | 0.0193 | 0.559 | 0.625 |
| protein | limma_with_strict_sig vs limma | 1.0000 | NA | NA |
| protein | limma_with_strict_sig vs MSstats_with_strict_sig | 0.0203 | NA | NA |
| protein | limma_with_strict_sig vs MSstats | 0.0203 | NA | NA |
| protein | limma vs MSstats_with_strict_sig | 0.0203 | NA | NA |
| protein | limma vs MSstats | 0.0203 | 0.548 | 0.625 |
| protein | MSstats_with_strict_sig vs MSstats | 1.0000 | NA | NA |

## C2. Mean Jaccard over the same pairs

| level | mean_jaccard |
|---|---|
| gene | 0.399 |
| gobp_jaccard | 0.661 |
| hallmark_jaccard | 0.762 |

## D. PXD000279 by normalization version

Human proteins should have median log2FC near 0. E. coli should be near log2(3) = 1.58 in absolute value.

| normalization | method | n_called | tp | fp | sensitivity | precision | observed_fdr | auc | median_log2FC_human | median_log2FC_ecoli |
|---|---|---|---|---|---|---|---|---|---|---|
| no_centering | limma | 3160 | 1400 | 1770 | 0.892 | 0.441 | 0.5590 | 0.847 | -0.5090 | 1.22 |
| no_centering | DEqMS | 3150 | 1390 | 1760 | 0.888 | 0.441 | 0.5590 | 0.816 | -0.5090 | 1.22 |
| no_centering | Welch_t | 1940 | 1040 |  909 | 0.662 | 0.533 | 0.4670 | 0.768 | -0.5090 | 1.22 |
| median_all | limma | 3290 | 1360 | 1930 | 0.872 | 0.414 | 0.5860 | 0.812 | -0.5720 | 1.16 |
| median_all | DEqMS | 3240 | 1360 | 1880 | 0.871 | 0.421 | 0.5790 | 0.782 | -0.5720 | 1.16 |
| median_all | Welch_t | 1900 |  973 |  926 | 0.622 | 0.512 | 0.4880 | 0.739 | -0.5720 | 1.16 |
| median_human_only | limma | 1730 | 1460 |  274 | 0.930 | 0.842 | 0.1580 | 0.978 | -0.0616 | 1.67 |
| median_human_only | DEqMS | 1780 | 1470 |  309 | 0.939 | 0.826 | 0.1740 | 0.979 | -0.0616 | 1.67 |
| median_human_only | Welch_t | 1210 | 1090 |  113 | 0.699 | 0.906 | 0.0937 | 0.950 | -0.0616 | 1.67 |

## E1. Schurch strict reference sizes

| set | n |
|---|---|
| tested after filter | 6130 |
| true DE (padj<0.05 & |LFC|>=1, both) |  451 |
| true null (padj>0.5, both) |  388 |
| excluded (in between) | 5290 |

## E2. Schurch benchmark, strict reference (mean over subsamples)

FDR = calls that are true nulls / (true DE + true null calls). Calls in the excluded band are not scored.

| method | n_per_group | reps | n_called_mean | sensitivity_mean | sensitivity_sd | precision_mean | observed_fdr_mean | observed_fdr_sd | auc_mean | auc_sd |
|---|---|---|---|---|---|---|---|---|---|---|
| DESeq2 |  3 | 10 | 1830 | 0.924 | 0.01580 | 0.967 | 0.03310 | 0.0494 | 0.990 | 1.12e-02 |
| edgeR_QL |  3 | 10 | 1720 | 0.925 | 0.02350 | 0.968 | 0.03220 | 0.0517 | 0.991 | 1.17e-02 |
| limma_voom |  3 | 10 | 1710 | 0.916 | 0.02450 | 0.968 | 0.03220 | 0.0515 | 0.990 | 1.28e-02 |
| Welch_t |  3 | 10 |  363 | 0.388 | 0.11100 | 0.993 | 0.00661 | 0.0103 | 0.973 | 2.30e-02 |
| DESeq2 |  5 | 10 | 2590 | 0.969 | 0.01180 | 0.966 | 0.03420 | 0.0592 | 0.997 | 3.05e-03 |
| edgeR_QL |  5 | 10 | 2430 | 0.965 | 0.01740 | 0.971 | 0.02900 | 0.0572 | 0.998 | 2.64e-03 |
| limma_voom |  5 | 10 | 2420 | 0.957 | 0.02130 | 0.969 | 0.03070 | 0.0587 | 0.997 | 3.21e-03 |
| Welch_t |  5 | 10 | 1960 | 0.888 | 0.06370 | 0.980 | 0.01960 | 0.0386 | 0.995 | 4.79e-03 |
| DESeq2 | 10 | 10 | 3720 | 0.987 | 0.00444 | 0.984 | 0.01620 | 0.0196 | 1.000 | 8.41e-05 |
| edgeR_QL | 10 | 10 | 3670 | 0.987 | 0.00444 | 0.985 | 0.01540 | 0.0188 | 1.000 | 8.83e-05 |
| limma_voom | 10 | 10 | 3680 | 0.987 | 0.00506 | 0.982 | 0.01810 | 0.0215 | 1.000 | 3.51e-04 |
| Welch_t | 10 | 10 | 3570 | 0.986 | 0.00468 | 0.987 | 0.01290 | 0.0151 | 1.000 | 3.15e-04 |

