#!/usr/bin/env Rscript
# ============================================================
# WGCNA v2: n=8000, power=5, 完整分析
# 功能富集 + 免疫关联 + 临床关联
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(WGCNA)
  library(edgeR)
  library(fgsea)
  library(msigdbr)
})

options(stringsAsFactors = FALSE)
allowWGCNAThreads()

PROCESSED_DIR <- here::here("data/processed/ppmi")
OUT_DIR <- here::here("mimoclaw_workspace/wgcna_results_v2/n8000_p5")
CIB_FILE <- here::here("data/processed/ppmi/mRNA/cibersort_ppmi.csv")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(OUT_DIR, "figures"), showWarnings = FALSE)

cat("=" |> rep(70) |> paste(collapse=""), "\n")
cat("WGCNA v2: n=8000 MAD, power=5, log2-CPM\n")
cat("=" |> rep(70) |> paste(collapse=""), "\n")

# ============================================================
# 1. 准备数据 (log2-CPM)
# ============================================================
cat("\n准备数据...\n")

mrna_dt <- fread(file.path(PROCESSED_DIR, "mRNA", "expression_matrix.csv"))
gene_ids <- mrna_dt$ensembl_id
mrna_mat <- as.matrix(mrna_dt[, -1])
rownames(mrna_mat) <- gene_ids

meta <- fread(file.path(PROCESSED_DIR, "mRNA", "sample_meta.csv"))
clinical <- fread(file.path(PROCESSED_DIR, "clinical", "clinical.csv"))
clinical[, PATNO := as.character(PATNO)]
gene_annot <- fread(file.path(PROCESSED_DIR, "mRNA", "gene_annotation.csv"))

# BL样本
bl_meta <- meta[EVENT_ID == "BL" & flag_pool == FALSE]
bl_meta[, PATNO := as.character(PATNO)]
bl_meta <- merge(bl_meta, clinical[, .(PATNO, EVENT_ID, group_onset, age_at_visit, age_onset, sex)],
                 by = c("PATNO", "EVENT_ID"), all.x = TRUE)
bl_meta <- bl_meta[!is.na(group_onset)]

common_samples <- intersect(bl_meta$sample_id, colnames(mrna_mat))
bl_expr <- mrna_mat[, common_samples]
bl_meta <- bl_meta[sample_id %in% common_samples]

# log2-CPM
dge <- DGEList(counts = bl_expr)
keep <- filterByExpr(dge, group = bl_meta$group_onset, min.count = 10, min.prop = 0.1)
dge <- dge[keep, , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge, method = "TMM")
cpm_mat <- cpm(dge, log = TRUE, prior.count = 2)
cat(sprintf("log2-CPM: %d 基因 × %d 样本\n", nrow(cpm_mat), ncol(cpm_mat)))

# MAD top 8000
gene_mad <- apply(cpm_mat, 1, mad)
n_keep <- min(8000, nrow(cpm_mat))
mad_cutoff <- sort(gene_mad, decreasing = TRUE)[n_keep]
cpm_sub <- cpm_mat[gene_mad >= mad_cutoff, ]
cat(sprintf("MAD top %d 基因\n", nrow(cpm_sub)))

# WGCNA输入
datExpr <- t(cpm_sub)
storage.mode(datExpr) <- "numeric"
bl_meta_ordered <- bl_meta[match(rownames(datExpr), sample_id)]

# 性状
traits <- data.frame(
  row.names = bl_meta_ordered$sample_id,
  PD = as.numeric(bl_meta_ordered$group_onset %in% c("EOPD", "LOPD")),
  EOPD = as.numeric(bl_meta_ordered$group_onset == "EOPD"),
  LOPD = as.numeric(bl_meta_ordered$group_onset == "LOPD"),
  EC   = as.numeric(bl_meta_ordered$group_onset == "EC"),
  LC   = as.numeric(bl_meta_ordered$group_onset == "LC"),
  age_at_visit = bl_meta_ordered$age_at_visit,
  sex = as.numeric(bl_meta_ordered$sex),
  age_onset = as.numeric(bl_meta_ordered$age_onset),
  stringsAsFactors = FALSE
)

cat(sprintf("样本: %d, 性状: %d\n", nrow(datExpr), ncol(traits)))
cat("\n分组:\n")
print(table(bl_meta_ordered$group_onset))

# ============================================================
# 2. WGCNA (power=5)
# ============================================================
cat("\n", "=" |> rep(70) |> paste(collapse=""), "\n")
cat("WGCNA: power=5\n")
cat("=" |> rep(70) |> paste(collapse=""), "\n")

softPower <- 5
cat(sprintf("Power: %d\n", softPower))

net <- blockwiseModules(
  datExpr, power = softPower,
  TOMType = "signed", minModuleSize = 30,
  reassignThreshold = 0, mergeCutHeight = 0.25,
  numericLabels = TRUE, pamRespectsDendro = FALSE,
  saveTOMs = FALSE, verbose = 3,
  maxBlockSize = nrow(datExpr) + 1000
)

moduleColors <- labels2colors(net$colors)
n_mod <- length(unique(moduleColors)) - 1
cat(sprintf("\n模块数: %d (不含grey)\n", n_mod))
cat("\n模块大小:\n")
print(table(moduleColors))

MEs <- net$MEs
moduleTraitCor <- cor(MEs, traits, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

# 显著关联
cat("\n显著关联 (|r|>0.1, p<0.05):\n")
for (mod in rownames(moduleTraitCor)) {
  for (tr in colnames(moduleTraitCor)) {
    r <- moduleTraitCor[mod, tr]; p <- moduleTraitPvalue[mod, tr]
    if (abs(r) > 0.1 & p < 0.05) cat(sprintf("  %s ~ %s: r=%.3f, p=%.2e\n", mod, tr, r, p))
  }
}

# 保存
gene_module <- data.frame(
  ensembl_id = colnames(datExpr), module = moduleColors
)
gene_module <- merge(gene_module, gene_annot[, .(ensembl_id, gene_name, gene_type)],
                     by = "ensembl_id", all.x = TRUE)
fwrite(gene_module, file.path(OUT_DIR, "gene_module_assignment.csv"))
fwrite(data.frame(module = rownames(moduleTraitCor), moduleTraitCor, check.names = FALSE),
       file.path(OUT_DIR, "module_trait_cor.csv"))
fwrite(data.frame(module = rownames(moduleTraitPvalue), moduleTraitPvalue, check.names = FALSE),
       file.path(OUT_DIR, "module_trait_pval.csv"))
save(datExpr, traits, bl_meta_ordered, MEs, net, moduleColors, softPower,
     moduleTraitCor, moduleTraitPvalue, gene_module,
     file = file.path(OUT_DIR, "wgcna.RData"))

