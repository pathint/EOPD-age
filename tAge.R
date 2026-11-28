# ============================================================
# tAge 本地年龄预测 — PPMI 外周血 RNA-seq
# ============================================================
# 输入:
#   PPMI_counts_valid.rds                   : raw counts (gene x sample)
#   PPMI_meta_valid.rds                     : 合并后的 meta
#   data/external/gencode.v29.gene_length.rds : gene_id | length | gene_type | gene_name
#
# 输出:
#   out/taco/tAge_results.rds               : tAge 预测结果
#   out/taco/tAge_results.csv
#   out/figs/tAge/                          : 可视化
# ============================================================

suppressPackageStartupMessages({
  library(tAge)
  library(data.table)
  library(ggplot2)
})

dir.create("out/taco",      recursive = TRUE, showWarnings = FALSE)
dir.create("out/figs/tAge", recursive = TRUE, showWarnings = FALSE)

set.seed(42)

# ============================================================
# (1) 设置 Python 环境
# ============================================================
cat(">>> Step 1: Setting Python environment...\n")

Sys.setenv(RETICULATE_PYTHON = "/home/data/software/python/3.12.9/sklearn/bin/python")


# ============================================================
# (2) 指定 tAge 模型文件路径
# ============================================================
cat(">>> Step 2: Setting tAge model paths...\n")

model_paths <- list(
  scaled_diff = "data/external/EN_Chronoage_Multispecies_Multitissue_scaleddiff.pkl",
  yugene_diff = "data/external/EN_Chronoage_Multispecies_Multitissue_yugenediff.pkl"
)


# ============================================================
# (3) 加载数据
# ============================================================
cat(">>> Step 3: Loading data...\n")

counts_raw <- readRDS("out/taco/PPMI_counts_valid.rds")
meta_raw   <- readRDS("out/taco/PPMI_meta_valid.rds")
gene_info  <- readRDS("data/external/gencode.v29.gene_length.rds")

#rownames(counts_raw) <- sub("\\..*$", "", rownames(counts_raw))

cat(sprintf("  Counts: %d genes x %d samples\n", nrow(counts_raw), ncol(counts_raw)))
cat(sprintf("  Meta:   %d rows\n", nrow(meta_raw)))

# Process Meta information
meta_eset   <- meta_raw

#table(meta_eset$PATNO == "POOL")
#table(meta_eset$EVENT_ID)

# 补充 COHORT_label
cohort_map <- c("1" = "PD", "2" = "C2", "3" = "SWEDD", "4" = "Prodromal")
meta_eset$COHORT_label <- cohort_map[as.character(meta_eset$COHORT)]

meta_eset[meta_eset$COHORT == 2 & meta_eset$subgroup == "Healthy Control", 
		  "COHORT_label"]  <- "HC"

meta_eset$Group <- meta_eset$COHORT_label   # PD/HC/SWEDD/Prodromal

# For model calculation, REF
meta_eset[meta_eset$COHORT_label == "HC" & 
		  meta_eset$age_at_visit <= 63 & 
		  meta_eset$age_at_visit >= 61,  "COHORT_label"]  <- "REF"

table(meta_eset$COHORT_label)

# For post-prediction analysis
# 1) 取每个 PATNO 的基线行（每人只留第一条 BL）
bl <- meta_eset[meta_eset$EVENT_ID == "BL", ]
bl <- bl[!duplicated(bl$PATNO), ]

# 2) 建立 PATNO -> 基线值 的查找向量
onset_bl <- setNames(bl$ageonset,     as.character(bl$PATNO))
age_bl   <- setNames(bl$age_at_visit, as.character(bl$PATNO))

# 3) 按行取对应病人的基线值（无 BL 行的病人会取到 NA，自动走默认规则）
ao <- onset_bl[as.character(meta_eset$PATNO)]
ab <- age_bl[as.character(meta_eset$PATNO)]

# 4) 生成 AgeGroup
meta_eset$AgeGroup <- ifelse(
  meta_eset$Group == "PD",
  ifelse(is.na(ao), 
		 NA_character_, 
		 ifelse(ao <= 50, "EOPD", "LOPD")),
  ifelse(meta_eset$Group == "HC",
         ifelse(!is.na(ab) & ab <= 50, "EC", "LC"),
         as.character(meta_eset$Group))
)

table(meta_eset$AgeGroup)

table(meta_eset[, c("COHORT", "Group")])
table(meta_eset[, c("subgroup", "Group")])
table(meta_eset[, c("AgeGroup", "Group")])
table(meta_eset[, c("AgeGroup", "subgroup")])

pd <- subset(meta_eset, Group == "PD")
pd_ao <- ao[meta_eset$Group == "PD"]
pd_ab <- ab[meta_eset$Group == "PD"]

table(is.na(pd_ao))
table(is.na(pd_ab))
table(is.na(pd_ab) & is.na(pd_ao))

# ============================================================
# (4) Ensembl ID 去版本号 + 去重 (不去除.改为去版本号直接用)
# ============================================================
cat(">>> Step 4: Removing Ensembl version & deduplicating...\n")

# 提取去版本号的 Ensembl ID
ensembl_raw     <- rownames(counts_raw)
ensembl_no_ver  <- sub("\\..*$", "", ensembl_raw)

# 统计去重情况
n_before <- length(ensembl_no_ver)
n_unique <- length(unique(ensembl_no_ver))
cat(sprintf("  Before: %d genes, After dedup: %d unique Ensembl IDs\n", n_before, n_unique))

# 按去版本号的 Ensembl ID 聚合: 相同 ID 的 counts 求和
counts_dedup <- aggregate(
  counts_raw,
  by = list(ensembl_id = ensembl_no_ver),
  FUN = sum
)
rownames(counts_dedup) <- counts_dedup$ensembl_id
counts_dedup$ensembl_id <- NULL
counts_dedup <- as.matrix(counts_dedup)

cat(sprintf("  Final: %d genes x %d samples\n", nrow(counts_dedup), ncol(counts_dedup)))


# ============================================================
# (5) 构建 ExpressionSet
# ============================================================
cat(">>> Step 5: Building ExpressionSet...\n")

counts_eset <- counts_dedup

pdf("out/figs/tAge/tage_expr_dist.pdf", width = 12, height = 8)

eset <- make_ExpressionSet(counts_eset, meta_eset)

# ============================================================
# (6) tAge 预处理
# ============================================================
cat(">>> Step 6: tAge preprocessing...\n")

tAge_eset <- tAge_preprocessing(
  eset,
  species                = "human",
  gene_mapping_type      = "Ensembl",
  control_group_column   = "COHORT_label",
  control_group_label    = "REF"
)

# ============================================================
# (7) 年龄预测
# ============================================================
cat(">>> Step 7: Predicting biological age with tAge...\n")

tAge_results <- predict_tAge(
  tAge_eset,
  model_paths = model_paths,
  species     = "human",
  mode        = "EN"
)

saveRDS(tAge_results, "out/taco/tAge_raw_results_all.rds")

tAge_results <- subset(tAge_results, Group %in% c("HC", "PD"))
saveRDS(tAge_results, "out/taco/tAge_raw_results.rds")

dev.off()

quit()


