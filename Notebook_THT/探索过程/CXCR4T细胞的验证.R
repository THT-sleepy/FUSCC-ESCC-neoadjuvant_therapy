### 这个脚本主要是在bulk-RNASeq数据集里面去验证CXCR4+T细胞
### 需要的参考集已经在"CXCR4Tcell的验证.ipynb"脚本里弄好了

### 目录
### 1 帕博队列治疗前数据-验证亚群比例
### 2 帕博队列治疗后数据-验证特征基因

#-------------------------------------------------------------------------------
##  1 帕博队列治疗前数据
#-------------------------------------------------------------------------------
setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

### loading pkgs and files
library(data.table)
library(dplyr)
library(readr)
library(stringr)
library(tibble)
library(immunedeconv)
library(CIBERSORT)

base_dir <- paste0(
  "/home/data/t190513/",
  "FUSCC-ESCC-neoadjuvant_thrapy"
)

cibersort_input_dir <- file.path(
  base_dir,
  "output/CXCR4_CD8_CIBERSORTx/input"
)

cibersort_output_dir <- file.path(
  base_dir,
  "output/CXCR4_CD8_CIBERSORTx/results"
)

dir.create(
  cibersort_input_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  cibersort_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

bulk_fpkm_path <- file.path(
  base_dir,
  "input/pabo_data/",
  "pretreatment_bulk_FPKM_54273genes_89samples.tsv"
)

bulk_raw_path <- file.path(
  base_dir,
  "input/pabo_data/",
  "pretreatment_bulk_raw_counts_54273genes_89samples.tsv"
)

metadata_path <- file.path(
  base_dir,
  "input/pabo_data/",
  "pretreatment_bulk_sample_metadata_89samples.tsv"
)

refsample_path <- file.path(
  cibersort_input_dir,
  "CXCR4_CD8_CIBERSORTx_refsample.txt"
)

phenoclasses_path <- file.path(
  cibersort_input_dir,
  "CXCR4_CD8_CIBERSORTx_phenoclasses.txt"
)

file.exists(c(
  bulk_fpkm_path,
  bulk_raw_path,
  metadata_path,
  refsample_path,
  phenoclasses_path
))

### 1-1 准备bulk mixture
####读取数据
bulk_fpkm <- fread(
  bulk_fpkm_path,
  data.table = FALSE,
  check.names = FALSE
)

metadata <- fread(
  metadata_path,
  data.table = FALSE,
  check.names = FALSE
)

dim(bulk_fpkm)
dim(metadata)

head(bulk_fpkm[, 1:5])
head(metadata)

colnames(metadata)
cat(
  "FPKM samples:",
  ncol(bulk_fpkm) - 1,
  "\n"
)

cat(
  "Metadata rows:",
  nrow(metadata),
  "\n"
)
#### 清理FPKM矩阵
colnames(bulk_fpkm)[1] <- "GeneSymbol"

bulk_fpkm$GeneSymbol <- trimws(
  as.character(bulk_fpkm$GeneSymbol)
)

bulk_fpkm <- bulk_fpkm %>%
  filter(
    !is.na(GeneSymbol),
    GeneSymbol != ""
  )
bulk_sample_columns <- setdiff(
  colnames(bulk_fpkm),
  "GeneSymbol"
)

bulk_fpkm[bulk_sample_columns] <- lapply(
  bulk_fpkm[bulk_sample_columns],
  function(x) {
    x <- as.numeric(x)
    x[is.na(x)] <- 0
    x
  }
)
minimum_fpkm <- min(
  as.matrix(
    bulk_fpkm[, bulk_sample_columns, drop = FALSE]
  ),
  na.rm = TRUE
)

cat("Minimum FPKM:", minimum_fpkm, "\n")

if (minimum_fpkm < 0) {
  stop("FPKM矩阵中存在负值，不能直接用于CIBERSORTx。")
}

### 根据metadata筛选样本
parse_boolean <- function(x) {
  
  x <- tolower(
    trimws(
      as.character(x)
    )
  )
  
  result <- rep(
    NA,
    length(x)
  )
  
  result[
    x %in% c(
      "true", "t", "1", "yes", "y"
    )
  ] <- TRUE
  
  result[
    x %in% c(
      "false", "f", "0", "no", "n"
    )
  ] <- FALSE
  
  result
}

metadata$sample_id <- trimws(
  as.character(metadata$sample_id)
)

metadata$is_qc_excluded_parsed <- parse_boolean(
  metadata$is_qc_excluded
)

metadata$usable_for_pretreat_model_parsed <- parse_boolean(
  metadata$usable_for_pretreat_model
)

metadata$is_qc_excluded_parsed[
  is.na(metadata$is_qc_excluded_parsed)
] <- FALSE

table(
  metadata$usable_for_pretreat_model,
  useNA = "always"
)

table(
  metadata$is_qc_excluded,
  useNA = "always"
)

metadata_use <- metadata %>%
  filter(
    !is_qc_excluded_parsed,
    usable_for_pretreat_model_parsed %in% TRUE
  )
metadata_use <- metadata_use %>%
  filter(
    response_R_NR_canonical %in% c(
      "R",
      "NR"
    )
  )
cat(
  "Samples retained:",
  nrow(metadata_use),
  "\n"
)

table(
  metadata_use$response_R_NR_canonical,
  useNA = "always"
)

duplicated_metadata_samples <- metadata_use %>%
  count(sample_id) %>%
  filter(n > 1)

duplicated_metadata_samples

stopifnot(
  !anyDuplicated(metadata_use$sample_id)
)

### 匹配metadata和FPKM样本
bulk_samples <- setdiff(
  colnames(bulk_fpkm),
  "GeneSymbol"
)

metadata_samples <- metadata_use$sample_id

matched_samples <- metadata_samples[
  metadata_samples %in% bulk_samples
]

matched_samples <- unique(
  matched_samples
)

cat(
  "Bulk samples:",
  length(bulk_samples),
  "\n"
)

cat(
  "Usable metadata samples:",
  length(metadata_samples),
  "\n"
)

cat(
  "Matched samples:",
  length(matched_samples),
  "\n"
)

metadata_not_in_bulk <- setdiff(
  metadata_samples,
  bulk_samples
)

bulk_not_selected <- setdiff(
  bulk_samples,
  metadata_samples
)

cat("\nMetadata samples not found in FPKM:\n")
print(metadata_not_in_bulk)

cat("\nBulk samples not retained by metadata:\n")
print(bulk_not_selected)

if (length(matched_samples) == 0) {
  stop(
    "metadata的sample_id与bulk FPKM列名没有匹配。"
  )
}

### 导出CIBERSORTx mixture
bulk_mixture <- bulk_fpkm %>%
  select(
    GeneSymbol,
    all_of(matched_samples)
  )

summary(
  as.numeric(
    as.matrix(
      bulk_mixture[, -1, drop = FALSE]
    )
  )
)

mixture_path <- file.path(
  cibersort_input_dir,
  "pretreatment_bulk_FPKM_CIBERSORTx_mixture.txt"
)

fwrite(
  bulk_mixture,
  file = mixture_path,
  sep = "\t",
  quote = FALSE,
  na = "0"
)

cat(
  "Mixture saved to:\n",
  mixture_path,
  "\n"
)

####保存匹配后的metadata
metadata_use_matched <- metadata_use %>%
  filter(sample_id %in% matched_samples) %>%
  mutate(
    sample_id = factor(
      sample_id,
      levels = matched_samples
    )
  ) %>%
  arrange(sample_id) %>%
  mutate(
    sample_id = as.character(sample_id)
  )

metadata_matched_path <- file.path(
  cibersort_input_dir,
  "pretreatment_bulk_CIBERSORTx_metadata.tsv"
)

fwrite(
  metadata_use_matched,
  file = metadata_matched_path,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

#### 确认三个重要输入
cibersort_input_files <- c(
  refsample_path,
  phenoclasses_path,
  mixture_path
)

data.frame(
  file = cibersort_input_files,
  exists = file.exists(cibersort_input_files),
  size_MB = round(
    file.info(cibersort_input_files)$size /
      1024^2,
    2
  )
)

#### 使用CIBERSORT这个R包
###需要先用refsample+phenoclasses合成sig_matrix

#### 设置路径
output_dir <- file.path(
  base_dir,
  "output/CXCR4_CD8_CIBERSORT_R"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

refsample_path <- file.path(
  input_dir,
  "CXCR4_CD8_CIBERSORTx_refsample.txt"
)

phenoclasses_path <- file.path(
  input_dir,
  "CXCR4_CD8_CIBERSORTx_phenoclasses.txt"
)

bulk_fpkm_path <- file.path(
  base_dir,
  "input/pabo_data",
  "pretreatment_bulk_FPKM_54273genes_89samples.tsv"
)

metadata_path <- file.path(
  base_dir,
  "input/pabo_data",
  "pretreatment_bulk_sample_metadata_89samples.tsv"
)

file.exists(c(
  refsample_path,
  phenoclasses_path,
  bulk_fpkm_path,
  metadata_path
))

#### 读取单细胞reference和phenotype
refsample <- fread(
  refsample_path,
  data.table = FALSE,
  check.names = FALSE
)

phenoclasses <- fread(
  phenoclasses_path,
  data.table = FALSE,
  check.names = FALSE
)

dim(refsample)
dim(phenoclasses)

head(refsample[, 1:min(5, ncol(refsample))])
head(phenoclasses[, 1:min(5, ncol(phenoclasses))])

colnames(refsample)[1] <- "GeneSymbol"
colnames(phenoclasses)[1] <- "CellType"

reference_cells <- colnames(refsample)[-1]
phenotype_cells <- colnames(phenoclasses)[-1]

cat("Reference cells:", length(reference_cells), "\n")
cat("Phenotype cells:", length(phenotype_cells), "\n")

missing_in_pheno <- setdiff(
  reference_cells,
  phenotype_cells
)

missing_in_ref <- setdiff(
  phenotype_cells,
  reference_cells
)

print(missing_in_pheno)
print(missing_in_ref)

if (length(missing_in_pheno) > 0) {
  stop("部分reference细胞没有对应的phenotype标签。")
}

phenoclasses <- phenoclasses[
  ,
  c("CellType", reference_cells),
  drop = FALSE
]

#### 恢复每个单细胞的类型标签
pheno_matrix <- as.matrix(
  phenoclasses[, -1, drop = FALSE]
)

storage.mode(pheno_matrix) <- "numeric"

rownames(pheno_matrix) <- phenoclasses$CellType

table(colSums(pheno_matrix))

if (any(colSums(pheno_matrix) != 1)) {
  stop("phenoclasses中有细胞未分配或被分配到多个类型。")
}

cell_labels <- rownames(pheno_matrix)[
  max.col(
    t(pheno_matrix),
    ties.method = "first"
  )
]

names(cell_labels) <- colnames(pheno_matrix)

table(cell_labels)

#### 读取单细胞原始counts
gene_symbols <- trimws(
  as.character(refsample$GeneSymbol)
)

reference_counts <- as.matrix(
  refsample[, -1, drop = FALSE]
)

storage.mode(reference_counts) <- "numeric"

rownames(reference_counts) <- gene_symbols

stopifnot(
  identical(
    colnames(reference_counts),
    names(cell_labels)
  )
)

if (any(!is.finite(reference_counts))) {
  stop("参考counts中存在NA、NaN或Inf。")
}

if (any(reference_counts < 0)) {
  stop("参考counts中存在负值。")
}

cat(
  "Duplicated genes:",
  anyDuplicated(rownames(reference_counts)),
  "\n"
)

#### 对单细胞counts进行CP10K标准化
library_sizes <- colSums(reference_counts)

summary(library_sizes)

keep_cells <- library_sizes > 0

reference_counts <- reference_counts[
  ,
  keep_cells,
  drop = FALSE
]

cell_labels <- cell_labels[
  keep_cells
]

library_sizes <- library_sizes[
  keep_cells
]

reference_cp10k <- sweep(
  reference_counts,
  MARGIN = 2,
  STATS = library_sizes,
  FUN = "/"
) * 10000
summary(colSums(reference_cp10k))

#### 计算每种细胞类型的平均表达
preferred_celltype_order <- c(
  "CD8_CXCR4",
  "Other_CD8",
  "Other_T_ILC",
  "B_cell",
  "Myeloid",
  "Fibrocyte",
  "Endothelial",
  "Epithelial"
)

celltype_order <- preferred_celltype_order[
  preferred_celltype_order %in% unique(cell_labels)
]

print(celltype_order)

unexpected_labels <- setdiff(
  unique(cell_labels),
  preferred_celltype_order
)

print(unexpected_labels)

label_factor <- factor(
  cell_labels,
  levels = celltype_order
)

design_matrix <- model.matrix(
  ~ 0 + label_factor
)

colnames(design_matrix) <- celltype_order

cell_numbers <- colSums(design_matrix)

print(cell_numbers)

reference_mean <- reference_cp10k %*% design_matrix

reference_mean <- sweep(
  reference_mean,
  MARGIN = 2,
  STATS = cell_numbers,
  FUN = "/"
)

dim(reference_mean)

reference_mean[
  1:5,
  ,
  drop = FALSE
]

#### 为每种细胞类型筛选signature基因
log_reference_mean <- log2(
  reference_mean + 1
)

markers_per_type <- 100
minimum_mean_cp10k <- 0.5
minimum_log2_difference <- 0.25

selected_markers <- list()

for (celltype in celltype_order) {
  
  other_celltypes <- setdiff(
    celltype_order,
    celltype
  )
  
  target_expression <- log_reference_mean[
    ,
    celltype
  ]
  
  if (length(other_celltypes) == 1) {
    
    maximum_other_expression <- log_reference_mean[
      ,
      other_celltypes
    ]
    
  } else {
    
    maximum_other_expression <- apply(
      log_reference_mean[
        ,
        other_celltypes,
        drop = FALSE
      ],
      1,
      max
    )
  }
  
  specificity_score <- (
    target_expression -
      maximum_other_expression
  )
  
  marker_table <- data.frame(
    GeneSymbol = rownames(reference_mean),
    celltype = celltype,
    mean_cp10k = reference_mean[, celltype],
    specificity_score = specificity_score,
    stringsAsFactors = FALSE
  ) %>%
    filter(
      is.finite(mean_cp10k),
      is.finite(specificity_score),
      mean_cp10k >= minimum_mean_cp10k,
      specificity_score >= minimum_log2_difference
    ) %>%
    arrange(
      desc(specificity_score),
      desc(mean_cp10k)
    ) %>%
    slice_head(
      n = markers_per_type
    )
  
  selected_markers[[celltype]] <- marker_table
  
  cat(
    celltype,
    ":",
    nrow(marker_table),
    "markers\n"
  )
}

marker_table_all <- bind_rows(
  selected_markers
)

signature_genes <- unique(
  marker_table_all$GeneSymbol
)

cat(
  "Total signature genes:",
  length(signature_genes),
  "\n"
)

#### 生成CIBERSORT需要的signature matrix
signature_matrix <- reference_mean[
  signature_genes,
  celltype_order,
  drop = FALSE
]

keep_signature_gene <- (
  rowSums(signature_matrix) > 0 &
    apply(
      signature_matrix,
      1,
      function(x) all(is.finite(x))
    )
)

signature_matrix <- signature_matrix[
  keep_signature_gene,
  ,
  drop = FALSE
]

signature_output <- data.frame(
  GeneSymbol = rownames(signature_matrix),
  signature_matrix,
  check.names = FALSE
)

dim(signature_output)

head(signature_output)

signature_matrix_path <- file.path(
  output_dir,
  "CXCR4_CD8_custom_signature_matrix.txt"
)

fwrite(
  signature_output,
  signature_matrix_path,
  sep = "\t",
  quote = FALSE,
  na = "0"
)

cat(
  "Signature matrix saved to:\n",
  signature_matrix_path,
  "\n"
)

#### 准备mixture文件
bulk_fpkm <- fread(
  bulk_fpkm_path,
  data.table = FALSE,
  check.names = FALSE
)

colnames(bulk_fpkm)[1] <- "GeneSymbol"

bulk_fpkm$GeneSymbol <- trimws(
  as.character(bulk_fpkm$GeneSymbol)
)

bulk_fpkm <- bulk_fpkm %>%
  filter(
    !is.na(GeneSymbol),
    GeneSymbol != ""
  )

bulk_sample_columns <- setdiff(
  colnames(bulk_fpkm),
  "GeneSymbol"
)

bulk_fpkm[bulk_sample_columns] <- lapply(
  bulk_fpkm[bulk_sample_columns],
  function(x) {
    
    x <- as.numeric(x)
    
    if (any(!is.finite(x))) {
      warning(
        "发现NA、NaN或Inf，已替换为0。"
      )
    }
    
    x[!is.finite(x)] <- 0
    x
  }
)

if (
  any(
    as.matrix(
      bulk_fpkm[
        ,
        bulk_sample_columns,
        drop = FALSE
      ]
    ) < 0
  )
) {
  stop("bulk FPKM中存在负值。")
}

bulk_fpkm <- bulk_fpkm %>%
  group_by(GeneSymbol) %>%
  summarise(
    across(
      all_of(bulk_sample_columns),
      ~ sum(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

#### 根据metadata筛选可用样本
metadata <- fread(
  metadata_path,
  data.table = FALSE,
  check.names = FALSE
)

metadata$sample_id <- trimws(
  as.character(metadata$sample_id)
)

parse_boolean <- function(x) {
  
  x <- tolower(
    trimws(
      as.character(x)
    )
  )
  
  result <- rep(
    NA,
    length(x)
  )
  
  result[
    x %in% c(
      "true", "t", "1", "yes", "y"
    )
  ] <- TRUE
  
  result[
    x %in% c(
      "false", "f", "0", "no", "n"
    )
  ] <- FALSE
  
  result
}

metadata$is_qc_excluded_parsed <- parse_boolean(
  metadata$is_qc_excluded
)

metadata$usable_for_pretreat_model_parsed <- parse_boolean(
  metadata$usable_for_pretreat_model
)

metadata$is_qc_excluded_parsed[
  is.na(metadata$is_qc_excluded_parsed)
] <- FALSE

metadata_use <- metadata %>%
  filter(
    !is_qc_excluded_parsed,
    usable_for_pretreat_model_parsed %in% TRUE,
    response_R_NR_canonical %in% c("R", "NR")
  )

if (anyDuplicated(metadata_use$sample_id)) {
  stop("筛选后的metadata中存在重复sample_id。")
}

matched_samples <- metadata_use$sample_id[
  metadata_use$sample_id %in%
    colnames(bulk_fpkm)
]

matched_samples <- unique(
  matched_samples
)

cat(
  "Matched samples:",
  length(matched_samples),
  "\n"
)

setdiff(
  metadata_use$sample_id,
  colnames(bulk_fpkm)
)

bulk_mixture <- bulk_fpkm %>%
  select(
    GeneSymbol,
    all_of(matched_samples)
  )

shared_signature_genes <- intersect(
  signature_output$GeneSymbol,
  bulk_mixture$GeneSymbol
)

cat(
  "Signature genes:",
  nrow(signature_output),
  "\n"
)

cat(
  "Shared genes:",
  length(shared_signature_genes),
  "\n"
)

cat(
  "Matching rate:",
  round(
    length(shared_signature_genes) /
      nrow(signature_output) *
      100,
    2
  ),
  "%\n"
)

shared_signature_genes <- signature_output$GeneSymbol[
  signature_output$GeneSymbol %in%
    shared_signature_genes
]

bulk_mixture <- bulk_mixture[
  match(
    shared_signature_genes,
    bulk_mixture$GeneSymbol
  ),
  ,
  drop = FALSE
]

signature_output_use <- signature_output[
  match(
    shared_signature_genes,
    signature_output$GeneSymbol
  ),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    signature_output_use$GeneSymbol,
    bulk_mixture$GeneSymbol
  )
)

signature_matrix_use_path <- file.path(
  output_dir,
  "CXCR4_CD8_custom_signature_matrix_matched.txt"
)

fwrite(
  signature_output_use,
  signature_matrix_use_path,
  sep = "\t",
  quote = FALSE,
  na = "0"
)

mixture_use_path <- file.path(
  output_dir,
  "pretreatment_bulk_FPKM_mixture_matched.txt"
)

fwrite(
  bulk_mixture,
  mixture_use_path,
  sep = "\t",
  quote = FALSE,
  na = "0"
)

#### 运行CIBERSORT
args(CIBERSORT::cibersort)

set.seed(123)

results <- CIBERSORT::cibersort(
  signature_matrix_use_path,
  mixture_use_path
)

#### 绘制箱线图
#### 整理结果并合并metadata
library(data.table)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(scales)

metadata_path <- paste0(
  "/home/data/t190513/",
  "FUSCC-ESCC-neoadjuvant_thrapy/",
  "input/pabo_data/",
  "pretreatment_bulk_sample_metadata_89samples.tsv"
)

output_dir <- paste0(
  "/home/data/t190513/",
  "FUSCC-ESCC-neoadjuvant_thrapy/",
  "output/CXCR4_CD8_CIBERSORT_R"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

fraction_table <- as.data.frame(
  results,
  check.names = FALSE
)

fraction_table$sample_id <- rownames(
  fraction_table
)

rownames(fraction_table) <- NULL

cd45_celltypes <- c(
  "CD8_CXCR4",
  "Other_CD8",
  "Other_T_ILC",
  "B_cell",
  "Myeloid"
)

required_result_columns <- c(
  cd45_celltypes,
  "P-value",
  "Correlation",
  "RMSE"
)

missing_columns <- setdiff(
  required_result_columns,
  colnames(fraction_table)
)

if (length(missing_columns) > 0) {
  stop(
    "results中缺少以下列：",
    paste(missing_columns, collapse = ", ")
  )
}

metadata <- fread(
  metadata_path,
  data.table = FALSE,
  check.names = FALSE
)

metadata$sample_id <- trimws(
  as.character(metadata$sample_id)
)

fraction_table$sample_id <- trimws(
  as.character(fraction_table$sample_id)
)

duplicated_metadata <- metadata %>%
  count(sample_id) %>%
  filter(n > 1)

print(duplicated_metadata)

if (nrow(duplicated_metadata) > 0) {
  stop("metadata中存在重复sample_id，请先确认。")
}

fraction_metadata <- fraction_table %>%
  left_join(
    metadata,
    by = "sample_id"
  )

unmatched_samples <- fraction_metadata %>%
  filter(is.na(response_R_NR_canonical)) %>%
  pull(sample_id)

print(unmatched_samples)

#### 计算CD8_CXCR4占CD45+的比例
fraction_metadata <- fraction_metadata %>%
  mutate(
    CD45_fraction =
      CD8_CXCR4 +
      Other_CD8 +
      Other_T_ILC +
      B_cell +
      Myeloid,
    
    CD8_CXCR4_within_CD45 = if_else(
      CD45_fraction > 0,
      CD8_CXCR4 / CD45_fraction,
      NA_real_
    ),
    
    CD8_CXCR4_within_CD45_percent =
      CD8_CXCR4_within_CD45 * 100
  )

plot_data <- fraction_metadata %>%
  filter(
    response_R_NR_canonical %in% c("R", "NR"),
    is.finite(CD8_CXCR4_within_CD45_percent)
  ) %>%
  mutate(
    response_R_NR_canonical = factor(
      response_R_NR_canonical,
      levels = c("R", "NR")
    )
  )

table(
  plot_data$response_R_NR_canonical
)

summary(
  plot_data$CD8_CXCR4_within_CD45_percent
)
wilcox_result <- wilcox.test(
  CD8_CXCR4_within_CD45_percent ~
    response_R_NR_canonical,
  data = plot_data,
  exact = FALSE
)

wilcox_result

p_value <- wilcox_result$p.value

p_label <- if (p_value < 0.001) {
  format(
    p_value,
    scientific = TRUE,
    digits = 2
  )
} else {
  sprintf("%.3f", p_value)
}

p_label <- paste0(
  "Wilcoxon p = ",
  p_label
)

print(p_label)

#### 绘制箱线图并标注P值
p <- ggplot(
  plot_data,
  aes(
    x = response_R_NR_canonical,
    y = CD8_CXCR4_within_CD45_percent,
    fill = response_R_NR_canonical
  )
) +
  geom_boxplot(
    width = 0.58,
    linewidth = 0.7,
    outlier.shape = NA,
    alpha = 0.85
  ) +
  geom_jitter(
    aes(
      color = response_R_NR_canonical
    ),
    width = 0.12,
    height = 0,
    size = 2.2,
    alpha = 0.8,
    show.legend = FALSE
  ) +
  stat_compare_means(
    comparisons = list(
      c("R", "NR")
    ),
    method = "wilcox.test",
    method.args = list(
      exact = FALSE
    ),
    label = "p.format",
    tip.length = 0.02,
    size = 5
  ) +
  scale_fill_manual(
    values = c(
      "R" = "#4C78A8",
      "NR" = "#E45756"
    )
  ) +
  scale_color_manual(
    values = c(
      "R" = "#2F5D8A",
      "NR" = "#B83A3A"
    )
  ) +
  scale_y_continuous(
    labels = function(x) {
      paste0(x, "%")
    },
    expand = expansion(
      mult = c(0.05, 0.18)
    )
  ) +
  labs(
    x = NULL,
    y = expression(
      CD8_CXCR4 / CD45^"+" ~ "cells (%)"
    ),
    title = "CD8 CXCR4+ T-cell fraction within CD45+ cells"
  ) +
  theme_classic(
    base_size = 13
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      color = "black",
      size = 12
    ),
    axis.text.y = element_text(
      color = "black"
    ),
    axis.title.y = element_text(
      margin = margin(r = 10)
    ),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

p

ggsave(
  filename = file.path(
    output_dir,
    "CD8_CXCR4_within_CD45_R_vs_NR_boxplot.pdf"
  ),
  plot = p,
  width = 5,
  height = 5.5
)

#-------------------------------------------------------------------------------
## 2 帕博队列治疗后数据-验证特征基因
#-------------------------------------------------------------------------------
library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(readr)

seurat_path <- paste0(
  "/home/data/t190513/YJT/data/fuscc_escc_singlecell/",
  "ESCC_scRNA_current38_20260720.rds"
)

clinical_path <- paste0(
  "/home/data/t190513/FUSCC-ESCC-neoadjuvant_thrapy/",
  "input/pabo_clin.csv"
)

output_dir <- paste0(
  "/home/data/t190513/FUSCC-ESCC-neoadjuvant_thrapy/output/ESCC_posttreatment_CD8_expression/"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

escc_obj <- readRDS(seurat_path)

class(escc_obj)
dim(escc_obj)

colnames(escc_obj@meta.data)

head(
  escc_obj@meta.data[
    ,
    intersect(
      c("Sample", "cell_type"),
      colnames(escc_obj@meta.data)
    ),
    drop = FALSE
  ]
)

required_meta_columns <- c(
  "Sample",
  "cell_type"
)

missing_meta_columns <- setdiff(
  required_meta_columns,
  colnames(escc_obj@meta.data)
)

if (length(missing_meta_columns) > 0) {
  stop(
    "Seurat元数据中缺少以下列：",
    paste(missing_meta_columns, collapse = ", ")
  )
}

clinical <- read.csv(
  clinical_path,fileEncoding = "GBK"
)

colnames(clinical)
head(clinical)

required_clinical_columns <- c(
  "Sample",
  "response"
)

missing_clinical_columns <- setdiff(
  required_clinical_columns,
  colnames(clinical)
)

if (length(missing_clinical_columns) > 0) {
  stop(
    "临床数据中缺少以下列：",
    paste(missing_clinical_columns, collapse = ", ")
  )
}

clinical_use <- clinical %>%
  transmute(
    Sample = trimws(
      as.character(Sample)
    ),
    Response = toupper(
      trimws(
        as.character(response)
      )
    )
  ) %>%
  filter(
    !is.na(Sample),
    Sample != "",
    !is.na(Response),
    Response %in% c("R", "NR")
  ) %>%
  distinct()

conflicting_response <- clinical_use %>%
  group_by(Sample) %>%
  summarise(
    n_response = n_distinct(Response),
    response_values = paste(
      unique(Response),
      collapse = ", "
    ),
    .groups = "drop"
  ) %>%
  filter(n_response > 1)

print(conflicting_response)

if (nrow(conflicting_response) > 0) {
  stop("临床数据中部分Sample同时对应多个Response，请先核对。")
}

clinical_use <- clinical_use %>%
  distinct(
    Sample,
    .keep_all = TRUE
  )

table(
  clinical_use$Response,
  useNA = "always"
)

cd8_subsets <- c(
  "CD8_Tem_GZMK",
  "CD8_Tex",
  "CD8_Tpex",
  "CD8_Tef"
)

table(
  escc_obj$cell_type[
    escc_obj$cell_type %in% cd8_subsets
  ]
)

escc_obj$Sample <- trimws(
  as.character(escc_obj$Sample)
)

escc_obj$cell_type <- as.character(
  escc_obj$cell_type
)
seurat_samples <- unique(
  escc_obj$Sample
)

clinical_samples <- unique(
  clinical_use$Sample
)

matched_samples <- intersect(
  seurat_samples,
  clinical_samples
)

cat(
  "Seurat样本数：",
  length(seurat_samples),
  "\n"
)

cat(
  "临床样本数：",
  length(clinical_samples),
  "\n"
)

cat(
  "成功匹配样本数：",
  length(matched_samples),
  "\n"
)

setdiff(
  seurat_samples,
  clinical_samples
)

setdiff(
  clinical_samples,
  seurat_samples
)

response_mapping <- setNames(
  clinical_use$Response,
  clinical_use$Sample
)

escc_obj$Response <- unname(
  response_mapping[
    escc_obj$Sample
  ]
)

cells_to_keep <- colnames(escc_obj)[
  escc_obj$cell_type %in% cd8_subsets &
    !is.na(escc_obj$Response) &
    escc_obj$Response %in% c("R", "NR")
]

cd8_obj <- subset(
  escc_obj,
  cells = cells_to_keep
)

cd8_obj$cell_type <- factor(
  cd8_obj$cell_type,
  levels = cd8_subsets
)

cd8_obj$Response <- factor(
  cd8_obj$Response,
  levels = c("R", "NR")
)

table(
  cd8_obj$cell_type,
  cd8_obj$Response,
  useNA = "always"
)

cd8_obj@meta.data %>%
  distinct(
    Sample,
    cell_type,
    Response
  ) %>%
  count(
    cell_type,
    Response,
    name = "n_samples"
  )

genes_to_plot <- c(
  "CXCR4",
  "CD69",
  "ZFP36L2"
)

expr_data <- FetchData(
  cd8_obj,
  vars = c(
    "Sample",
    "cell_type",
    "Response",
    genes_present
  )
)

sample_level_df <- expr_data %>%
  filter(
    !is.na(Sample),
    Sample != "",
    !is.na(cell_type),
    cell_type %in% cd8_subsets,
    !is.na(Response),
    Response %in% c("R", "NR")
  ) %>%
  group_by(
    Sample,
    cell_type,
    Response
  ) %>%
  summarise(
    n_cells = n(),
    across(
      all_of(genes_present),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  ) %>%
  mutate(
    cell_type = factor(
      cell_type,
      levels = cd8_subsets
    ),
    Response = factor(
      Response,
      levels = c("R", "NR")
    )
  )

sample_summary <- sample_level_df %>%
  group_by(
    cell_type,
    Response
  ) %>%
  summarise(
    n_samples = n_distinct(Sample),
    median_cells = median(n_cells),
    min_cells = min(n_cells),
    max_cells = max(n_cells),
    .groups = "drop"
  )

print(sample_summary)

write.table(
  sample_level_df,
  file = file.path(
    output_dir,
    "CD8_subset_sample_level_expression.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

plot_gene_by_response <- function(
    df,
    gene_name,
    subset_name,
    p_cutoff = 0.3
) {
  
  df_sub <- df %>%
    filter(
      as.character(cell_type) == subset_name,
      !is.na(Response),
      Response %in% c("R", "NR"),
      is.finite(.data[[gene_name]])
    ) %>%
    transmute(
      Sample,
      Response = factor(
        Response,
        levels = c("R", "NR")
      ),
      n_cells,
      Expression = .data[[gene_name]]
    )
  
  if (nrow(df_sub) == 0) {
    stop(
      gene_name,
      "在",
      subset_name,
      "中没有可用于绘图的数据。"
    )
  }
  
  n_r <- sum(df_sub$Response == "R")
  n_nr <- sum(df_sub$Response == "NR")
  
  # R与NR为不同患者，使用非配对Wilcoxon秩和检验
  if (n_r > 0 && n_nr > 0) {
    
    r_values <- df_sub %>%
      filter(Response == "R") %>%
      pull(Expression)
    
    nr_values <- df_sub %>%
      filter(Response == "NR") %>%
      pull(Expression)
    
    test_result <- tryCatch(
      wilcox.test(
        x = r_values,
        y = nr_values,
        paired = FALSE,
        exact = FALSE
      ),
      error = function(e) NULL
    )
    
    p_value <- if (is.null(test_result)) {
      NA_real_
    } else {
      test_result$p.value
    }
    
  } else {
    
    p_value <- NA_real_
  }
  
  y_min <- min(df_sub$Expression, na.rm = TRUE)
  y_max <- max(df_sub$Expression, na.rm = TRUE)
  y_range <- y_max - y_min
  
  if (!is.finite(y_range) || y_range == 0) {
    y_range <- max(abs(y_max), 1)
  }
  
  p <- ggplot(
    df_sub,
    aes(
      x = Response,
      y = Expression,
      fill = Response
    )
  ) +
    geom_boxplot(
      width = 0.55,
      outlier.shape = NA,
      alpha = 0.8,
      color = "black",
      linewidth = 0.7
    ) +
    geom_jitter(
      shape = 21,
      color = "black",
      width = 0.10,
      height = 0,
      size = 3,
      stroke = 0.5,
      alpha = 0.85
    ) +
    scale_fill_manual(
      values = c(
        "R" = "#659ec7",
        "NR" = "#f4a259"
      ),
      drop = FALSE
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(0.05, 0.20)
      )
    ) +
    labs(
      x = NULL,
      y = paste0(gene_name, " mean expression"),
      title = subset_name,
      subtitle = paste0(
        "R: n = ",
        n_r,
        "; NR: n = ",
        n_nr
      ),
      fill = "Response"
    ) +
    theme_classic(base_size = 14) +
    theme(
      axis.text = element_text(color = "black"),
      axis.text.x = element_text(size = 13),
      legend.position = "none",
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      plot.subtitle = element_text(hjust = 0.5),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 1
      )
    )
  
  # 只标记p < 0.3
  if (
    is.finite(p_value) &&
    p_value < p_cutoff
  ) {
    
    p_label <- if (p_value < 0.001) {
      "p < 0.001"
    } else {
      paste0(
        "p = ",
        sprintf("%.3f", p_value)
      )
    }
    
    stat_table <- data.frame(
      group1 = "R",
      group2 = "NR",
      p_label = p_label,
      y.position = y_max + 0.12 * y_range
    )
    
    p <- p +
      stat_pvalue_manual(
        stat_table,
        xmin = "group1",
        xmax = "group2",
        y.position = "y.position",
        label = "p_label",
        tip.length = 0.02,
        bracket.size = 0.5,
        size = 4,
        inherit.aes = FALSE
      )
  }
  
  attr(p, "p_value") <- p_value
  attr(p, "n_R") <- n_r
  attr(p, "n_NR") <- n_nr
  
  return(p)
}


plot_list <- list()
stat_list <- list()

for (gene_name in genes_present) {
  
  for (subset_name in cd8_subsets) {
    
    plot_id <- paste(
      gene_name,
      subset_name,
      sep = "_"
    )
    
    p <- plot_gene_by_response(
      df = sample_level_df,
      gene_name = gene_name,
      subset_name = subset_name,
      p_cutoff = 0.3
    )
    
    plot_list[[plot_id]] <- p
    
    stat_list[[plot_id]] <- data.frame(
      gene = gene_name,
      cell_type = subset_name,
      n_R = attr(p, "n_R"),
      n_NR = attr(p, "n_NR"),
      p_value = attr(p, "p_value"),
      p_displayed = (
        is.finite(attr(p, "p_value")) &&
          attr(p, "p_value") < 0.3
      )
    )
    
    file_prefix <- paste0(
      gene_name,
      "_",
      subset_name,
      "_R_vs_NR"
    )
    
    ggsave(
      filename = file.path(
        output_dir,
        paste0(file_prefix, ".pdf")
      ),
      plot = p,
      width = 4.8,
      height = 5.5
    )
    
    ggsave(
      filename = file.path(
        output_dir,
        paste0(file_prefix, ".png")
      ),
      plot = p,
      width = 4.8,
      height = 5.5,
      units = "in",
      dpi = 600,
      bg = "white"
    )
  }
}

stat_results <- bind_rows(
  stat_list
) %>%
  arrange(
    gene,
    p_value
  )

print(stat_results)

write.table(
  stat_results,
  file = file.path(
    output_dir,
    "CD8_subset_R_vs_NR_Wilcoxon_results.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

library(patchwork)
p_cxcr4_combined <-
  plot_list[["CXCR4_CD8_Tem_GZMK"]] +
  plot_list[["CXCR4_CD8_Tex"]] +
  plot_list[["CXCR4_CD8_Tpex"]] +
  plot_list[["CXCR4_CD8_Tef"]] +
  plot_layout(
    ncol = 4
  ) +
  plot_annotation(
    title = "CXCR4 expression in post-treatment CD8 T-cell subsets"
  )

p_cxcr4_combined

ggsave(
  filename = file.path(
    output_dir,
    "CXCR4_four_CD8_subsets_R_vs_NR.pdf"
  ),
  plot = p_cxcr4_combined,
  width = 16,
  height = 5.5
)

ggsave(
  filename = file.path(
    output_dir,
    "CXCR4_four_CD8_subsets_R_vs_NR.png"
  ),
  plot = p_cxcr4_combined,
  width = 16,
  height = 5.5,
  units = "in",
  dpi = 600,
  bg = "white"
)

combined_plot_list <- list()

for (gene_name in genes_present) {
  
  gene_plots <- lapply(
    cd8_subsets,
    function(subset_name) {
      plot_list[[
        paste(
          gene_name,
          subset_name,
          sep = "_"
        )
      ]]
    }
  )
  
  combined_plot <- wrap_plots(
    gene_plots,
    ncol = 4
  ) +
    plot_annotation(
      title = paste0(
        gene_name,
        " expression in post-treatment CD8 T-cell subsets"
      )
    )
  
  combined_plot_list[[gene_name]] <- combined_plot
  
  ggsave(
    filename = file.path(
      output_dir,
      paste0(
        gene_name,
        "_four_CD8_subsets_R_vs_NR.pdf"
      )
    ),
    plot = combined_plot,
    width = 16,
    height = 5.5
  )
  
  ggsave(
    filename = file.path(
      output_dir,
      paste0(
        gene_name,
        "_four_CD8_subsets_R_vs_NR.png"
      )
    ),
    plot = combined_plot,
    width = 16,
    height = 5.5,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}


  
