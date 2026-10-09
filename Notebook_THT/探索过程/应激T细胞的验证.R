## 这个脚本主要是用帕博丽珠单抗的数据验证一下我们之前发现的应激T会在治疗后显著升高的结果对不对
# THT 20206.8.22

##loading pkgs
library(Seurat)
library(dplyr)
library(ggplot2)
library(Matrix)

##loading files
pabo_seurat <- readRDS("/home/data/t190513/YJT/data/fuscc_escc_singlecell/ESCC_scRNA_current38_20260720.rds")
pabo_clin <- read.csv("~/FUSCC-ESCC-neoadjuvant_thrapy/input/pabo_clin.csv",fileEncoding="GBK")

# 检查临床信息
head(pabo_clin)
table(pabo_clin$response, useNA = "ifany")


## 将治疗反应映射到seurat对象中
pabo_clin2 <- pabo_clin %>%
  as.data.frame() %>%
  mutate(
    Sample = trimws(as.character(.data[["Sample"]])),
    response = toupper(trimws(as.character(.data[["response"]])))
  ) %>%
  filter(response %in% c("R", "NR")) %>%
  select(Sample, response) %>%
  distinct()

head(pabo_clin2)

table(pabo_clin2$response, useNA = "ifany")

length(unique(pabo_clin2$Sample))
pabo_clin2 %>%
  count(Sample, name = "n_response") %>%
  filter(n_response > 1)

# 统一Seurat对象中的样本名称格式
pabo_seurat$Sample <- trimws(
  as.character(pabo_seurat$Sample)
)

# 创建“样本名称—治疗反应”的映射
response_map <- setNames(
  pabo_clin2$response,
  pabo_clin2$Sample
)

# 映射到Seurat对象中的每个细胞
pabo_seurat$response <- unname(
  response_map[pabo_seurat$Sample]
)

table(pabo_seurat$response, useNA = "ifany")

sample_response_table <- pabo_seurat@meta.data %>%
  select(Sample, response) %>%
  distinct() %>%
  arrange(response, Sample)

table(
  sample_response_table$response,
  useNA = "ifany"
)

## 提取出CD8T细胞

cd8_cells <- rownames(pabo_seurat@meta.data)[
  grepl(
    "CD8",
    as.character(pabo_seurat$cell_type),
    ignore.case = TRUE
  ) &
    pabo_seurat$response %in% c("R", "NR")
]

length(cd8_cells)
pabo_cd8 <- subset(
  pabo_seurat,
  cells = cd8_cells
)

pabo_cd8

# 细胞数
table(pabo_cd8$response)

# 样本数
pabo_cd8@meta.data %>%
  select(Sample, response) %>%
  distinct() %>%
  count(response)


## 重新标化
DefaultAssay(pabo_cd8) <- "RNA"

pabo_cd8 <- NormalizeData(
  pabo_cd8,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

## 提取HSPA1B标准化表达
hspa1b_matrix <- GetAssayData(
  pabo_cd8,
  assay = "RNA",
  layer = "data"
)["HSPA1B", , drop = FALSE]

hspa1b_expression <- as.numeric(hspa1b_matrix[1, ])
cd8_expression <- pabo_cd8@meta.data %>%
  mutate(
    HSPA1B_expression = hspa1b_expression
  ) %>%
  select(
    Sample,
    response,
    cell_type,
    HSPA1B_expression
  )

head(cd8_expression)
sample_expression_all <- cd8_expression %>%
  group_by(Sample, response) %>%
  summarise(
    Mean_expression = mean(HSPA1B_expression),
    Median_expression = median(HSPA1B_expression),
    Positive_pct = mean(HSPA1B_expression > 0) * 100,
    CD8T_cell_number = n(),
    .groups = "drop"
  )
sample_expression_all %>%
  arrange(response, CD8T_cell_number) %>%
  print(n = Inf)

### 比较R和NR
wilcox_result <- wilcox.test(
  Mean_expression ~ response,
  data = sample_expression_all,
  alternative = "two.sided",
  exact = FALSE
)

wilcox_result
p_value <- wilcox_result$p.value

if (p_value < 0.001) {
  p_label <- paste0("P = ", format(p_value, scientific = TRUE, digits = 2))
} else {
  p_label <- paste0("P = ", sprintf("%.3f", p_value))
}

p_label

summary_table <- sample_expression_all %>%
  group_by(response) %>%
  summarise(
    n_samples = n(),
    median_expression = median(Mean_expression),
    Q1 = quantile(Mean_expression, 0.25),
    Q3 = quantile(Mean_expression, 0.75),
    mean_expression = mean(Mean_expression),
    sd_expression = sd(Mean_expression),
    .groups = "drop"
  )

summary_table

sample_expression_all$response <- factor(
  sample_expression_all$response,
  levels = c("R", "NR")
)

n_R <- sum(sample_expression_all$response == "R")
n_NR <- sum(sample_expression_all$response == "NR")

y_max <- max(sample_expression_all$Mean_expression, na.rm = TRUE)
y_min <- min(sample_expression_all$Mean_expression, na.rm = TRUE)
y_range <- y_max - y_min

if (y_range == 0) {
  y_range <- max(abs(y_max) * 0.2, 0.2)
}

bracket_y <- y_max + 0.12 * y_range
bracket_h <- 0.05 * y_range

p <- ggplot(
  sample_expression_all,
  aes(
    x = response,
    y = Mean_expression,
    fill = response
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.8
  ) +
  geom_jitter(
    width = 0.12,
    size = 2.5,
    alpha = 0.75,
    color = "black"
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 1,
    y = bracket_y,
    yend = bracket_y + bracket_h,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 2,
    y = bracket_y + bracket_h,
    yend = bracket_y + bracket_h,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 2,
    xend = 2,
    y = bracket_y + bracket_h,
    yend = bracket_y,
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = 1.5,
    y = bracket_y + bracket_h * 1.3,
    label = p_label,
    size = 4.5
  ) +
  scale_fill_manual(
    values = c(
      "R" = "#E41A1C",
      "NR" = "#377EB8"
    )
  ) +
  scale_x_discrete(
    labels = c(
      "R" = paste0("R\n(n=", n_R, ")"),
      "NR" = paste0("NR\n(n=", n_NR, ")")
    )
  ) +
  coord_cartesian(
    ylim = c(
      y_min - 0.08 * y_range,
      bracket_y + 0.25 * y_range
    )
  ) +
  labs(
    title = "HSPA1B Expression in Post-treatment CD8 T Cells",
    x = NULL,
    y = "Mean log-normalized expression per sample"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      size = 14
    ),
    axis.text.x = element_text(size = 11),
    axis.title.y = element_text(size = 12)
  )

p

### 打分看一下我们的c01是不是在帕博丽珠单抗队列也会升高
gene <- read.csv("~/FUSCC-ESCC-neoadjuvant_thrapy/input/c01_up_genes.csv")
gene_list <- gene$gene

# 检查基因
gene_found <- intersect(gene_list, rownames(pabo_seurat))
gene_missing <- setdiff(gene_list, rownames(pabo_seurat))

cat("输入基因数：", length(gene_list), "\n")
cat("匹配到的基因数：", length(gene_found), "\n")
cat("未匹配到的基因：\n")
print(gene_missing)

if (length(gene_found) < 2) {
  stop("匹配到的基因少于2个，请检查基因名称是否与Seurat对象一致。")
}

# 筛选CD8 T细胞以及具有R/NR信息的细胞
cd8_cells <- rownames(pabo_seurat@meta.data)[
  grepl(
    "CD8",
    as.character(pabo_seurat$cell_type),
    ignore.case = TRUE
  ) &
    pabo_seurat$response %in% c("R", "NR")
]

pabo_cd8 <- subset(
  pabo_seurat,
  cells = cd8_cells
)

pabo_cd8
table(pabo_cd8$response)
table(pabo_cd8$cell_type)

set.seed(123)

pabo_cd8 <- AddModuleScore(
  object = pabo_cd8,
  features = list(gene_found),
  assay = "RNA",
  name = "GeneSetScore",
  seed = 123,
  search = FALSE
)
grep(
  "GeneSetScore",
  colnames(pabo_cd8@meta.data),
  value = TRUE
)

summary(pabo_cd8$GeneSetScore1)
sample_score_all <- pabo_cd8@meta.data %>%
  mutate(
    sample = as.character(Sample),
    response = as.character(response)
  ) %>%
  group_by(sample, response) %>%
  summarise(
    Mean_score = mean(GeneSetScore1, na.rm = TRUE),
    Median_score = median(GeneSetScore1, na.rm = TRUE),
    CD8T_cell_number = n(),
    .groups = "drop"
  )
sample_score <- sample_score_all
wilcox_result <- wilcox.test(
  Mean_score ~ response,
  data = sample_score,
  alternative = "two.sided",
  exact = FALSE
)

wilcox_result

p_value <- wilcox_result$p.value
score_summary <- sample_score %>%
  group_by(response) %>%
  summarise(
    n_samples = n(),
    mean_score = mean(Mean_score, na.rm = TRUE),
    sd_score = sd(Mean_score, na.rm = TRUE),
    median_score = median(Mean_score, na.rm = TRUE),
    Q1 = quantile(Mean_score, 0.25, na.rm = TRUE),
    Q3 = quantile(Mean_score, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

score_summary
p_label <- if (p_value < 0.001) {
  paste0("P = ", format(p_value, scientific = TRUE, digits = 2))
} else {
  paste0("P = ", sprintf("%.3f", p_value))
}

p_label
sample_score$response <- factor(
  sample_score$response,
  levels = c("R", "NR")
)

n_R <- sum(sample_score$response == "R")
n_NR <- sum(sample_score$response == "NR")

y_min <- min(sample_score$Mean_score, na.rm = TRUE)
y_max <- max(sample_score$Mean_score, na.rm = TRUE)
y_range <- y_max - y_min

if (y_range == 0) {
  y_range <- max(abs(y_max) * 0.2, 0.2)
}

bracket_y <- y_max + 0.12 * y_range
bracket_h <- 0.05 * y_range

p_score <- ggplot(
  sample_score,
  aes(
    x = response,
    y = Mean_score,
    fill = response
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.8
  ) +
  geom_jitter(
    width = 0.12,
    size = 2.5,
    alpha = 0.75,
    color = "black"
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 1,
    y = bracket_y,
    yend = bracket_y + bracket_h,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 1,
    xend = 2,
    y = bracket_y + bracket_h,
    yend = bracket_y + bracket_h,
    linewidth = 0.6
  ) +
  annotate(
    "segment",
    x = 2,
    xend = 2,
    y = bracket_y + bracket_h,
    yend = bracket_y,
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = 1.5,
    y = bracket_y + bracket_h * 1.4,
    label = p_label,
    size = 4.5
  ) +
  scale_fill_manual(
    values = c(
      "R" = "#E41A1C",
      "NR" = "#377EB8"
    )
  ) +
  scale_x_discrete(
    labels = c(
      "R" = paste0("R\n(n=", n_R, ")"),
      "NR" = paste0("NR\n(n=", n_NR, ")")
    )
  ) +
  coord_cartesian(
    ylim = c(
      y_min - 0.08 * y_range,
      bracket_y + 0.25 * y_range
    )
  ) +
  labs(
    title = "Gene-set Score in Post-treatment CD8 T Cells",
    x = NULL,
    y = "Mean module score per sample"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      size = 14
    )
  )

p_score

### 看下各个CD8亚群的c01打分情况
# 查看CD8 T细胞亚群
sort(unique(as.character(pabo_cd8$cell_type)))

# 检查打分列
grep(
  "GeneSetScore",
  colnames(pabo_cd8@meta.data),
  value = TRUE
)

summary(pabo_cd8$GeneSetScore1)
sample_subtype_score_all <- pabo_cd8@meta.data %>%
  mutate(
    sample = as.character(Sample),
    response = as.character(response),
    cell_type = as.character(cell_type)
  ) %>%
  filter(
    response %in% c("R", "NR"),
    grepl("CD8", cell_type, ignore.case = TRUE)
  ) %>%
  group_by(Sample, response, cell_type) %>%
  summarise(
    Mean_score = mean(GeneSetScore1, na.rm = TRUE),
    Median_score = median(GeneSetScore1, na.rm = TRUE),
    Cell_number = n(),
    .groups = "drop"
  )
sample_subtype_score_all %>%
  group_by(cell_type, response) %>%
  summarise(
    n_samples = n(),
    median_cells = median(Cell_number),
    min_cells = min(Cell_number),
    max_cells = max(Cell_number),
    .groups = "drop"
  ) %>%
  arrange(cell_type, response) %>%
  print(n = Inf)
min_cells <- 10

sample_subtype_score <- sample_subtype_score_all %>%
  filter(Cell_number >= min_cells)
excluded_sample_subtypes <- sample_subtype_score_all %>%
  filter(Cell_number < min_cells) %>%
  arrange(cell_type, response, Cell_number)

print(excluded_sample_subtypes, n = Inf)
sample_subtype_score %>%
  count(cell_type, response, name = "n_samples") %>%
  tidyr::pivot_wider(
    names_from = response,
    values_from = n_samples,
    values_fill = 0
  ) %>%
  print(n = Inf)
subtype_stats <- sample_subtype_score %>%
  group_by(cell_type) %>%
  group_modify(~ {
    
    df <- .x %>%
      filter(
        response %in% c("R", "NR"),
        !is.na(Mean_score)
      )
    
    n_R <- sum(df$response == "R")
    n_NR <- sum(df$response == "NR")
    
    if (n_R >= 2 && n_NR >= 2) {
      
      test_result <- wilcox.test(
        Mean_score ~ response,
        data = df,
        alternative = "two.sided",
        exact = FALSE
      )
      
      tibble(
        n_R = n_R,
        n_NR = n_NR,
        median_R = median(
          df$Mean_score[df$response == "R"],
          na.rm = TRUE
        ),
        median_NR = median(
          df$Mean_score[df$response == "NR"],
          na.rm = TRUE
        ),
        difference_R_minus_NR = median_R - median_NR,
        p_value = test_result$p.value
      )
      
    } else {
      
      tibble(
        n_R = n_R,
        n_NR = n_NR,
        median_R = ifelse(
          n_R > 0,
          median(df$Mean_score[df$response == "R"], na.rm = TRUE),
          NA_real_
        ),
        median_NR = ifelse(
          n_NR > 0,
          median(df$Mean_score[df$response == "NR"], na.rm = TRUE),
          NA_real_
        ),
        difference_R_minus_NR = NA_real_,
        p_value = NA_real_
      )
    }
  }) %>%
  ungroup() %>%
  mutate(
    p_adjust = p.adjust(p_value, method = "BH"),
    p_label = case_when(
      is.na(p_adjust) ~ "Not tested",
      p_adjust < 0.001 ~ paste0(
        "BH-adjusted P = ",
        format(p_adjust, scientific = TRUE, digits = 2)
      ),
      TRUE ~ paste0(
        "BH-adjusted P = ",
        sprintf("%.3f", p_adjust)
      )
    )
  ) %>%
  arrange(p_adjust)
sample_subtype_score$response <- factor(
  sample_subtype_score$response,
  levels = c("R", "NR")
)

p_subtype <- ggplot(
  sample_subtype_score,
  aes(
    x = response,
    y = Mean_score,
    fill = response
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.6
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.8,
    alpha = 0.75,
    color = "black"
  ) +
  facet_wrap(
    ~ cell_type,
    scales = "free_y",
    ncol = 3
  ) +
  scale_fill_manual(
    values = c(
      "R" = "#E41A1C",
      "NR" = "#377EB8"
    )
  ) +
  labs(
    title = "Gene-set Scores Across CD8 T-cell Subtypes",
    x = NULL,
    y = "Mean module score per sample"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      size = 14
    ),
    strip.text = element_text(
      size = 9,
      face = "bold"
    ),
    axis.text.x = element_text(size = 10)
  )

p_subtype

plot_positions <- sample_subtype_score %>%
  group_by(cell_type) %>%
  summarise(
    y_min = min(Mean_score, na.rm = TRUE),
    y_max = max(Mean_score, na.rm = TRUE),
    y_range = y_max - y_min,
    .groups = "drop"
  ) %>%
  mutate(
    y_range = ifelse(
      y_range == 0,
      pmax(abs(y_max) * 0.2, 0.2),
      y_range
    ),
    bracket_y = y_max + 0.12 * y_range,
    bracket_h = 0.05 * y_range,
    text_y = bracket_y + 0.08 * y_range
  ) %>%
  left_join(
    subtype_stats %>%
      select(cell_type, p_label),
    by = "cell_type"
  )
p_subtype_p <- ggplot(
  sample_subtype_score,
  aes(
    x = response,
    y = Mean_score,
    fill = response
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    linewidth = 0.6
  ) +
  geom_jitter(
    width = 0.12,
    size = 1.8,
    alpha = 0.75,
    color = "black"
  ) +
  geom_segment(
    data = plot_positions,
    aes(
      x = 1,
      xend = 2,
      y = bracket_y + bracket_h,
      yend = bracket_y + bracket_h
    ),
    inherit.aes = FALSE,
    linewidth = 0.5
  ) +
  geom_segment(
    data = plot_positions,
    aes(
      x = 1,
      xend = 1,
      y = bracket_y,
      yend = bracket_y + bracket_h
    ),
    inherit.aes = FALSE,
    linewidth = 0.5
  ) +
  geom_segment(
    data = plot_positions,
    aes(
      x = 2,
      xend = 2,
      y = bracket_y,
      yend = bracket_y + bracket_h
    ),
    inherit.aes = FALSE,
    linewidth = 0.5
  ) +
  geom_text(
    data = plot_positions,
    aes(
      x = 1.5,
      y = text_y,
      label = p_label
    ),
    inherit.aes = FALSE,
    size = 2.8
  ) +
  facet_wrap(
    ~ cell_type,
    scales = "free_y",
    ncol = 3
  ) +
  scale_fill_manual(
    values = c(
      "R" = "#E41A1C",
      "NR" = "#377EB8"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.25))
  ) +
  labs(
    title = "Gene-set Scores Across CD8 T-cell Subtypes",
    x = NULL,
    y = "Mean module score per sample"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      size = 14
    ),
    strip.text = element_text(
      size = 9,
      face = "bold"
    )
  )

p_subtype_p













