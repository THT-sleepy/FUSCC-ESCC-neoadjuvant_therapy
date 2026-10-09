### 这个脚本主要是分析治疗后的血中的T细胞在R组和NR组有什么不同
### THT 2026.9.23


### 目录 
### 1.Post-Tx blood CD8+T 和CXCR4+ CD8T share TCR的细胞的比例 R vs NR
### 2.Post-Tx blood CD8+T 的功能状态差异 R vs NR

### loading pkgs
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(Seurat)
library(UCell)
library(tibble)
library(readr)
library(ggtext)
library(grid)


### loading files
df_gex <- read.delim("input/df_CD8T_225.tsv")
gex_tcr_combined <- read.delim("input/gex_tcr_combined_1216.tsv")
cd8_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG",
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2")
gex_tcr_combined <-gex_tcr_combined %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )

#---------- 1.和CXCR4+ CD8T share TCR的细胞的比例 R vs NR----------------------#


# ==============================================================================
# Blood TCR sharing with tumor CD8_c01_Tem/Teff_CXCR4
#
# Each data point = one blood sample
#
# numerator:
# blood TCR+ cells whose clonotype is also detected in tumor c01
# from the SAME patient
#
# denominator:
# all TCR+ cells in that blood sample
# ==============================================================================
c01_name <- "CD8_c01_Tem/Teff_CXCR4"


# ==============================================================================
# 1. Clean basic information
# ==============================================================================

tcr_df <- gex_tcr_combined %>%
  mutate(
    patient_id = as.character(patient_id),
    sample = as.character(sample),
    clone.id = as.character(clone.id),
    
    Response = case_when(
      response_mpr == 1 ~ "R",
      response_mpr == 0 ~ "NR",
      TRUE ~ NA_character_
    ),
    
    # clone.id must only be compared within the same patient
    tcr_id = if_else(
      !is.na(clone.id) & clone.id != "",
      paste(
        patient_id,
        clone.id,
        sep = "___"
      ),
      NA_character_
    )
  )

# ==============================================================================
# 2. Tumor c01 clonotypes
# ==============================================================================

tumor_c01_tcr <- tcr_df %>%
  filter(
    anatomic_site == "tumor",
    minor_celltype == c01_name,
    !is.na(Response),
    !is.na(tcr_id)
  ) %>%
  distinct(
    patient_id,
    tcr_id
  )

cat(
  "Tumor c01 unique patient-specific clonotypes: ",
  nrow(tumor_c01_tcr),
  "\n"
)

# ==============================================================================
# 3. All blood TCR+ cells
# ==============================================================================

blood_tcr <- tcr_df %>%
  filter(
    anatomic_site == "blood",
    !is.na(Response),
    !is.na(sample),
    sample != "",
    !is.na(tcr_id)
  )


# ==============================================================================
# Check number of blood samples
# ==============================================================================

blood_sample_check <- blood_tcr %>%
  distinct(
    sample,
    patient_id,
    Response
  ) %>%
  arrange(
    Response,
    patient_id,
    sample
  )

print(
  blood_sample_check
)

cat(
  "\nNumber of blood samples = ",
  n_distinct(blood_tcr$sample),
  "\n"
)

cat(
  "NR blood samples = ",
  blood_sample_check %>%
    filter(Response == "NR") %>%
    nrow(),
  "\n"
)

cat(
  "R blood samples = ",
  blood_sample_check %>%
    filter(Response == "R") %>%
    nrow(),
  "\n"
)

# ==============================================================================
# 4. Denominator:
#    all TCR+ cells in each blood sample
# ==============================================================================

blood_total <- blood_tcr %>%
  group_by(
    patient_id,
    sample,
    Response
  ) %>%
  summarise(
    total_blood_tcr_cells = n(),
    .groups = "drop"
  )

# ==============================================================================
# 5. Numerator:
#    blood TCR+ cells sharing clonotypes with tumor c01
# ==============================================================================

blood_c01_shared <- blood_tcr %>%
  semi_join(
    tumor_c01_tcr,
    by = c(
      "patient_id",
      "tcr_id"
    )
  )
blood_shared_count <- blood_c01_shared %>%
  group_by(
    patient_id,
    sample,
    Response
  ) %>%
  summarise(
    shared_c01_cells = n(),
    .groups = "drop"
  )

# ==============================================================================
# 6. Sample-level frequency
# ==============================================================================

blood_c01_share_freq <- blood_total %>%
  left_join(
    blood_shared_count,
    by = c(
      "patient_id",
      "sample",
      "Response"
    )
  ) %>%
  mutate(
    # 如果该样本一个shared cell都没有，应当记为0，而不是丢掉
    shared_c01_cells = replace_na(
      shared_c01_cells,
      0L
    ),
    
    freq = (
      shared_c01_cells /
        total_blood_tcr_cells
    ) * 100,
    
    Response = factor(
      Response,
      levels = c(
        "NR",
        "R"
      )
    )
  )


print(
  blood_c01_share_freq %>%
    arrange(
      Response,
      patient_id,
      sample
    )
)

cat(
  "Final number of blood data points = ",
  nrow(blood_c01_share_freq),
  "\n"
)

table(
  blood_c01_share_freq$Response
)

# ==============================================================================
# 7. R vs NR statistics
# ==============================================================================

format_p_value <- function(p) {
  
  ifelse(
    p < 0.001,
    "<0.001",
    sprintf(
      "%.3f",
      p
    )
  )
}


stat_result <- blood_c01_share_freq %>%
  wilcox_test(
    freq ~ Response
  ) %>%
  add_xy_position(
    x = "Response"
  ) %>%
  mutate(
    p_label = format_p_value(
      p
    )
  )

print(
  stat_result
)

# ==============================================================================
# 8. Plot
# ==============================================================================

response_colors <- c(
  "NR" = "#0073C2FF",
  "R"  = "#CD534CFF"
)


p_c01_tcrshare_blood <- ggplot(
  blood_c01_share_freq,
  aes(
    x = Response,
    y = freq
  )
) +
  
  geom_boxplot(
    aes(
      color = Response
    ),
    fill = NA,
    outlier.shape = NA,
    linewidth = 0.4,
    width = 0.5
  ) +
  
  geom_point(
    aes(
      color = Response
    ),
    size = 1.5,
    position = position_jitter(
      width = 0.12
    )
  ) +
  
  scale_color_manual(
    values = response_colors
  ) +
  
  stat_pvalue_manual(
    stat_result,
    label = "p_label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    size = 2.5,
    tip.length = 0.01
  ) +
  
  theme_pubr() +
  
  labs(
    x = "",
    y = "Frequency (% blood TCR+ cells)",
    title = "TCR sharing with tumor CXCR4+ CD8 T cells"
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.05,
        0.25
      )
    )
  ) +
  
  theme(
    legend.position = "none",
    
    axis.text.x = element_text(
      size = 8
    ),
    
    axis.text.y = element_text(
      size = 8
    ),
    
    axis.title = element_text(
      size = 8
    ),
    
    axis.line = element_line(
      linewidth = 0.4
    ),
    
    plot.title = element_text(
      hjust = 0.5,
      size = 12
    )
  )

ggsave(
  filename =
    "output/Blood_TCRshare_with_tumor_CD8_c01_R_vs_NR.pdf",
  plot = p_c01_tcrshare_blood,
  width = 4,
  height = 4
)

print(
  p_c01_tcrshare_blood
)

#------------ 2.Post-Tx blood CD8+T 的功能状态差异 R vs NR---------------------#
###############################################################################
## 2-1 Blood CD8T functional gene-set score: R vs NR
## Cell-level analysis
###############################################################################
## ============================================================================
## 1. Load CD8T Seurat object
## ============================================================================

Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds")

Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj)

Tcell_seurat_obj <- NormalizeData(
  object = Tcell_seurat_obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)


## ============================================================================
## 2. Load Wang Linghua CD8T functional gene sets
## ============================================================================

wlh_db <- read_csv(
  "input/王凌华泛癌T-CD8T功能基因.csv",
  show_col_types = FALSE
)

geneset_df <- wlh_db %>%
  pivot_longer(
    cols = everything(),
    names_to = "geneset",
    values_to = "gene"
  ) %>%
  filter(
    !is.na(gene),
    gene != ""
  )

gene_list <- split(
  geneset_df$gene,
  geneset_df$geneset
)

## 仅保留Seurat对象中真实存在的基因
gene_list <- lapply(
  gene_list,
  function(x) intersect(x, rownames(Tcell_seurat_obj))
)

## 检查每个gene set剩余多少基因
geneset_gene_number <- data.frame(
  GeneSet = names(gene_list),
  N_gene = lengths(gene_list)
)

print(geneset_gene_number)

write.csv(
  geneset_gene_number,
  "output/Blood_CD8T_UCell_geneset_gene_number.csv",
  row.names = FALSE
)


## ============================================================================
## 3. UCell scoring
## ============================================================================

Tcell_seurat_obj <- AddModuleScore_UCell(
  Tcell_seurat_obj,
  features = gene_list
)


## ============================================================================
## 4. Define score columns
## ============================================================================

score_columns <- c(
  "Activation:Effector function_UCell",
  "Adhesion_UCell",
  "Anergy_UCell",
  "Anti-apoptosis_UCell",
  "Chemokine/Chemokine receptor_UCell",
  "Cytokine/Cytokine receptor_UCell",
  "Cytotoxicity_UCell",
  "Exhaustion_UCell",
  "Fatty acid metabolism_UCell",
  "Glycolysis_UCell",
  "IFN Response_UCell",
  "MAPK Signaling_UCell",
  "Naive_UCell",
  "NFKB Signaling_UCell",
  "Oxidative phosphorylation_UCell",
  "Pro-apoptosis_UCell",
  "Senescence_UCell",
  "Stress response_UCell",
  "TCR Signaling_UCell"
)

## 检查是否全部存在
missing_scores <- setdiff(
  score_columns,
  colnames(Tcell_seurat_obj@meta.data)
)

if(length(missing_scores) > 0){
  stop(
    "缺少以下UCell score列：",
    paste(missing_scores, collapse = ", ")
  )
}


## ============================================================================
## 5. Add response information and retain Blood CD8T only
## ============================================================================

df_allcell <- read.delim(
  "~/FUSCC-ESCC-neoadjuvant_thrapy/input/df_1216.tsv"
)

data_blood <- Tcell_seurat_obj@meta.data %>%
  
  rownames_to_column("cell_id") %>%
  
  left_join(
    df_allcell[, c("cell_id", "response_mpr")],
    by = "cell_id"
  ) %>%
  
  mutate(
    
    ## patient ID
    patient_id = str_extract(sample, "\\d+$"),
    
    ## tissue
    Tissue = if_else(
      str_detect(
        sample,
        regex("pbmc", ignore_case = TRUE)
      ),
      "Blood",
      "Tumor"
    ),
    
    ## response
    Response = case_when(
      response_mpr == 1 ~ "R",
      response_mpr == 0 ~ "NR",
      TRUE ~ NA_character_
    )
    
  ) %>%
  
  filter(
    Tissue == "Blood",
    !is.na(Response)
  ) %>%
  
  mutate(
    Response = factor(
      Response,
      levels = c("NR", "R")
    )
  )


## 检查血液细胞数
print(
  table(data_blood$Response)
)

## 检查患者数
print(
  data_blood %>%
    distinct(patient_id, Response) %>%
    count(Response)
)


## ============================================================================
## 6. Wide -> long
## ============================================================================

data_long <- data_blood %>%
  
  select(
    cell_id,
    patient_id,
    Response,
    all_of(score_columns)
  ) %>%
  
  pivot_longer(
    cols = all_of(score_columns),
    names_to = "Score_Type",
    values_to = "Score_Value"
  ) %>%
  
  mutate(
    
    Score_Type = str_remove(
      Score_Type,
      "_UCell$"
    ),
    
    Score_Type = str_replace(
      Score_Type,
      "Activation:Effector function",
      "Activation/Effector function"
    )
  ) %>%
  
  filter(
    !is.na(Score_Value)
  )


## ============================================================================
## 7. Set pathway order
## ============================================================================

score_levels <- c(
  "Naive",
  "Activation/Effector function",
  "Exhaustion",
  "TCR Signaling",
  "Cytotoxicity",
  "Cytokine/Cytokine receptor",
  "Chemokine/Chemokine receptor",
  "Senescence",
  "Anergy",
  "NFKB Signaling",
  "MAPK Signaling",
  "Adhesion",
  "IFN Response",
  "Oxidative phosphorylation",
  "Glycolysis",
  "Fatty acid metabolism",
  "Anti-apoptosis",
  "Pro-apoptosis",
  "Stress response"
)

data_long$Score_Type <- factor(
  data_long$Score_Type,
  levels = score_levels
)


## ============================================================================
## 8. Cell-level R vs NR statistics
## ============================================================================

stats_df <- data_long %>%
  
  group_by(Score_Type) %>%
  
  summarise(
    
    n_R = sum(Response == "R"),
    n_NR = sum(Response == "NR"),
    
    mean_R = mean(
      Score_Value[Response == "R"],
      na.rm = TRUE
    ),
    
    mean_NR = mean(
      Score_Value[Response == "NR"],
      na.rm = TRUE
    ),
    
    median_R = median(
      Score_Value[Response == "R"],
      na.rm = TRUE
    ),
    
    median_NR = median(
      Score_Value[Response == "NR"],
      na.rm = TRUE
    ),
    
    p_val = wilcox.test(
      Score_Value ~ Response
    )$p.value,
    
    .groups = "drop"
    
  ) %>%
  
  mutate(
    
    ## 与你原来气泡图保持一致：mean score的log2 fold change
    log2FC = log2(
      (mean_R + 1e-6) /
        (mean_NR + 1e-6)
    ),
    
    abs_log2FC = abs(log2FC),
    
    Direction = case_when(
      log2FC > 0 ~ "R higher",
      log2FC < 0 ~ "NR higher",
      TRUE ~ "No change"
    ),
    
    sig = p_val < 0.05,
    
    significance = case_when(
      p_val < 0.0001 ~ "****",
      p_val < 0.001  ~ "***",
      p_val < 0.01   ~ "**",
      p_val < 0.05   ~ "*",
      TRUE           ~ "ns"
    )
  )


## BH校正也同时计算，方便以后投稿时使用
stats_df$p_adj <- p.adjust(
  stats_df$p_val,
  method = "BH"
)

stats_df$FDR_sig <- stats_df$p_adj < 0.05


## 输出统计结果
write.csv(
  stats_df,
  "output/Blood_CD8T_UCell_R_vs_NR_statistics.csv",
  row.names = FALSE
)

print(
  stats_df %>%
    arrange(p_val)
)


## ============================================================================
## 9. Bubble heatmap
## ============================================================================

bubble_df <- stats_df %>%
  
  ## ------------------------------------------------------------
## 低信号通路过滤
##
## R组和NR组的median UCell score必须均 > 0
## 只要任意一组median = 0，该通路就不进入气泡图
## ------------------------------------------------------------
filter(
  median_R > 0,
  median_NR > 0
) %>%
  
  ## 如果仍然想去掉 Stress response，可以打开这一句
  ## filter(Score_Type != "Stress response") %>%
  
  mutate(
    
    Comparison = "R vs NR",
    
    Score_Type = factor(
      Score_Type,
      levels = rev(score_levels)
    ),
    
    Direction = factor(
      Direction,
      levels = c(
        "R higher",
        "NR higher"
      )
    )
  ) %>%
  
  ## ------------------------------------------------------------
## 去除 NA / Inf
## ------------------------------------------------------------
filter(
  !is.na(log2FC),
  is.finite(log2FC),
  !is.na(abs_log2FC),
  is.finite(abs_log2FC)
)


## ============================================================================
## 检查哪些通路被保留
## ============================================================================

print(
  bubble_df %>%
    select(
      Score_Type,
      mean_R,
      mean_NR,
      median_R,
      median_NR,
      log2FC,
      p_val,
      p_adj
    )
)


## ============================================================================
## 查看哪些通路因为 median = 0 被去掉
## ============================================================================

removed_pathways <- stats_df %>%
  filter(
    median_R <= 0 |
      median_NR <= 0
  ) %>%
  select(
    Score_Type,
    mean_R,
    mean_NR,
    median_R,
    median_NR,
    log2FC,
    p_val,
    p_adj
  )

print(removed_pathways)

write.csv(
  removed_pathways,
  "output/Blood_CD8T_UCell_removed_low_median_pathways.csv",
  row.names = FALSE
)


## ============================================================================
## Bubble plot
## ============================================================================

p_bubble <- ggplot(
  bubble_df,
  aes(
    x = Comparison,
    y = Score_Type
  )
) +
  
  ## 所有通过median过滤的通路
  geom_point(
    aes(
      size = abs_log2FC,
      color = Direction
    )
  ) +
  
  ## p < 0.05 加黑圈
  geom_point(
    data = bubble_df %>%
      filter(sig),
    
    aes(
      size = abs_log2FC
    ),
    
    shape = 21,
    fill = NA,
    color = "black",
    stroke = 0.45,
    show.legend = FALSE
  ) +
  
  ## 气泡大小
  scale_size_continuous(
    range = c(1, 3.5),
    name = "abs(log2FC)"
  ) +
  
  ## R高红色，NR高蓝色
  scale_color_manual(
    values = c(
      "R higher"  = "#CD534CFF",
      "NR higher" = "#003C67FF"
    ),
    name = "Difference"
  ) +
  
  ## 被过滤掉的pathway不会留下空行
  scale_y_discrete(
    drop = TRUE
  ) +
  
  labs(
    x = NULL,
    y = NULL
  ) +
  
  theme_bw() +
  
  theme(
    
    ## X轴
    axis.text.x = element_text(
      size = 6,
      face = "plain",
      color = "black"
    ),
    
    ## Y轴
    axis.text.y = element_text(
      size = 5.5,
      face = "plain",
      color = "black"
    ),
    
    axis.title = element_blank(),
    
    ## 网格
    panel.grid.major = element_line(
      color = "gray90",
      linetype = "dashed",
      linewidth = 0.25
    ),
    
    panel.grid.minor = element_blank(),
    
    ## 边框
    panel.border = element_rect(
      linewidth = 0.35,
      fill = NA
    ),
    
    ## 图例
    legend.position = "right",
    
    legend.key.size = unit(
      0.30,
      "cm"
    ),
    
    legend.text = element_text(
      size = 5
    ),
    
    legend.title = element_text(
      size = 5.5,
      hjust = 0.5
    ),
    
    legend.spacing.y = unit(
      0.05,
      "cm"
    ),
    
    legend.margin = margin(
      t = 0,
      r = 0,
      b = 0,
      l = 1
    ),
    
    plot.margin = margin(
      t = 3,
      r = 3,
      b = 3,
      l = 3,
      unit = "mm"
    )
  ) +
  
  guides(
    
    color = guide_legend(
      order = 1,
      title.position = "top",
      title.hjust = 0.5,
      override.aes = list(size = 2.5)
    ),
    
    size = guide_legend(
      order = 2,
      title.position = "top",
      title.hjust = 0.5
    )
  )


print(p_bubble)


ggsave(
  filename = "output/Blood_CD8T_UCell_bubble_R_vs_NR.pdf",
  plot = p_bubble,
  width = 8 / 2.54,
  height = 10 / 2.54,
  units = "in",
  device = cairo_pdf
)
## ============================================================================
## 10. Boxplots: all pathways
## ============================================================================

response_colors <- c(
  "NR" = "#003C67FF",
  "R"  = "#CD534CFF"
)


p_box_all <- ggplot(
  data_long,
  aes(
    x = Response,
    y = Score_Value,
    fill = Response
  )
) +
  
  geom_boxplot(
    width = 0.55,
    alpha = 0.85,
    outlier.shape = NA,
    linewidth = 0.35
  ) +
  
  ## 如果想同时显示小提琴图，可以把下面这段打开
  # geom_violin(
  #   alpha = 0.25,
  #   width = 0.8,
  #   trim = TRUE,
  #   color = NA
  # ) +
  
  facet_wrap(
    ~ Score_Type,
    ncol = 4,
    scales = "free_y"
  ) +
  
  scale_fill_manual(
    values = response_colors
  ) +
  
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif",
    size = 3
  ) +
  
  labs(
    x = NULL,
    y = "UCell score",
    title = "Blood CD8 T cells"
  ) +
  
  theme_pubr() +
  
  theme(
    
    plot.title = element_text(
      hjust = 0.5,
      size = 12,
      face = "bold"
    ),
    
    strip.background = element_blank(),
    
    strip.text = element_text(
      size = 7,
      face = "plain"
    ),
    
    axis.text.x = element_text(
      size = 8
    ),
    
    axis.text.y = element_text(
      size = 6
    ),
    
    axis.title.y = element_text(
      size = 8
    ),
    
    axis.line = element_line(
      linewidth = 0.3
    ),
    
    panel.grid = element_blank(),
    
    legend.position = "none"
  )


print(p_box_all)


ggsave(
  filename = "output/Blood_CD8T_UCell_Boxplot_All_R_vs_NR.pdf",
  plot = p_box_all,
  width = 16 / 2.54,
  height = 18 / 2.54
)


## ============================================================================
## 11. Significant pathways only
## ============================================================================

sig_pathways <- stats_df %>%
  
  filter(
    p_val < 0.05
  ) %>%
  
  pull(Score_Type) %>%
  
  as.character()


print(sig_pathways)


if(length(sig_pathways) > 0){
  
  data_sig <- data_long %>%
    filter(
      Score_Type %in% sig_pathways
    ) %>%
    droplevels()
  
  
  p_box_sig <- ggplot(
    data_sig,
    aes(
      x = Response,
      y = Score_Value,
      fill = Response
    )
  ) +
    
    geom_boxplot(
      width = 0.55,
      alpha = 0.85,
      outlier.shape = NA,
      linewidth = 0.4
    ) +
    
    facet_wrap(
      ~ Score_Type,
      ncol = 3,
      scales = "free_y"
    ) +
    
    scale_fill_manual(
      values = response_colors
    ) +
    
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      size = 3
    ) +
    
    labs(
      x = NULL,
      y = "UCell score",
      title = "Blood CD8 T cells: R vs NR"
    ) +
    
    theme_pubr() +
    
    theme(
      
      plot.title = element_text(
        hjust = 0.5,
        size = 12,
        face = "bold"
      ),
      
      strip.background = element_blank(),
      
      strip.text = element_text(
        size = 8
      ),
      
      axis.text = element_text(
        size = 8
      ),
      
      axis.title = element_text(
        size = 9
      ),
      
      legend.position = "none"
    )
  
  
  print(p_box_sig)
  
  
  ggsave(
    filename = "output/Blood_CD8T_UCell_Boxplot_Significant_R_vs_NR.pdf",
    plot = p_box_sig,
    width = 12 / 2.54,
    height = max(
      6,
      ceiling(length(sig_pathways) / 3) * 4
    ) / 2.54
  )
  
}


## ============================================================================
## 12. Optional: separately plot Naive / Exhaustion / Cytotoxicity
## ============================================================================

selected_scores <- c(
  "Naive",
  "Exhaustion",
  "Cytotoxicity"
)

data_selected <- data_long %>%
  
  filter(
    Score_Type %in% selected_scores
  ) %>%
  
  mutate(
    Score_Type = factor(
      Score_Type,
      levels = selected_scores
    )
  )


p_box_selected <- ggplot(
  data_selected,
  aes(
    x = Response,
    y = Score_Value,
    fill = Response
  )
) +
  
  geom_boxplot(
    width = 0.55,
    alpha = 0.85,
    outlier.shape = NA,
    linewidth = 0.4
  ) +
  
  facet_wrap(
    ~ Score_Type,
    nrow = 1,
    scales = "free_y"
  ) +
  
  scale_fill_manual(
    values = response_colors
  ) +
  
  stat_compare_means(
    method = "wilcox.test",
    label = "p.signif",
    size = 4
  ) +
  
  labs(
    x = NULL,
    y = "UCell score"
  ) +
  
  theme_pubr() +
  
  theme(
    
    strip.background = element_blank(),
    
    strip.text = element_text(
      size = 11,
      face = "bold"
    ),
    
    axis.text = element_text(
      size = 10
    ),
    
    axis.title = element_text(
      size = 11
    ),
    
    legend.position = "none"
  )


print(p_box_selected)


ggsave(
  filename = "output/Blood_CD8T_UCell_Boxplot_Naive_Exhaustion_Cytotoxicity.pdf",
  plot = p_box_selected,
  width = 12 / 2.54,
  height = 5 / 2.54
)

###############################################################################
## END
###############################################################################

#------------ 2-2.Post-Tx blood CD8+T  R vs NR DEG+ORA+GSEA -------------------#

###############################################################################
## 0. Packages
###############################################################################

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(readr)

library(ggplot2)
library(ggpubr)
library(ggrepel)
library(patchwork)

## enrichment
library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(enrichplot)

## 创建输出文件夹
dir.create(
  "output/Blood_CD8T_RvsNR_transcriptome",
  showWarnings = FALSE,
  recursive = TRUE
)

outdir <- "output/Blood_CD8T_RvsNR_transcriptome"


###############################################################################
## 1. Load CD8T object
###############################################################################

Tcell_seurat_obj <- readRDS(
  "RData/CD8T_reanno.rds"
)

Tcell_seurat_obj <- UpdateSeuratObject(
  Tcell_seurat_obj
)

DefaultAssay(
  Tcell_seurat_obj
) <- "RNA"


###############################################################################
## 2. Add R / NR information
###############################################################################

df_allcell <- read.delim(
  "~/FUSCC-ESCC-neoadjuvant_thrapy/input/df_1216.tsv"
)


## 根据cell_id匹配response_mpr
Tcell_seurat_obj$response_mpr <- df_allcell$response_mpr[
  match(
    colnames(Tcell_seurat_obj),
    df_allcell$cell_id
  )
]


Tcell_seurat_obj$Response <- case_when(
  Tcell_seurat_obj$response_mpr == 1 ~ "R",
  Tcell_seurat_obj$response_mpr == 0 ~ "NR",
  TRUE ~ NA_character_
)


###############################################################################
## 3. Extract post-treatment Blood CD8 T cells
###############################################################################

blood_cells <- colnames(
  Tcell_seurat_obj
)[
  str_detect(
    Tcell_seurat_obj$sample,
    regex(
      "pbmc",
      ignore_case = TRUE
    )
  ) &
    !is.na(
      Tcell_seurat_obj$Response
    )
]


blood_CD8 <- subset(
  Tcell_seurat_obj,
  cells = blood_cells
)


## 检查
print(blood_CD8)

print(
  table(
    blood_CD8$Response
  )
)

## 患者数
blood_meta <- blood_CD8@meta.data %>%
  rownames_to_column(
    "cell_id"
  ) %>%
  mutate(
    patient_id = str_extract(
      sample,
      "\\d+$"
    )
  )

print(
  blood_meta %>%
    distinct(
      patient_id,
      Response
    ) %>%
    count(
      Response
    )
)


###############################################################################
## 4. Normalize Blood CD8 separately
###############################################################################

DefaultAssay(
  blood_CD8
) <- "RNA"


blood_CD8 <- NormalizeData(
  object = blood_CD8,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)


###############################################################################
## 5. Remove unwanted genes
###############################################################################

all_genes <- rownames(
  blood_CD8
)


## ---------------------------------------------------------------------------
## 5.1 Manually excluded genes
## ---------------------------------------------------------------------------

specific_genes_to_remove <- c(
  "MALAT1",
  "FOS",
  "FOSB",
  "ATF3",
  "JUN",
  "JUNB",
  "JUND",
  "DNAJB1",
  "DNAJA1",
  "ZFP36",
  "ZFP36L1",
  "ZFP36L2",
  "BTG1",
  "BTG2",
  "TALAM1"
)


## ---------------------------------------------------------------------------
## 5.2 Pattern-based filtering
## ---------------------------------------------------------------------------
patterns_to_remove <- paste(c(
  "^LINC",
  "^ENSG",
  "^MT-",
  "^RPS",
  "^RPL",
  "^HSP",
  "^KRT",
  
  ## TCR rearrangement genes
  "^TRAV",
  "^TRAJ",
  "^TRBV",
  "^TRBJ",
  "^TRGV",
  "^TRGJ",
  "^TRDV",
  "^TRDJ"
), collapse = "|")

genes_pattern_match <- grep(
  patterns_to_remove,
  all_genes,
  value = TRUE
)


genes_to_remove <- unique(
  c(
    specific_genes_to_remove,
    genes_pattern_match
  )
)


genes_to_remove <- intersect(
  genes_to_remove,
  all_genes
)


genes_to_keep <- setdiff(
  all_genes,
  genes_to_remove
)


cat(
  "Total genes:",
  length(all_genes),
  "\n"
)

cat(
  "Genes removed:",
  length(genes_to_remove),
  "\n"
)

cat(
  "Genes retained:",
  length(genes_to_keep),
  "\n"
)


## 保存删除基因，方便以后Methods追溯
write.csv(
  data.frame(
    gene = genes_to_remove
  ),
  file.path(
    outdir,
    "Excluded_genes.csv"
  ),
  row.names = FALSE
)


## ---------------------------------------------------------------------------
## 5.3 Filter object
## ---------------------------------------------------------------------------

blood_CD8_filtered <- blood_CD8[
  genes_to_keep,
]


###############################################################################
## 6. Differential expression: R vs NR
###############################################################################

Idents(
  blood_CD8_filtered
) <- "Response"


## 确认方向
print(
  table(
    Idents(
      blood_CD8_filtered
    )
  )
)


## ident.1 = R
## ident.2 = NR
##
## avg_log2FC > 0 : R higher
## avg_log2FC < 0 : NR higher

de_results <- FindMarkers(
  object = blood_CD8_filtered,
  ident.1 = "R",
  ident.2 = "NR",
  logfc.threshold = 0,
  min.pct = 0.1,
  test.use = "t",
  only.pos = FALSE
)


de_results <- de_results %>%
  rownames_to_column(
    "gene"
  )


## 保存完整DEG
write.csv(
  de_results,
  file.path(
    outdir,
    "Blood_CD8T_R_vs_NR_all_DEG.csv"
  ),
  row.names = FALSE
)


###############################################################################
## 7. DEG classification
###############################################################################

## enrichment DEG cutoff
fc_cutoff <- 0.25
fdr_cutoff <- 0.05


de_results <- de_results %>%
  
  mutate(
    
    DEG_status = case_when(
      
      p_val_adj < fdr_cutoff &
        avg_log2FC > fc_cutoff ~
        "R-up",
      
      p_val_adj < fdr_cutoff &
        avg_log2FC < -fc_cutoff ~
        "NR-up",
      
      TRUE ~
        "NS"
    )
  )


print(
  table(
    de_results$DEG_status
  )
)


###############################################################################
## 8. Export R-up / NR-up
###############################################################################

R_up <- de_results %>%
  
  filter(
    p_val_adj < fdr_cutoff,
    avg_log2FC > fc_cutoff
  ) %>%
  
  arrange(
    desc(avg_log2FC)
  )


NR_up <- de_results %>%
  
  filter(
    p_val_adj < fdr_cutoff,
    avg_log2FC < -fc_cutoff
  ) %>%
  
  arrange(
    avg_log2FC
  )


write.csv(
  R_up,
  file.path(
    outdir,
    "Blood_CD8T_R_up_DEG.csv"
  ),
  row.names = FALSE
)


write.csv(
  NR_up,
  file.path(
    outdir,
    "Blood_CD8T_NR_up_DEG.csv"
  ),
  row.names = FALSE
)


cat(
  "R-up DEG:",
  nrow(R_up),
  "\n"
)

cat(
  "NR-up DEG:",
  nrow(NR_up),
  "\n"
)


###############################################################################
## 9. Volcano plot
###############################################################################

## 避免p_adj = 0导致 -log10 = Inf
min_nonzero_padj <- min(
  de_results$p_val_adj[
    de_results$p_val_adj > 0
  ],
  na.rm = TRUE
)


de_results <- de_results %>%
  
  mutate(
    
    plot_padj = case_when(
      
      p_val_adj == 0 ~
        min_nonzero_padj / 10,
      
      TRUE ~
        p_val_adj
    ),
    
    neg_log10_padj =
      -log10(
        plot_padj
      )
  )

###############################################################################
## 9.1 Select top 10 genes from R-up and NR-up separately
## 条件：
## R-up:  avg_log2FC >  0.5 & FDR < 0.05
## NR-up: avg_log2FC < -0.5 & FDR < 0.05
## 各自按 adjusted P value 取前10
###############################################################################

## R-up top 10
top10_R_label <- de_results %>%
  
  filter(
    p_val_adj < 0.05,
    avg_log2FC > 0.5
  ) %>%
  
  arrange(
    p_val_adj,
    desc(avg_log2FC)
  ) %>%
  
  slice_head(
    n = 10
  ) %>%
  
  pull(gene)


## NR-up top 10
top10_NR_label <- de_results %>%
  
  filter(
    p_val_adj < 0.05,
    avg_log2FC < -0.5
  ) %>%
  
  arrange(
    p_val_adj,
    avg_log2FC
  ) %>%
  
  slice_head(
    n = 10
  ) %>%
  
  pull(gene)


## 合并最终需要标记的基因
top_label_genes <- unique(
  c(
    top10_R_label,
    top10_NR_label
  )
)


## 加入label
de_results_final <- de_results %>%
  
  mutate(
    label_gene = ifelse(
      gene %in% top_label_genes,
      gene,
      NA_character_
    )
  )


## 查看最终标记结果
labelled_genes <- de_results_final %>%
  
  filter(
    !is.na(label_gene)
  ) %>%
  
  select(
    gene,
    avg_log2FC,
    p_val,
    p_val_adj,
    DEG_status
  ) %>%
  
  mutate(
    Label_group = ifelse(
      avg_log2FC > 0,
      "R-up Top10",
      "NR-up Top10"
    )
  ) %>%
  
  arrange(
    Label_group,
    p_val_adj
  )


print(labelled_genes)


## 分别看看两边的Top10
cat("\nR-up Top10:\n")
print(
  labelled_genes %>%
    filter(Label_group == "R-up Top10")
)

cat("\nNR-up Top10:\n")
print(
  labelled_genes %>%
    filter(Label_group == "NR-up Top10")
)


## 可选：保存
write.csv(
  labelled_genes,
  file.path(
    outdir,
    "Blood_CD8T_volcano_R_NR_top10_labelled_genes.csv"
  ),
  row.names = FALSE
)


###############################################################################
## 9.2 Volcano
###############################################################################

volcano_colors <- c(
  "NR-up" = "#003C67FF",
  "NS"    = "grey80",
  "R-up"  = "#CD534CFF"
)


p_volcano <- ggplot(
  de_results_final,
  aes(
    x = avg_log2FC,
    y = neg_log10_padj
  )
) +
  
  ## points
  geom_point(
    aes(
      color = DEG_status
    ),
    size = 1.1,
    alpha = 0.85
  ) +
  
  ## FC threshold
  geom_vline(
    xintercept = c(
      -fc_cutoff,
      fc_cutoff
    ),
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.4
  ) +
  
  ## FDR threshold
  geom_hline(
    yintercept = -log10(
      fdr_cutoff
    ),
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.4
  ) +
  
  ## gene labels
  geom_text_repel(
    aes(
      label = label_gene
    ),
    size = 3.5,
    fontface = "italic",
    max.overlaps = Inf,
    box.padding = 0.4,
    point.padding = 0.25,
    segment.size = 0.25,
    min.segment.length = 0
  ) +
  
  scale_color_manual(
    values = volcano_colors,
    breaks = c(
      "R-up",
      "NR-up",
      "NS"
    ),
    labels = c(
      "R-up",
      "NR-up",
      "NS"
    )
  ) +
  
  labs(
    title = "Post-treatment Blood CD8 T cells",
    x = expression(
      Log[2]~Fold~Change~"(R / NR)"
    ),
    y = expression(
      -Log[10]~adjusted~italic(P)
    ),
    color = NULL
  ) +
  
  theme_pubr() +
  
  theme(
    
    plot.title = element_text(
      hjust = 0.5,
      size = 14,
      face = "bold"
    ),
    
    axis.text = element_text(
      size = 11,
      color = "black"
    ),
    
    axis.title = element_text(
      size = 12
    ),
    
    axis.line = element_line(
      linewidth = 0.5
    ),
    
    legend.position = "top",
    
    legend.text = element_text(
      size = 10
    ),
    
    panel.grid = element_blank()
  )


print(
  p_volcano
)


ggsave(
  file.path(
    outdir,
    "Blood_CD8T_R_vs_NR_volcano.pdf"
  ),
  plot = p_volcano,
  width = 7,
  height = 6
)

###############################################################################
## 9.3 Top 30 R-up + Top 30 NR-up DEG barplot
## adjusted P < 0.05
## ranked by fold change
###############################################################################

## ============================================================================
## 1. Select Top 30 R-up
## ============================================================================

top30_R <- de_results %>%
  
  filter(
    p_val_adj < 0.05,
    avg_log2FC > 0
  ) %>%
  
  arrange(
    desc(avg_log2FC)
  ) %>%
  
  slice_head(
    n = 30
  ) %>%
  
  mutate(
    Group = "R-up"
  )


## ============================================================================
## 2. Select Top 30 NR-up
## ============================================================================

top30_NR <- de_results %>%
  
  filter(
    p_val_adj < 0.05,
    avg_log2FC < 0
  ) %>%
  
  ## 最负的FC = NR升高最明显
  arrange(
    avg_log2FC
  ) %>%
  
  slice_head(
    n = 30
  ) %>%
  
  mutate(
    Group = "NR-up"
  )


## ============================================================================
## 3. Arrange plotting order
##
## R-up：
##   FC最大 -> 接近0
##
## NR-up：
##   接近0 -> FC最负
##
## 这样和你给的示例一致
## ============================================================================

top30_R_plot <- top30_R %>%
  arrange(
    desc(avg_log2FC)
  )


top30_NR_plot <- top30_NR %>%
  arrange(
    desc(avg_log2FC)
  )


plot_df <- bind_rows(
  top30_R_plot,
  top30_NR_plot
)


## 设置gene顺序
plot_df$gene <- factor(
  plot_df$gene,
  levels = plot_df$gene
)


## 设置group顺序
plot_df$Group <- factor(
  plot_df$Group,
  levels = c(
    "R-up",
    "NR-up"
  )
)


###############################################################################
## 4. Check selected genes
###############################################################################

print(
  plot_df %>%
    select(
      gene,
      avg_log2FC,
      p_val_adj,
      Group
    )
)


write.csv(
  plot_df,
  file.path(
    outdir,
    "Blood_CD8T_Top30_Rup_Top30_NRup_DEG.csv"
  ),
  row.names = FALSE
)


###############################################################################
## 5. Plot
###############################################################################

p_deg_bar <- ggplot(
  plot_df,
  aes(
    x = gene,
    y = avg_log2FC,
    fill = Group
  )
) +
  
  geom_col(
    width = 0.92
  ) +
  
  ## 0线
  geom_hline(
    yintercept = 0,
    linewidth = 0.4,
    color = "black"
  ) +
  
  ## 类似你给的示例：R蓝、NR橙
  scale_fill_manual(
    values = c(
      "R-up"  = "#4C6FB1",
      "NR-up" = "#F2A900"
    ),
    labels = c(
      "R-up"  = "R-up",
      "NR-up" = "NR-up"
    )
  ) +
  
  labs(
    title = "Differentially expressed genes",
    x = NULL,
    y = expression(
      Log[2]~"(fold change)"
    ),
    fill = NULL
  ) +
  
  theme_classic() +
  
  theme(
    
    ## 标题
    plot.title = element_text(
      size = 12,
      hjust = 0.5,
      face = "plain"
    ),
    
    ## X轴基因名
    axis.text.x = element_text(
      angle = 70,
      hjust = 1,
      vjust = 1,
      size = 6,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 9,
      color = "black"
    ),
    
    axis.title.y = element_text(
      size = 10
    ),
    
    axis.line = element_line(
      linewidth = 0.4
    ),
    
    axis.ticks.x = element_blank(),
    
    ## legend
    legend.position = "right",
    
    legend.text = element_text(
      size = 9
    ),
    
    legend.key.size = unit(
      0.35,
      "cm"
    ),
    
    ## margin
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 8,
      l = 5,
      unit = "mm"
    )
  )


print(p_deg_bar)


###############################################################################
## 6. Save
###############################################################################

ggsave(
  filename = file.path(
    outdir,
    "Blood_CD8T_Top30_Rup_Top30_NRup_DEG_barplot.pdf"
  ),
  plot = p_deg_bar,
  width = 10,
  height = 4.5
)

###############################################################################
###############################################################################
## 10. Gene ID conversion for enrichment
###############################################################################
###############################################################################

## 所有被FindMarkers实际检验到的gene
tested_genes <- unique(
  de_results$gene
)


gene_conversion <- bitr(
  tested_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)


write.csv(
  gene_conversion,
  file.path(
    outdir,
    "SYMBOL_to_ENTREZID.csv"
  ),
  row.names = FALSE
)


## 加入DEG结果
de_entrez <- de_results %>%
  
  inner_join(
    gene_conversion,
    by = c(
      "gene" = "SYMBOL"
    )
  )


## ORA background
universe_entrez <- unique(
  gene_conversion$ENTREZID
)


## R-up
R_up_entrez <- de_entrez %>%
  
  filter(
    p_val_adj < fdr_cutoff,
    avg_log2FC > fc_cutoff
  ) %>%
  
  pull(
    ENTREZID
  ) %>%
  
  unique()


## NR-up
NR_up_entrez <- de_entrez %>%
  
  filter(
    p_val_adj < fdr_cutoff,
    avg_log2FC < -fc_cutoff
  ) %>%
  
  pull(
    ENTREZID
  ) %>%
  
  unique()


cat(
  "R-up mapped ENTREZ genes:",
  length(R_up_entrez),
  "\n"
)

cat(
  "NR-up mapped ENTREZ genes:",
  length(NR_up_entrez),
  "\n"
)


###############################################################################
###############################################################################
## 11. GO-BP ORA
###############################################################################
###############################################################################

go_R <- enrichGO(
  gene = R_up_entrez,
  universe = universe_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)


go_NR <- enrichGO(
  gene = NR_up_entrez,
  universe = universe_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)


write.csv(
  as.data.frame(go_R),
  file.path(
    outdir,
    "ORA_GO_BP_R_up.csv"
  ),
  row.names = FALSE
)


write.csv(
  as.data.frame(go_NR),
  file.path(
    outdir,
    "ORA_GO_BP_NR_up.csv"
  ),
  row.names = FALSE
)


###############################################################################
## 11.1 GO dotplot
###############################################################################

if(
  nrow(as.data.frame(go_R)) > 0
){
  
  p_go_R <- dotplot(
    go_R,
    showCategory = 15,
    title = "GO-BP: R-up"
  )
  
  print(
    p_go_R
  )
  
  ggsave(
    file.path(
      outdir,
      "ORA_GO_BP_R_up.pdf"
    ),
    p_go_R,
    width = 8,
    height = 6
  )
}


if(
  nrow(as.data.frame(go_NR)) > 0
){
  
  p_go_NR <- dotplot(
    go_NR,
    showCategory = 15,
    title = "GO-BP: NR-up"
  )
  
  print(
    p_go_NR
  )
  
  ggsave(
    file.path(
      outdir,
      "ORA_GO_BP_NR_up.pdf"
    ),
    p_go_NR,
    width = 8,
    height = 6
  )
}


###############################################################################
###############################################################################
## 12. KEGG ORA
###############################################################################
###############################################################################

kegg_R <- enrichKEGG(
  gene = R_up_entrez,
  universe = universe_entrez,
  organism = "hsa",
  keyType = "ncbi-geneid",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.20,
  minGSSize = 10,
  maxGSSize = 500
)


kegg_NR <- enrichKEGG(
  gene = NR_up_entrez,
  universe = universe_entrez,
  organism = "hsa",
  keyType = "ncbi-geneid",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.20,
  minGSSize = 10,
  maxGSSize = 500
)


## 转成symbol方便输出
kegg_R <- setReadable(
  kegg_R,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID"
)


kegg_NR <- setReadable(
  kegg_NR,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID"
)


write.csv(
  as.data.frame(kegg_R),
  file.path(
    outdir,
    "ORA_KEGG_R_up.csv"
  ),
  row.names = FALSE
)


write.csv(
  as.data.frame(kegg_NR),
  file.path(
    outdir,
    "ORA_KEGG_NR_up.csv"
  ),
  row.names = FALSE
)


if(
  nrow(as.data.frame(kegg_R)) > 0
){
  
  p_kegg_R <- dotplot(
    kegg_R,
    showCategory = 15,
    title = "KEGG: R-up"
  )
  
  ggsave(
    file.path(
      outdir,
      "ORA_KEGG_R_up.pdf"
    ),
    p_kegg_R,
    width = 8,
    height = 6
  )
}


if(
  nrow(as.data.frame(kegg_NR)) > 0
){
  
  p_kegg_NR <- dotplot(
    kegg_NR,
    showCategory = 15,
    title = "KEGG: NR-up"
  )
  
  ggsave(
    file.path(
      outdir,
      "ORA_KEGG_NR_up.pdf"
    ),
    p_kegg_NR,
    width = 8,
    height = 6
  )
}


###############################################################################
###############################################################################
## 13. Reactome ORA
###############################################################################
###############################################################################

reactome_R <- enrichPathway(
  gene = R_up_entrez,
  universe = universe_entrez,
  organism = "human",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.20,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)


reactome_NR <- enrichPathway(
  gene = NR_up_entrez,
  universe = universe_entrez,
  organism = "human",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.20,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)


write.csv(
  as.data.frame(reactome_R),
  file.path(
    outdir,
    "ORA_Reactome_R_up.csv"
  ),
  row.names = FALSE
)


write.csv(
  as.data.frame(reactome_NR),
  file.path(
    outdir,
    "ORA_Reactome_NR_up.csv"
  ),
  row.names = FALSE
)


if(
  nrow(as.data.frame(reactome_R)) > 0
){
  
  p_reactome_R <- dotplot(
    reactome_R,
    showCategory = 15,
    title = "Reactome: R-up"
  )
  
  ggsave(
    file.path(
      outdir,
      "ORA_Reactome_R_up.pdf"
    ),
    p_reactome_R,
    width = 8,
    height = 6
  )
}


if(
  nrow(as.data.frame(reactome_NR)) > 0
){
  
  p_reactome_NR <- dotplot(
    reactome_NR,
    showCategory = 15,
    title = "Reactome: NR-up"
  )
  
  ggsave(
    file.path(
      outdir,
      "ORA_Reactome_NR_up.pdf"
    ),
    p_reactome_NR,
    width = 8,
    height = 6
  )
}


###############################################################################
###############################################################################
## 14. Prepare ranked gene list for GSEA
###############################################################################
###############################################################################

## 一个ENTREZ可能对应多个symbol
## 保留 |logFC| 最大的gene
gsea_df <- de_entrez %>%
  
  filter(
    !is.na(avg_log2FC),
    !is.na(ENTREZID)
  ) %>%
  
  arrange(
    desc(
      abs(
        avg_log2FC
      )
    )
  ) %>%
  
  distinct(
    ENTREZID,
    .keep_all = TRUE
  )


geneList <- gsea_df$avg_log2FC

names(
  geneList
) <- gsea_df$ENTREZID


geneList <- sort(
  geneList,
  decreasing = TRUE
)


## 检查
head(
  geneList
)

tail(
  geneList
)


###############################################################################
###############################################################################
## 15. GO-BP GSEA
###############################################################################
###############################################################################

gsea_go <- gseGO(
  geneList = geneList,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = FALSE,
  eps = 0
)


write.csv(
  as.data.frame(gsea_go),
  file.path(
    outdir,
    "GSEA_GO_BP_all.csv"
  ),
  row.names = FALSE
)


###############################################################################
###############################################################################
## 16. KEGG GSEA
###############################################################################
###############################################################################

gsea_kegg <- gseKEGG(
  geneList = geneList,
  organism = "hsa",
  keyType = "ncbi-geneid",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = FALSE,
  eps = 0
)


write.csv(
  as.data.frame(gsea_kegg),
  file.path(
    outdir,
    "GSEA_KEGG_all.csv"
  ),
  row.names = FALSE
)


###############################################################################
###############################################################################
## 17. Reactome GSEA
###############################################################################
###############################################################################

gsea_reactome <- gsePathway(
  geneList = geneList,
  organism = "human",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  verbose = FALSE
)


write.csv(
  as.data.frame(gsea_reactome),
  file.path(
    outdir,
    "GSEA_Reactome_all.csv"
  ),
  row.names = FALSE
)


###############################################################################
###############################################################################
## 18. Custom GSEA dotplot function
##
## NES > 0 = R enriched
## NES < 0 = NR enriched
###############################################################################
###############################################################################

plot_gsea_result <- function(
    gsea_object,
    database_name,
    top_n = 10
){
  
  df <- as.data.frame(
    gsea_object
  )
  
  
  ## FDR significant only
  df_sig <- df %>%
    
    filter(
      !is.na(p.adjust),
      p.adjust < 0.05
    )
  
  
  if(
    nrow(df_sig) == 0
  ){
    
    message(
      paste0(
        database_name,
        ": no FDR < 0.05 pathways."
      )
    )
    
    return(
      NULL
    )
  }
  
  
  ## R enriched
  top_R <- df_sig %>%
    
    filter(
      NES > 0
    ) %>%
    
    arrange(
      p.adjust,
      desc(NES)
    ) %>%
    
    slice_head(
      n = top_n
    )
  
  
  ## NR enriched
  top_NR <- df_sig %>%
    
    filter(
      NES < 0
    ) %>%
    
    arrange(
      p.adjust,
      NES
    ) %>%
    
    slice_head(
      n = top_n
    )
  
  
  plot_df <- bind_rows(
    top_R,
    top_NR
  ) %>%
    
    mutate(
      
      Enriched_in = ifelse(
        NES > 0,
        "R",
        "NR"
      ),
      
      minus_log10_FDR =
        -log10(
          p.adjust
        ),
      
      Description = factor(
        Description,
        levels = rev(
          unique(
            Description
          )
        )
      )
    )
  
  
  p <- ggplot(
    plot_df,
    aes(
      x = NES,
      y = Description
    )
  ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey50",
      linewidth = 0.4
    ) +
    
    geom_point(
      aes(
        size = setSize,
        color = Enriched_in
      )
    ) +
    
    scale_color_manual(
      values = c(
        "R" = "#CD534CFF",
        "NR" = "#003C67FF"
      )
    ) +
    
    labs(
      title = database_name,
      x = "Normalized enrichment score (NES)",
      y = NULL,
      size = "Gene set size",
      color = "Enriched in"
    ) +
    
    theme_pubr() +
    
    theme(
      
      plot.title = element_text(
        hjust = 0.5,
        size = 12,
        face = "bold"
      ),
      
      axis.text.y = element_text(
        size = 8,
        color = "black"
      ),
      
      axis.text.x = element_text(
        size = 9,
        color = "black"
      ),
      
      axis.title.x = element_text(
        size = 10
      ),
      
      legend.position = "right"
    )
  
  
  return(
    p
  )
}


###############################################################################
## 18.1 GO GSEA plot
###############################################################################

p_gsea_go <- plot_gsea_result(
  gsea_go,
  database_name = "GO Biological Process",
  top_n = 10
)


if(
  !is.null(p_gsea_go)
){
  
  ggsave(
    file.path(
      outdir,
      "GSEA_GO_BP_dotplot.pdf"
    ),
    p_gsea_go,
    width = 9,
    height = 7
  )
}


###############################################################################
## 18.2 KEGG GSEA plot
###############################################################################

p_gsea_kegg <- plot_gsea_result(
  gsea_kegg,
  database_name = "KEGG",
  top_n = 10
)


if(
  !is.null(p_gsea_kegg)
){
  
  ggsave(
    file.path(
      outdir,
      "GSEA_KEGG_dotplot.pdf"
    ),
    p_gsea_kegg,
    width = 9,
    height = 7
  )
}


###############################################################################
## 18.3 Reactome GSEA plot
###############################################################################

p_gsea_reactome <- plot_gsea_result(
  gsea_reactome,
  database_name = "Reactome",
  top_n = 10
)


if(
  !is.null(p_gsea_reactome)
){
  
  ggsave(
    file.path(
      outdir,
      "GSEA_Reactome_dotplot.pdf"
    ),
    p_gsea_reactome,
    width = 9,
    height = 7
  )
}


###############################################################################
###############################################################################
## 19. Export FDR-significant GSEA pathways separately
###############################################################################
###############################################################################

write.csv(
  as.data.frame(gsea_go) %>%
    filter(
      p.adjust < 0.05
    ) %>%
    arrange(
      desc(NES)
    ),
  
  file.path(
    outdir,
    "GSEA_GO_BP_FDR005.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  as.data.frame(gsea_kegg) %>%
    filter(
      p.adjust < 0.05
    ) %>%
    arrange(
      desc(NES)
    ),
  
  file.path(
    outdir,
    "GSEA_KEGG_FDR005.csv"
  ),
  
  row.names = FALSE
)


write.csv(
  as.data.frame(gsea_reactome) %>%
    filter(
      p.adjust < 0.05
    ) %>%
    arrange(
      desc(NES)
    ),
  
  file.path(
    outdir,
    "GSEA_Reactome_FDR005.csv"
  ),
  
  row.names = FALSE
)


###############################################################################
## END
###############################################################################