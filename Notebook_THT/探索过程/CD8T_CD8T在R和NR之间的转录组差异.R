#####目录
##1 把T细胞的h5ad文件转换为Seurat对象
##2 Ttr pre/on/post R_vs_NR DEG
##3 overall/pre/on/post Ttr vs 非肿瘤特异性Tem/Teff DEG

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")
.libPaths(c('~/R/x86_64-pc-linux-gnu-library/4.4',
            '/refdir/Rlib',
            '/usr/local/lib/R/library',
            '~/R/x86_64-pc-linux-gnu-library/4.4'))


##### loading pkgs
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(tibble) # 用于 rownames_to_column
library(readr)
library(tidyr)
library(reticulate)
library(sceasy)

#############################################################################
use_condaenv("sc_infercnv")
sceasy::convertFormat(
  obj = "RData/CD8T_reanno.h5ad", ##真的坑，这个obj参数需要给他文件路径而不是obj 
  from = "anndata",
  to = "seurat",
  outFile = "RData/CD8T_reanno.rds"
)
Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds")
print(Tcell_seurat_obj)

##先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

#############################################################################
# Part 2. CD8T pre/on/post R_vs_NR DEG
#############################################################################
df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
wlh_long <- wlh_db %>%
  pivot_longer(everything(), names_to = "WLH__CD8T_anno", values_to = "gene") %>%
  filter(!is.na(gene)) %>%  # 去除空值
  distinct(gene, .keep_all = TRUE) # 去重：如果一个基因属于多个分类，这里默认保留第一个。
  
### 1. 添加 Metadata (MPR 和 Stage)
# A. 添加 MPR 信息
Tcell_seurat_obj$MPR <- df_clin$MPR[match(Tcell_seurat_obj$patient_id, df_clin$patient_id)]

# B. 添加 Stage 信息
meta_data <- Tcell_seurat_obj@meta.data
meta_data$Stage <- dplyr::case_when(
  grepl("preC1", meta_data$sample) ~ "Pre",
  grepl("preC2", meta_data$sample) ~ "On",
  grepl("op", meta_data$sample) ~ "Post",
  TRUE ~ NA_character_ # 如果都不匹配，设为 NA
)
Tcell_seurat_obj$Stage <- meta_data$Stage



###########################Pre################################################
### 2. 取出子集 (肿瘤内，MPR不为NA  & Stage为pre)
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  subset = (!is.na(MPR)) & (Stage == "Pre") & (sample_group!="pbmc_op")
)

# 检查一下提取后的细胞数
print(paste("子集细胞数量:", ncol(sub_seurat)))
print(table(sub_seurat$MPR)) # 查看两组细胞数量

### 2.5 过滤特定基因 (在 FindMarkers 之前执行)
all_genes <- rownames(sub_seurat)
# --- 定义要移除的基因列表 ---
specific_genes_to_remove <- c("MALAT1", "FOS", "FOSB", "ATF3", "JUN", "JUNB","JUND","DNAJB1", "DNAJA1", "ZFP36", "ZFP36L1", "ZFP36L2", "BTG1", "BTG2", "TALAM1")
patterns_to_remove <- paste(c(
  "^LINC",  # LINC开头
  "^ENSG",  # ENSG开头 (Ensembl ID)
  "^MT-",    # MT开头 (线粒体)
  "^RPS",   # RPS开头 (核糖体小亚基)
  "^RPL",   # RPL开头 (核糖体大亚基)
  "^HSP",    # HSP开头 (热休克蛋白)
  "^KRT"
), collapse = "|")
genes_pattern_match <- grep(patterns_to_remove, all_genes, value = TRUE)
genes_to_remove <- unique(c(specific_genes_to_remove, genes_pattern_match))
genes_to_remove <- intersect(genes_to_remove, all_genes)
cat("总基因数:", length(all_genes), "\n")
cat("计划移除的基因数:", length(genes_to_remove), "\n")
# 可以查看一下前几个移除的基因，确认没有误删重要基因
print(head(genes_to_remove, 20))
genes_to_keep <- setdiff(all_genes, genes_to_remove)

# 对 Seurat 对象进行行（基因）取子集
sub_seurat_filtered <- sub_seurat[genes_to_keep, ]

# --- 接下来的差异分析使用 sub_seurat_filtered ---

Idents(sub_seurat_filtered) <- "MPR"

### 3. 差异基因分析 (MPR==1 vs MPR==0)

# 设置默认的一份为 MPR
Idents(sub_seurat_filtered) <- "MPR"
# ident.1 是实验组(Responders, 1), ident.2 是对照组(Non-responders, 0)
# test.use = 't' (t-test)
# logfc.threshold = 0 (为了画图保留所有基因，如果只要显著基因可设为 0.25)
de_results <- FindMarkers(
  sub_seurat_filtered, 
  ident.1 = "1",  # MPR == 1
  ident.2 = "0",  # MPR == 0
  logfc.threshold = 0, 
  test.use = 't',
  min.pct = 0.1   # 建议加上最小表达比例，加快计算速度
)
# 将行名(基因名)转换为数据框的一列，方便 ggplot 使用
de_results <- de_results %>% 
  rownames_to_column("rowname")

### 4. 绘图 (参考你的代码风格)

# 为了避免标签过多挤在一起，这里简单定义一个 label 列
# 只标记显著且 LogFC 绝对值较大的基因（可根据需要调整）
de_results <- de_results %>%
  mutate(label_gene = ifelse(p_val_adj <= 0.05 & abs(avg_log2FC) > 0.5, rowname, NA))
# 再从里面挑选有生物学意义的
de_results_annotated <- de_results %>%
  left_join(wlh_long, by = c("rowname" = "gene"))
# IFN response和Activation:Effector function的基因太多了，只展示前3个
get_top_genes <- function(df, category, n = 3) {
  df %>%
    filter(WLH__CD8T_anno == category) %>%
    arrange(p_val_adj) %>%  # 按显著性排序 (P值越小越显著)
    # arrange(desc(abs(avg_log2FC))) %>% # 备选: 按差异倍数绝对值排序
    head(n) %>%
    pull(rowname)
}
top3_ifn <- get_top_genes(de_results_annotated, "IFN Response", 3)
top3_activation <- get_top_genes(de_results_annotated, "Activation:Effector function", 3)
de_results_final <- de_results_annotated %>%
  mutate(label_gene = ifelse(!is.na(WLH__CD8T_anno),label_gene, NA)) %>%
  mutate(label_gene = case_when(
    # 情况 A: 是 IFN Response 且 不在 Top 3 -> 去掉
    (WLH__CD8T_anno == "IFN Response") & !(rowname %in% top3_ifn) ~ NA_character_,
    
    # 情况 B: 是 Activation 且 不在 Top 3 -> 去掉
    (WLH__CD8T_anno == "Activation:Effector function") & !(rowname %in% top3_activation) ~ NA_character_,
    
    # 情况 C: 其他保持原样
    TRUE ~ label_gene
  ))



#write.csv(de_results,file = "output/Ttr_RvsNR_pre_deg.csv",row.names = F,quote = F)
pdf(file="output/Vocaloplot_BaselineCD8+T",width = 8,height = 6)
ggplot(de_results_final) + 
  theme_pubr() +
  xlab('Log2(Fold Change)') + 
  ylab('-Log10 (adj. P value)') +
  # 绘制散点
  geom_point(aes(x = avg_log2FC, y = -log10(p_val_adj), 
                 color = abs(avg_log2FC) > 0 & p_val_adj <= 0.05), size = 1) + 
  # 设置颜色：灰色为不显著，红色('#BD4739')为显著
  scale_color_manual(values = c('grey', '#BD4739'), name = '') + 
  # 添加基因标签
  geom_text_repel(aes(x = avg_log2FC, y = -log10(p_val_adj), label = label_gene), 
                  size = 5, # 字体大小稍微调小一点，原代码7可能太大
                  max.overlaps = 60, 
                  fontface = "italic",
                  box.padding = 0.5) +
  # 标题 (可选)
  labs(title = "Baseline: CD8+T cells") +
  # 主题设置 (保留你的原代码)
  theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
        strip.text.x = element_text(size = 18),
        strip.background = element_rect(fill = 'white', color = 'black', size = 1), 
        axis.text.x = element_text(size = 20, angle = 0, hjust = .5),
        axis.text.y = element_text(size = 20),
        axis.title = element_text(size = 20),
        axis.line = element_line(size = .8),
        legend.position = 'none',
        legend.key.size = unit(1.4, 'line'),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 15, face = 'bold'),
        plot.margin = margin(t = 10, l = 10, r = 10)) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))

dev.off()


###########################On########################################
### 2. 取出子集 (肿瘤内，MPR不为NA  & Stage为pre)
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  subset = (!is.na(MPR)) & (Stage == "On") & (sample_group!="pbmc_op")
)

# 检查一下提取后的细胞数
print(paste("子集细胞数量:", ncol(sub_seurat)))
print(table(sub_seurat$MPR)) # 查看两组细胞数量

### 2.5 过滤特定基因 (在 FindMarkers 之前执行)
all_genes <- rownames(sub_seurat)
# --- 定义要移除的基因列表 ---
specific_genes_to_remove <- c("MALAT1", "FOS", "FOSB", "ATF3", "JUN", "JUNB","JUND","DNAJB1", "DNAJA1", "ZFP36", "ZFP36L1", "ZFP36L2", "BTG1", "BTG2", "TALAM1")
patterns_to_remove <- paste(c(
  "^LINC",  # LINC开头
  "^ENSG",  # ENSG开头 (Ensembl ID)
  "^MT-",    # MT开头 (线粒体)
  "^RPS",   # RPS开头 (核糖体小亚基)
  "^RPL",   # RPL开头 (核糖体大亚基)
  "^HSP",    # HSP开头 (热休克蛋白)
  "^KRT"
), collapse = "|")
genes_pattern_match <- grep(patterns_to_remove, all_genes, value = TRUE)
genes_to_remove <- unique(c(specific_genes_to_remove, genes_pattern_match))
genes_to_remove <- intersect(genes_to_remove, all_genes)
cat("总基因数:", length(all_genes), "\n")
cat("计划移除的基因数:", length(genes_to_remove), "\n")
# 可以查看一下前几个移除的基因，确认没有误删重要基因
print(head(genes_to_remove, 20))
genes_to_keep <- setdiff(all_genes, genes_to_remove)

# 对 Seurat 对象进行行（基因）取子集
sub_seurat_filtered <- sub_seurat[genes_to_keep, ]

# --- 接下来的差异分析使用 sub_seurat_filtered ---

Idents(sub_seurat_filtered) <- "MPR"

### 3. 差异基因分析 (MPR==1 vs MPR==0)

# 设置默认的一份为 MPR
Idents(sub_seurat_filtered) <- "MPR"
# ident.1 是实验组(Responders, 1), ident.2 是对照组(Non-responders, 0)
# test.use = 't' (t-test)
# logfc.threshold = 0 (为了画图保留所有基因，如果只要显著基因可设为 0.25)
de_results <- FindMarkers(
  sub_seurat_filtered, 
  ident.1 = "1",  # MPR == 1
  ident.2 = "0",  # MPR == 0
  logfc.threshold = 0, 
  test.use = 't',
  min.pct = 0.1   # 建议加上最小表达比例，加快计算速度
)
# 将行名(基因名)转换为数据框的一列，方便 ggplot 使用
de_results <- de_results %>% 
  rownames_to_column("rowname")

### 4. 绘图 (参考你的代码风格)

# 为了避免标签过多挤在一起，这里简单定义一个 label 列
# 只标记显著且 LogFC 绝对值较大的基因（可根据需要调整）
de_results <- de_results %>%
  mutate(label_gene = ifelse(p_val_adj <= 0.05 & abs(avg_log2FC) > 0.5, rowname, NA))
# 再从里面挑选有生物学意义的
de_results_annotated <- de_results %>%
  left_join(wlh_long, by = c("rowname" = "gene"))
# IFN response和Activation:Effector function的基因太多了，只展示前3个
get_top_genes <- function(df, category, n = 3) {
  df %>%
    filter(WLH__CD8T_anno == category) %>%
    arrange(p_val_adj) %>%  # 按显著性排序 (P值越小越显著)
    # arrange(desc(abs(avg_log2FC))) %>% # 备选: 按差异倍数绝对值排序
    head(n) %>%
    pull(rowname)
}
top3_ifn <- get_top_genes(de_results_annotated, "IFN Response", 3)
top3_activation <- get_top_genes(de_results_annotated, "Activation:Effector function", 3)
de_results_final <- de_results_annotated %>%
  mutate(label_gene = ifelse(!is.na(WLH__CD8T_anno),label_gene, NA)) %>%
  mutate(label_gene = case_when(
    # 情况 A: 是 IFN Response 且 不在 Top 3 -> 去掉
    (WLH__CD8T_anno == "IFN Response") & !(rowname %in% top3_ifn) ~ NA_character_,
    
    # 情况 B: 是 Activation 且 不在 Top 3 -> 去掉
    (WLH__CD8T_anno == "Activation:Effector function") & !(rowname %in% top3_activation) ~ NA_character_,
    
    # 情况 C: 其他保持原样
    TRUE ~ label_gene
  ))



#write.csv(de_results,file = "output/Ttr_RvsNR_pre_deg.csv",row.names = F,quote = F)
pdf(file="output/Vocaloplot_OnCD8+T.pdf",width = 8,height = 6)
ggplot(de_results_final) + 
  theme_pubr() +
  xlab('Log2(Fold Change)') + 
  ylab('-Log10 (adj. P value)') +
  # 绘制散点
  geom_point(aes(x = avg_log2FC, y = -log10(p_val_adj), 
                 color = abs(avg_log2FC) > 0 & p_val_adj <= 0.05), size = 1) + 
  # 设置颜色：灰色为不显著，红色('#BD4739')为显著
  scale_color_manual(values = c('grey', '#BD4739'), name = '') + 
  # 添加基因标签
  geom_text_repel(aes(x = avg_log2FC, y = -log10(p_val_adj), label = label_gene), 
                  size = 5, # 字体大小稍微调小一点，原代码7可能太大
                  max.overlaps = 60, 
                  fontface = "italic",
                  box.padding = 0.5) +
  # 标题 (可选)
  labs(title = "During-Treatment: CD8+T cells") +
  # 主题设置 (保留你的原代码)
  theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
        strip.text.x = element_text(size = 18),
        strip.background = element_rect(fill = 'white', color = 'black', size = 1), 
        axis.text.x = element_text(size = 20, angle = 0, hjust = .5),
        axis.text.y = element_text(size = 20),
        axis.title = element_text(size = 20),
        axis.line = element_line(size = .8),
        legend.position = 'none',
        legend.key.size = unit(1.4, 'line'),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 15, face = 'bold'),
        plot.margin = margin(t = 10, l = 10, r = 10)) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))

dev.off()



###########################Post########################################
### 2. 取出子集 (肿瘤内，MPR不为NA  & Stage为pre)
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  subset = (!is.na(MPR)) & (Stage == "Post") & (sample_group!="pbmc_op")
)

# 检查一下提取后的细胞数
print(paste("子集细胞数量:", ncol(sub_seurat)))
print(table(sub_seurat$MPR)) # 查看两组细胞数量

### 2.5 过滤特定基因 (在 FindMarkers 之前执行)
all_genes <- rownames(sub_seurat)
# --- 定义要移除的基因列表 ---
specific_genes_to_remove <- c("MALAT1", "FOS", "FOSB", "ATF3", "JUN", "JUNB","JUND","DNAJB1", "DNAJA1", "ZFP36", "ZFP36L1", "ZFP36L2", "BTG1", "BTG2", "TALAM1")
patterns_to_remove <- paste(c(
  "^LINC",  # LINC开头
  "^ENSG",  # ENSG开头 (Ensembl ID)
  "^MT-",    # MT开头 (线粒体)
  "^RPS",   # RPS开头 (核糖体小亚基)
  "^RPL",   # RPL开头 (核糖体大亚基)
  "^HSP",    # HSP开头 (热休克蛋白)
  "^KRT"
), collapse = "|")
genes_pattern_match <- grep(patterns_to_remove, all_genes, value = TRUE)
genes_to_remove <- unique(c(specific_genes_to_remove, genes_pattern_match))
genes_to_remove <- intersect(genes_to_remove, all_genes)
cat("总基因数:", length(all_genes), "\n")
cat("计划移除的基因数:", length(genes_to_remove), "\n")
# 可以查看一下前几个移除的基因，确认没有误删重要基因
print(head(genes_to_remove, 20))
genes_to_keep <- setdiff(all_genes, genes_to_remove)

# 对 Seurat 对象进行行（基因）取子集
sub_seurat_filtered <- sub_seurat[genes_to_keep, ]

# --- 接下来的差异分析使用 sub_seurat_filtered ---

Idents(sub_seurat_filtered) <- "MPR"

### 3. 差异基因分析 (MPR==1 vs MPR==0)

# 设置默认的一份为 MPR
Idents(sub_seurat_filtered) <- "MPR"
# ident.1 是实验组(Responders, 1), ident.2 是对照组(Non-responders, 0)
# test.use = 't' (t-test)
# logfc.threshold = 0 (为了画图保留所有基因，如果只要显著基因可设为 0.25)
de_results <- FindMarkers(
  sub_seurat_filtered, 
  ident.1 = "1",  # MPR == 1
  ident.2 = "0",  # MPR == 0
  logfc.threshold = 0, 
  test.use = 't',
  min.pct = 0.1   # 建议加上最小表达比例，加快计算速度
)
# 将行名(基因名)转换为数据框的一列，方便 ggplot 使用
de_results <- de_results %>% 
  rownames_to_column("rowname")

### 4. 绘图 (参考你的代码风格)

# 为了避免标签过多挤在一起，这里简单定义一个 label 列
# 只标记显著且 LogFC 绝对值较大的基因（可根据需要调整）
de_results <- de_results %>%
  mutate(label_gene = ifelse(p_val_adj <= 0.05 & abs(avg_log2FC) > 0.5, rowname, NA))
# 再从里面挑选有生物学意义的
de_results_annotated <- de_results %>%
  left_join(wlh_long, by = c("rowname" = "gene"))
# IFN response和Activation:Effector function的基因太多了，只展示前3个
get_top_genes <- function(df, category, n = 3) {
  df %>%
    filter(WLH__CD8T_anno == category) %>%
    arrange(p_val_adj) %>%  # 按显著性排序 (P值越小越显著)
    # arrange(desc(abs(avg_log2FC))) %>% # 备选: 按差异倍数绝对值排序
    head(n) %>%
    pull(rowname)
}
top3_ifn <- get_top_genes(de_results_annotated, "IFN Response", 3)
top3_activation <- get_top_genes(de_results_annotated, "Activation:Effector function", 3)
de_results_final <- de_results_annotated %>%
  mutate(label_gene = ifelse(!is.na(WLH__CD8T_anno),label_gene, NA)) %>%
  mutate(label_gene = case_when(
    # 情况 A: 是 IFN Response 且 不在 Top 3 -> 去掉
    (WLH__CD8T_anno == "IFN Response") & !(rowname %in% top3_ifn) ~ NA_character_,
    
    # 情况 B: 是 Activation 且 不在 Top 3 -> 去掉
    (WLH__CD8T_anno == "Activation:Effector function") & !(rowname %in% top3_activation) ~ NA_character_,
    
    # 情况 C: 其他保持原样
    TRUE ~ label_gene
  ))



#write.csv(de_results,file = "output/Ttr_RvsNR_pre_deg.csv",row.names = F,quote = F)
pdf(file="output/Vocaloplot_PostCD8T.pdf",width = 8,height = 6)
ggplot(de_results_final) + 
  theme_pubr() +
  xlab('Log2(Fold Change)') + 
  ylab('-Log10 (adj. P value)') +
  # 绘制散点
  geom_point(aes(x = avg_log2FC, y = -log10(p_val_adj), 
                 color = abs(avg_log2FC) > 0 & p_val_adj <= 0.05), size = 1) + 
  # 设置颜色：灰色为不显著，红色('#BD4739')为显著
  scale_color_manual(values = c('grey', '#BD4739'), name = '') + 
  # 添加基因标签
  geom_text_repel(aes(x = avg_log2FC, y = -log10(p_val_adj), label = label_gene), 
                  size = 5, # 字体大小稍微调小一点，原代码7可能太大
                  max.overlaps = 60, 
                  fontface = "italic",
                  box.padding = 0.5) +
  # 标题 (可选)
  labs(title = "Post-Treatment: CD8+T cells") +
  # 主题设置 (保留你的原代码)
  theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
        strip.text.x = element_text(size = 18),
        strip.background = element_rect(fill = 'white', color = 'black', size = 1), 
        axis.text.x = element_text(size = 20, angle = 0, hjust = .5),
        axis.text.y = element_text(size = 20),
        axis.title = element_text(size = 20),
        axis.line = element_line(size = .8),
        legend.position = 'none',
        legend.key.size = unit(1.4, 'line'),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 15, face = 'bold'),
        plot.margin = margin(t = 10, l = 10, r = 10)) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1)))

dev.off()














