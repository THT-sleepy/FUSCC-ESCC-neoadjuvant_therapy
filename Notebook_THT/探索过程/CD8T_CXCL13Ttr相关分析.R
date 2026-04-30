##目录
##1 定义CXCL13_Ttr亚群并查看其转录组状态
##2 RvsNR 各阶段转录组差异 DEG
##3 RvsNR 各阶段转录组差异 基因集打分
##4 Ttr vs Non-Ttr DEG
##5 R vs NR Ttr在各阶段的比例差异
##6 Ttr的克隆扩增和GINI系数在R/NR之间的差异
##7 Ttr的克隆动态变化在R/NR之间的差异

## loading pkgs and data
### loading packages
library(tidyr)
library(dplyr)
library(ggplot2)
library(tidydr)
library(ggpubr)
library(patchwork)
library(scales) # 用于百分比格式化
library(ggpubr)
library(sceasy)
library(reticulate)
library(readr)
library(Seurat)
library(tidyverse)
library(ggrepel)
library(UCell)
library(stringr)
library(rstatix)
library("Startrac")
library("tictoc")
library("ComplexHeatmap")
library("RColorBrewer")
library("circlize")
library("data.table")




setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

### loding files
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df$minor_celltype <- ifelse(df$minor_celltype=="c10_CD8_Teff_GZMK","c10_CD8_Tem/Teff_GZMK",df$minor_celltype)
df_CXCL13 <- read.delim("input/CXCL13_expression_t_clusters.csv")
df_CXCL13$minor_celltype <- NULL
load("RData/subtype_col.rda")


###################1 定义CXCL13_Ttr亚群并查看其转录组状态#######################
cd8_clts <- c(
  'c07_CD8_Tem/Teff_TNFSF9',
  'c08_CD8_Tem/Teff_HSPA1B',
  'c09_CD8_Tem/Teff_GNLY',
  'c10_CD8_Tem/Teff_GZMK',
  'c11_CD8_Tex_CXCL13')

### filter clone_size and CXCL13 expression and anatomic_site
# 核心筛选逻辑：克隆大小>3 且 CXCL13均值>0.1 且位于肿瘤及其
CXCL13_Ttr <- df %>%
  filter(minor_celltype %in% cd8_clts) %>%
  left_join(df_CXCL13,by=c("cell_id")) %>%
  group_by(clone.id) %>%
  mutate(
    CXCL13_clone_mean_expr = mean(CXCL13_expression, na.rm = TRUE))%>%
  ungroup() %>%
  filter(clone_size>3,CXCL13_clone_mean_expr>0.1,anatomic_site=="tumor")

#length(unique(CXCL13_Ttr$clone.id))
#一共是 605个克隆 10041个细胞

### save intratumoral-Ttrcell_ids
df_tTtr <- CXCL13_Ttr %>%
  mutate(Ttr=TRUE) %>%
  select(cell_id,Ttr)
write.csv(df_tTtr,row.names = F,quote = F,file="output/tumor_CXCL13Ttr_cellids.csv")

## barplot
plot_data <- CXCL13_Ttr %>%
  mutate(Response_status=ifelse(response_mpr==1,"R",
                         ifelse(response_mpr==0,"NR",NA))) %>%
  # str_to_title: 将 "pre" 变为 "Pre", "on" 变为 "On"
  mutate(treatment_stage = str_to_title(treatment_stage)) %>%
  # factor: 强制指定顺序为 Pre -> On -> Post
  mutate(treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post"))) %>%
  filter(!is.na(Response_status)) %>%
  # B. 处理 response_status
  # factor: 强制指定分面顺序为 R -> NR
  mutate(Response_status = factor(Response_status, levels = c("R", "NR"))) %>%
  # 按 X轴分组变量(如 treatment_stage) 和 填充变量(minor_celltype) 分组
  group_by(Response_status,treatment_stage, minor_celltype) %>%
  summarise(count = n(), .groups = "drop") %>%
  
  # 计算组内百分比
  group_by(Response_status,treatment_stage) %>%
  mutate(freq = count / sum(count)) %>%
  ungroup() %>%
  
  # (可选) 设置因子水平，控制堆叠顺序
  mutate(minor_celltype = factor(minor_celltype, levels = c('c08_CD8_Tem/Teff_HSPA1B',
                                                            'c10_CD8_Tem/Teff_GZMK',
                                                             'c07_CD8_Tem/Teff_TNFSF9',
                                                             'c09_CD8_Tem/Teff_GNLY',
                                                             'c11_CD8_Tex_CXCL13'))) %>%
  
  # 生成标签文本 (例如: "12%")，由于空间有限，小于1%的不显示
  mutate(label_text = ifelse(freq > 0.05, scales::percent(freq, accuracy = 1), ""))
# 2. 绘图
pdf("output/Barplot_CXCL13Ttr_prop_bycluster.pdf",width = 10,height = 6)
ggplot(plot_data, aes(x = treatment_stage, y = freq, fill = minor_celltype)) +
  
  geom_bar(stat = "identity", position = "fill", width = 0.7, color = "black", size = 0.2) +
  scale_fill_manual(values = subtype_col) +
  facet_wrap(~ Response_status) +
  geom_text(aes(label = label_text), 
            position = position_fill(vjust = 0.5), # 让文字居中
            size = 3, color = "white") +
  scale_y_continuous(labels = scales::percent, expand = c(0,0)) +
  theme_pubr() +
  labs(x = "", y = "Percentage", fill = "Cell Type") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )
dev.off()

##UMAP
##1 all tumor clonal CD8T cells
cd8_clts <- c(
  'c07_CD8_Tem/Teff_TNFSF9',
  'c08_CD8_Tem/Teff_HSPA1B',
  'c09_CD8_Tem/Teff_GNLY',
  'c10_CD8_Teff_GZMK',
  'c11_CD8_Tex_CXCL13',
  'c12_CD8_Temra_FGFBP2',
  'c13_CD8_IL7R')
plot_data <- df %>%
  filter(anatomic_site=="tumor",minor_celltype %in% cd8_clts,!is.na(clone.id)) %>%
  left_join(df_tTtr,by=c("cell_id")) %>%
  mutate(Ttr_like=ifelse(!is.na(Ttr),TRUE,FALSE))
pdf("output/UMAP_Clonal_CD8T_intumor.pdf",width = 6,height = 4)
ggplot(plot_data, aes(x=minor_umap1, y=minor_umap2, colour = minor_celltype)) + 
  geom_point(size=1, shape=16, stroke=0) + 
  # theme_dr() + # 注释掉或删除这行，因为它会强制添加坐标轴箭头
  scale_color_manual(values = subtype_col, name='') + 
  labs(x=NULL, y=NULL, title="Clonal CD8+T cells in Tumor\n(N=25154)") + # 将 x 和 y 设为 NULL
  theme_void() + # 使用 theme_void() 作为一个干净的底板，它会默认清除所有坐标轴和背景
  theme(
    plot.title = element_text(size = 18, hjust = 0.5),
    # theme_void 已经去掉了 axis.* 和 panel.grid，这里不需要再重复写 element_blank()
    legend.key.size = unit(1.4,'line'),
    legend.text = element_text(size = 13),
    legend.title = element_text(size = 15, face = 'bold'),
    legend.position = 'none'
  ) +
  guides(colour = guide_legend(override.aes = list(size=5, alpha = 1), nrow = 2))
dev.off()

pdf("output/UMAP_Ttr_intumor.pdf",width = 6,height = 4)
plot_data %>%
  ggplot(aes(x=minor_umap1, y=minor_umap2, colour = Ttr_like)) + 
  geom_point(size=1, shape=16, stroke=0,alpha=0.75) + 
  scale_color_manual(values = c("TRUE"="#76303F","FALSE"="#C8C9C5"), name='') + 
  labs(x=NULL, y=NULL, title="Tumor-reactive-like Clones\n(Nclones=605; Ncells=10041)") + # 将 x 和 y 设为 NULL
  theme_void() + # 使用 theme_void() 作为一个干净的底板，它会默认清除所有坐标轴和背景
  theme(
    plot.title = element_text(size = 18, hjust = 0.5),
    # theme_void 已经去掉了 axis.* 和 panel.grid，这里不需要再重复写 element_blank()
    legend.key.size = unit(1.4,'line'),
    legend.text = element_text(size = 13),
    legend.title = element_text(size = 15, face = 'bold'),
    legend.position = 'none'
  ) +
  guides(colour = guide_legend(override.aes = list(size=5, alpha = 1), nrow = 2))
dev.off()

pdf("output/UMAP_NonTtr_intumor.pdf",width = 6,height = 4)
plot_data %>%
  ggplot(aes(x=minor_umap1, y=minor_umap2, colour = Ttr_like)) + 
  geom_point(size=1, shape=16, stroke=0,alpha=0.75) + 
  scale_color_manual(values = c("TRUE"="#C8C9C5","FALSE"="#6D8347"), name='') + 
  labs(x=NULL, y=NULL, title="Non-Tumor-reactive-like Clones") + # 将 x 和 y 设为 NULL
  theme_void() + # 使用 theme_void() 作为一个干净的底板，它会默认清除所有坐标轴和背景
  theme(
    plot.title = element_text(size = 18, hjust = 0.5),
    # theme_void 已经去掉了 axis.* 和 panel.grid，这里不需要再重复写 element_blank()
    legend.key.size = unit(1.4,'line'),
    legend.text = element_text(size = 13),
    legend.title = element_text(size = 15, face = 'bold'),
    legend.position = 'none'
  ) +
  guides(colour = guide_legend(override.aes = list(size=5, alpha = 1), nrow = 2))
dev.off()


"#0073C2FF"
"#EFC000FF"
"#868686FF"
"#CD534CFF"
"#7AA6DCFF"

"#76303F"
"#C8C9C5"

"#6A85AC"













##################### 2  RvsNR 各阶段转录组差异 DEG      #######################


Tcell_seurat_obj <- readRDS("RData/Tcell.rds")
print(Tcell_seurat_obj)

##先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

# pre/on/post R_vs_NR DEG
#############################################################################
tTtr_cellids=read.csv("output/tumor_CXCL13Ttr_cellids.csv") #tTtr的细胞id
df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
wlh_long <- wlh_db %>%
  pivot_longer(everything(), names_to = "WLH__CD8T_anno", values_to = "gene") %>%
  filter(!is.na(gene)) %>%  # 去除空值
  distinct(gene, .keep_all = TRUE)

Tcell_seurat_obj$MPR <- df_clin$MPR[match(Tcell_seurat_obj$patient_id, df_clin$patient_id)]
meta_data <- Tcell_seurat_obj@meta.data
meta_data$Stage <- dplyr::case_when(
  grepl("preC1", meta_data$sample) ~ "pre",
  grepl("preC2", meta_data$sample) ~ "on",
  grepl("op", meta_data$sample) ~ "post",
  TRUE ~ NA_character_ # 如果都不匹配，设为 NA
)
Tcell_seurat_obj$Stage <- meta_data$Stage


################## Pre ###############################
### 2. 取出子集 (MPR不为NA & 在tTtr列表中 & Stage为pre)
target_cells <- as.character(tTtr_cellids$cell_id)
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  cells = target_cells,
  subset = (!is.na(MPR)) & (Stage == "pre")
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

# 为了避免标签过多挤在一起，这里简单定义一个 label 列
# 只标记显著且 LogFC 绝对值较大的基因（可根据需要调整）
de_results <- de_results %>%
  mutate(label_gene = ifelse(p_val_adj <= 0.05 & abs(avg_log2FC) > 0.5, rowname, NA))
# 再从里面挑选有生物学意义的
de_results_annotated <- de_results %>%
  left_join(wlh_long, by = c("rowname" = "gene"))
full_show_pathways <- c("Exhaustion", "Cytotoxicity", "Naive")

de_results_final <- de_results %>%
  # 合并注释信息
  left_join(wlh_long, by = c("rowname" = "gene")) %>%
  
  # 2. 分组并计算排名 (这是核心步骤)
  # 按通路分组，并按显著性(P值)排序，生成每个基因在自己通路里的排名
  group_by(WLH__CD8T_anno) %>%
  arrange(p_val_adj) %>% 
  mutate(rank_in_pathway = row_number()) %>%
  ungroup() %>%
  
  # 3. 应用标签逻辑
  mutate(label_gene = case_when(
    # 基础过滤：如果不显著 或者 没有差异倍数 或者 没有通路注释 -> 不标注
    (p_val_adj > 0.05 | abs(avg_log2FC) <= 0.5 | is.na(WLH__CD8T_anno)) ~ NA_character_,
    
    # 逻辑 A: 如果属于需要全部展示的通路 (Exhaustion, Cytotoxicity, Naive) -> 标注
    WLH__CD8T_anno %in% full_show_pathways ~ rowname,
    
    # 逻辑 B: 如果属于其他通路，且排名在前 3 -> 标注
    # (因为 case_when 是按顺序执行的，不满足逻辑A的才会进入这里，所以这里涵盖了"其他通路")
    rank_in_pathway <= 2 ~ rowname,
    
    # 逻辑 C: 其他情况 (其他通路的第4名及以后) -> 不标注
    TRUE ~ NA_character_
  ))
write.csv(de_results,file = "output/CXCL13_Ttr_RvsNR_pre_deg.csv",row.names = F,quote = F)
pdf("output/Valcano_CXCL13TtrBaseline_byResponse.pdf",width = 8,height = 6)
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
  labs(title = "Baseline: Ttr-like cells") +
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

################## On ###############################
### 2. 取出子集 (MPR不为NA & 在tTtr列表中 & Stage为pre)
target_cells <- as.character(tTtr_cellids$cell_id)
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  cells = target_cells,
  subset = (!is.na(MPR)) & (Stage == "on")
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

# 为了避免标签过多挤在一起，这里简单定义一个 label 列
# 只标记显著且 LogFC 绝对值较大的基因（可根据需要调整）
de_results <- de_results %>%
  mutate(label_gene = ifelse(p_val_adj <= 0.05 & abs(avg_log2FC) > 0.5, rowname, NA))
# 再从里面挑选有生物学意义的
de_results_annotated <- de_results %>%
  left_join(wlh_long, by = c("rowname" = "gene"))
full_show_pathways <- c("Exhaustion", "Cytotoxicity", "Naive")

de_results_final <- de_results %>%
  # 合并注释信息
  left_join(wlh_long, by = c("rowname" = "gene")) %>%
  
  # 2. 分组并计算排名 (这是核心步骤)
  # 按通路分组，并按显著性(P值)排序，生成每个基因在自己通路里的排名
  group_by(WLH__CD8T_anno) %>%
  arrange(p_val_adj) %>% 
  mutate(rank_in_pathway = row_number()) %>%
  ungroup() %>%
  
  # 3. 应用标签逻辑
  mutate(label_gene = case_when(
    # 基础过滤：如果不显著 或者 没有差异倍数 或者 没有通路注释 -> 不标注
    (p_val_adj > 0.05 | abs(avg_log2FC) <= 0.5 | is.na(WLH__CD8T_anno)) ~ NA_character_,
    
    # 逻辑 A: 如果属于需要全部展示的通路 (Exhaustion, Cytotoxicity, Naive) -> 标注
    WLH__CD8T_anno %in% full_show_pathways ~ rowname,
    
    # 逻辑 B: 如果属于其他通路，且排名在前 3 -> 标注
    # (因为 case_when 是按顺序执行的，不满足逻辑A的才会进入这里，所以这里涵盖了"其他通路")
    rank_in_pathway <= 2 ~ rowname,
    
    # 逻辑 C: 其他情况 (其他通路的第4名及以后) -> 不标注
    TRUE ~ NA_character_
  ))
write.csv(de_results,file = "output/CXCL13_Ttr_RvsNR_on_deg.csv",row.names = F,quote = F)
pdf("output/Valcano_CXCL13TtrOn_byResponse.pdf",width = 8,height = 6)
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
  labs(title = "During-treatment: Ttr-like cells") +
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

################## Post ###############################
### 2. 取出子集 (MPR不为NA & 在tTtr列表中 & Stage为pre)
target_cells <- as.character(tTtr_cellids$cell_id)
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  cells = target_cells,
  subset = (!is.na(MPR)) & (Stage == "post")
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

# 为了避免标签过多挤在一起，这里简单定义一个 label 列
# 只标记显著且 LogFC 绝对值较大的基因（可根据需要调整）
de_results <- de_results %>%
  mutate(label_gene = ifelse(p_val_adj <= 0.05 & abs(avg_log2FC) > 0.5, rowname, NA))
# 再从里面挑选有生物学意义的
de_results_annotated <- de_results %>%
  left_join(wlh_long, by = c("rowname" = "gene"))
full_show_pathways <- c("Exhaustion", "Cytotoxicity", "Naive")

de_results_final <- de_results %>%
  # 合并注释信息
  left_join(wlh_long, by = c("rowname" = "gene")) %>%
  
  # 2. 分组并计算排名 (这是核心步骤)
  # 按通路分组，并按显著性(P值)排序，生成每个基因在自己通路里的排名
  group_by(WLH__CD8T_anno) %>%
  arrange(p_val_adj) %>% 
  mutate(rank_in_pathway = row_number()) %>%
  ungroup() %>%
  
  # 3. 应用标签逻辑
  mutate(label_gene = case_when(
    # 基础过滤：如果不显著 或者 没有差异倍数 或者 没有通路注释 -> 不标注
    (p_val_adj > 0.05 | abs(avg_log2FC) <= 0.5 | is.na(WLH__CD8T_anno)) ~ NA_character_,
    
    # 逻辑 A: 如果属于需要全部展示的通路 (Exhaustion, Cytotoxicity, Naive) -> 标注
    WLH__CD8T_anno %in% full_show_pathways ~ rowname,
    
    # 逻辑 B: 如果属于其他通路，且排名在前 3 -> 标注
    # (因为 case_when 是按顺序执行的，不满足逻辑A的才会进入这里，所以这里涵盖了"其他通路")
    rank_in_pathway <= 2 ~ rowname,
    
    # 逻辑 C: 其他情况 (其他通路的第4名及以后) -> 不标注
    TRUE ~ NA_character_
  ))
write.csv(de_results,file = "output/CXCL13_Ttr_RvsNR_post_deg.csv",row.names = F,quote = F)
pdf("output/Valcano_CXCL13TtrPost_byResponse.pdf",width = 8,height = 6)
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
  labs(title = "Post-treatment: Ttr-like cells") +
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












################ 3 RvsNR 各阶段转录组差异 基因集打分 ###########################
##loading data 
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
geneset_df <- wlh_db %>%
  pivot_longer(everything(), names_to = "geneset", values_to = "gene") %>%
  filter(!is.na(gene))
gene_list <- split(geneset_df[[2]], geneset_df[[1]])

Tcell_seurat_obj <- readRDS("RData/Tcell.rds") #实际上是CD8T
#先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

gene_list <- lapply(gene_list, function(x) {
  intersect(x, rownames(Tcell_seurat_obj))
})

##score
Tcell_seurat_obj <- AddModuleScore_UCell(Tcell_seurat_obj, features = gene_list)
target_cells <- as.character(tTtr_cellids$cell_id)
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  cells = target_cells
)
score_columns <- c("Activation:Effector function_UCell","Adhesion_UCell","Anergy_UCell",                      
                   "Anti-apoptosis_UCell","Chemokine/Chemokine receptor_UCell","Cytokine/Cytokine receptor_UCell",
                   "Cytotoxicity_UCell", "Exhaustion_UCell","Fatty acid metabolism_UCell",       
                   "Glycolysis_UCell","IFN Response_UCell","MAPK Signaling_UCell",              
                   "Naive_UCell","NFKB Signaling_UCell","Oxidative phosphorylation_UCell",   
                   "Pro-apoptosis_UCell","Senescence_UCell","Stress response_UCell",            
                   "TCR Signaling_UCell")
data <- sub_seurat@meta.data %>%
  mutate(
    # --- 1. 提取 patient_id ---
    # 逻辑：提取字符串末尾连续的数字
    # \\d+ 表示数字， $ 表示字符串结尾
    patient_id = str_extract(sample, "\\d+$"),
    
    # --- 2. 生成 Stage ---
    # 逻辑：根据包含的字符判断，ignore_case = TRUE 忽略大小写(防止 PreC1/preC1 写法不一)
    Stage = case_when(
      str_detect(sample, regex("preC1", ignore_case = TRUE)) ~ "Pre",
      str_detect(sample, regex("PreC2", ignore_case = TRUE)) ~ "On",  # 对应 On
      str_detect(sample, regex("op", ignore_case = TRUE))    ~ "Post",
      TRUE ~ NA_character_ # 匹配不到的设为 NA
    ),
    
    # --- 3. 生成 Tissue ---
    # 逻辑：如果包含 pbmc 则为 Blood，否则为 Tumor
    Tissue = if_else(
      condition = str_detect(sample, regex("pbmc", ignore_case = TRUE)), 
      true      = "Blood", 
      false     = "Tumor"
    )
  ) %>%
  filter(!is.na(MPR)) %>%
  mutate(Response=ifelse(MPR==1,"R","NR")) %>%
  mutate(group=paste(Response,Stage,sep = ".")) %>%
  filter(Tissue=="Tumor") %>%
  select(group, all_of(score_columns)) %>%
  # --- 关键步骤：宽变长 ---
  pivot_longer(
    cols = all_of(score_columns), 
    names_to = "Score_Type", 
    values_to = "Score_Value"
  ) %>%
  mutate(Score_Type = str_remove(Score_Type, "_UCell"))


# 3. 设置因子顺序 (保证横坐标是从 NR.Pre 到 R.Post)
target_order <- c("NR.Pre", "NR.On", "NR.Post", "R.Pre", "R.On", "R.Post")
data$group <- factor(data$group, levels = target_order)

ggplot(data, aes(x = group, y = Score_Value, fill = group)) +
  geom_violin(alpha = 0.8, outlier.shape = NA, width = 0.6) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1) +
  facet_wrap(Score_Type ~ ., ncol = 2, scales = "free_y")+
  theme_pubr() +
  stat_summary(
    fun = median,               # 计算统计量：中位数
    geom = "text",              # 几何形状：文本
    aes(label = sprintf("%.3f", after_stat(y))), # label显示y值，保留3位小数
    vjust = -0.8,               # 垂直调整：负数代表向上移动，正数向下
    size = 3.5,                 # 文字大小
    color = "black",            # 文字颜色
    position = position_dodge(0.9) # 确保对齐
  ) +
  scale_fill_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                               "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                               "R.On"="#A73030FF","R.Post"="#810D14FF"
  ))+
  labs(x = "", y = "Score",title = "In Tumor CD8+T")+
  theme(strip.text.x = element_text(size = 18),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=13),
        axis.text.y = element_text(size=13),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 18),
        legend.position = 'none',
        plot.margin = margin(t=30, l=10)
  )
my_comparisons <- list(
  c("NR.Pre", "R.Pre"),
  c("NR.On", "R.On"),
  c("NR.Post", "R.Post"),
  c("R.Pre","R.On"),
  c("R.Pre","R.Post"),
  c("R.On","R.Post"),
  c("NR.Pre","NR.On"),
  c("NR.On","NR.Post"),
  c("NR.Pre","NR.Post")
)
stat_result <- data %>%
  group_by(Score_Type) %>%
  wilcox_test(Score_Value ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(Score_Type, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.05)
print(tmp)

##太多了，主要不同的是耗竭，抗凋亡和Naive;相同的是杀伤,细胞因子和氧化磷酸化
#耗竭，抗凋亡和Naive
data_subset <- data %>%
  filter(Score_Type %in% c("Exhaustion"))
pdf(file="output/CXCL13Ttr_geneset_score_Ex.pdf",width = 10,height = 6)
ggplot(data_subset, aes(x = group, y = Score_Value, fill = group)) +
  geom_violin(alpha = 0.8, outlier.shape = NA, width = 0.6) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1) +
  facet_wrap(Score_Type ~ ., ncol = 1, scales = "free_y")+
  theme_pubr() +
  stat_summary(
    fun = median,               # 计算统计量：中位数
    geom = "text",              # 几何形状：文本
    aes(label = sprintf("%.3f", after_stat(y))), # label显示y值，保留3位小数
    vjust = -0.8,               # 垂直调整：负数代表向上移动，正数向下
    size = 3.5,                 # 文字大小
    color = "black",            # 文字颜色
    position = position_dodge(0.9) # 确保对齐
  ) +
  scale_fill_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                               "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                               "R.On"="#A73030FF","R.Post"="#810D14FF"
  ))+
  labs(x = "", y = "Score",title = "")+
  theme(strip.text.x = element_text(size = 18),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=13),
        axis.text.y = element_text(size=13),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 18),
        legend.position = 'none',
        plot.margin = margin(t=30, l=10)
  )
dev.off()

my_comparisons <- list(
  c("NR.Pre", "R.Pre"),
  c("NR.On", "R.On"),
  c("NR.Post", "R.Post"),
  c("R.Pre","R.On"),
  c("R.Pre","R.Post"),
  c("R.On","R.Post"),
  c("NR.Pre","NR.On"),
  c("NR.On","NR.Post"),
  c("NR.Pre","NR.Post")
)
stat_result <- data_subset %>%
  group_by(Score_Type) %>%
  wilcox_test(Score_Value ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(Score_Type, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.05)
print(tmp)

###################### 4 Ttr vs Non-Ttr DEG#####################################
Tcell_seurat_obj <- readRDS("RData/Tcell.rds")
print(Tcell_seurat_obj)

##先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)




tTtr_cellids=read.csv("output/tumor_CXCL13Ttr_cellids.csv") #tTtr的细胞id
df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
wlh_long <- wlh_db %>%
  pivot_longer(everything(), names_to = "WLH__CD8T_anno", values_to = "gene") %>%
  filter(!is.na(gene)) %>%  # 去除空值
  distinct(gene, .keep_all = TRUE)
cd8_clts <- c(
  'c07_CD8_Tem/Teff_TNFSF9',
  'c08_CD8_Tem/Teff_HSPA1B',
  'c09_CD8_Tem/Teff_GNLY',
  'c10_CD8_Tem/Teff_GZMK',
  'c11_CD8_Tex_CXCL13')

meta_data <- Tcell_seurat_obj@meta.data

cond <- (!is.na(df$clone.id)) & (df$minor_celltype %in% cd8_clts) & (df$anatomic_site=="tumor")

target_cells <- as.character(df$cell_id[cond])
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  cells = target_cells,
)

sub_seurat$Compare_Group <- ifelse(colnames(sub_seurat) %in% tTtr_cellids$cell_id, "Ttr", "Non-Ttr")

# 检查一下提取后的细胞数
print(paste("子集细胞数量:", ncol(sub_seurat)))
print(table(sub_seurat$Compare_Group)) # 查看两组细胞数量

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


### 3. 差异基因分析

# 设置默认的一份为 MPR
Idents(sub_seurat_filtered) <- "Compare_Group"
# ident.1 是实验组(Responders, 1), ident.2 是对照组(Non-responders, 0)
# test.use = 't' (t-test)
# logfc.threshold = 0 (为了画图保留所有基因，如果只要显著基因可设为 0.25)
de_results <- FindMarkers(
  sub_seurat_filtered, 
  ident.1 = "Ttr",  
  ident.2 = "Non-Ttr",
  logfc.threshold = 0, 
  test.use = 't',
  min.pct = 0.1   # 建议加上最小表达比例，加快计算速度
)
# 将行名(基因名)转换为数据框的一列，方便 ggplot 使用
de_results <- de_results %>% 
  rownames_to_column("rowname")

# 为了避免标签过多挤在一起，这里简单定义一个 label 列
# 只标记显著且 LogFC 绝对值较大的基因（可根据需要调整）
de_results <- de_results %>%
  mutate(label_gene = ifelse(p_val_adj <= 0.05 & abs(avg_log2FC) > 0.5, rowname, NA))
# 再从里面挑选有生物学意义的
de_results_annotated <- de_results %>%
  left_join(wlh_long, by = c("rowname" = "gene"))
full_show_pathways <- c("Exhaustion", "Cytotoxicity", "Naive")

de_results_final <- de_results %>%
  # 合并注释信息
  left_join(wlh_long, by = c("rowname" = "gene")) %>%
  
  # 2. 分组并计算排名 (这是核心步骤)
  # 按通路分组，并按显著性(P值)排序，生成每个基因在自己通路里的排名
  group_by(WLH__CD8T_anno) %>%
  arrange(p_val_adj) %>% 
  mutate(rank_in_pathway = row_number()) %>%
  ungroup() %>%
  
  # 3. 应用标签逻辑
  mutate(label_gene = case_when(
    # 基础过滤：如果不显著 或者 没有差异倍数 或者 没有通路注释 -> 不标注
    (p_val_adj > 0.05 | abs(avg_log2FC) <= 0.5 | is.na(WLH__CD8T_anno)) ~ NA_character_,
    
    # 逻辑 A: 如果属于需要全部展示的通路 (Exhaustion, Cytotoxicity, Naive) -> 标注
    WLH__CD8T_anno %in% full_show_pathways ~ rowname,
    
    # 逻辑 B: 如果属于其他通路，且排名在前 3 -> 标注
    # (因为 case_when 是按顺序执行的，不满足逻辑A的才会进入这里，所以这里涵盖了"其他通路")
    rank_in_pathway <= 2 ~ rowname,
    
    # 逻辑 C: 其他情况 (其他通路的第4名及以后) -> 不标注
    TRUE ~ NA_character_
  ))
write.csv(de_results,file = "output/CXCL13_TtrvsNon-Ttr_deg.csv",row.names = F,quote = F)
pdf("output/Valcano_CXCL13TtrvsNonTtr.pdf",width = 8,height = 6)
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
  labs(title = "Ttr vs Non-Ttr cells") +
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

###画成柱状图
plot_data <- de_results_final %>%
  # (可选) 如果需要过滤显著性，比如 p_val_adj < 0.05
  # filter(p_val_adj < 0.05) %>%
  
  # 2. 挑选 Top 基因
  # 这里挑选 LogFC 最大的前 20 个 (Pos) 和 最小的前 20 个 (Neg)
  # 您可以修改 n = 20 为您想要的数量
  arrange(desc(avg_log2FC)) %>%
  filter(row_number() <= 20 | row_number() > (n() - 20)) %>%
  
  # 3. 创建分组标签 (用于颜色区分)
  # 假设 avg_log2FC > 0 对应图例中的 "Tpex"，< 0 对应 "cTem"
  # 请根据您的实际对比组修改 labels
  mutate(Group = ifelse(avg_log2FC > 0, "Ttr clonal cells", "Non-Ttr clonal cells")) %>%
  
  # 4. 锁定 X 轴顺序
  # 这一步非常关键，否则 ggplot 会按字母顺序瞎排
  mutate(rowname = factor(rowname, levels = rowname))
x_axis_colors <- ifelse(
  !is.na(plot_data$WLH__CD8T_anno) , 
  "red",    # 满足条件（有 label）的颜色
  "black"   # 不满足条件的颜色
)
plot_data$Group <- factor(plot_data$Group,levels = c("Ttr clonal cells","Non-Ttr clonal cells"))
pdf("output/DEGbarplot_TtrvsNonTtr.pdf",width = 8,height = 4)
ggplot(plot_data, aes(x = rowname, y = avg_log2FC, fill = Group)) +
  # 绘制柱子，width 控制柱子宽度
  geom_col(width = 0.8) +
  
  # 自定义颜色 (参考图中的蓝/黄配色)
  scale_fill_manual(values = c("Ttr clonal cells" = "#0073C2FF", "Non-Ttr clonal cells" = "#EFC000FF")) +
  
  # 设置 X 轴和 Y 轴标签
  labs(x = "", y = expression(log[2](fold~change)), title = "Differentially expressed genes") +
  
  # 主题美化
  theme_classic() + # 使用经典主题去掉背景网格
  theme(
    # X 轴文字旋转 90 度，垂直显示
    axis.text.x = element_text(
      angle = 90, 
      vjust = 0.5, 
      hjust = 1, 
      size = 10, 
      color = x_axis_colors
    ),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.title.y = element_text(size = 15, color = "black"),
    # 标题居中
    plot.title = element_text(hjust = 0.5, size = 16),
    
    # 图例设置
    legend.title = element_blank(), # 去掉图例标题
    legend.position = c(0.8, 0.8),  # 图例放图内部右上角 (根据需要调整坐标 0-1)
    legend.text = element_text(size = 12)
  ) +
  
  # 确保 Y 轴 0 线对齐
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5)
dev.off()





########################5 R vs NR Ttr在各阶段的比例差异#############################

##以CD8T作为分母

# 1. 读取数据与预处理
df_gex = read.delim('input/df_1216.tsv', header = T) 

# 统一亚群名称
df_gex$minor_celltype <- ifelse(df_gex$minor_celltype == "c10_CD8_Teff_GZMK", 
                                "c10_CD8_Tem/Teff_GZMK", 
                                df_gex$minor_celltype)

# 定义 CD8 亚群
cd8_clts <- c(
  "c13_CD8_IL7R",
  "c12_CD8_Temra_FGFBP2",
  "c08_CD8_Tem/Teff_HSPA1B",
  "c09_CD8_Tem/Teff_GNLY",
  "c10_CD8_Tem/Teff_GZMK",      
  "c07_CD8_Tem/Teff_TNFSF9",
  "c11_CD8_Tex_CXCL13"
)

# 2. 筛选 CD8 T 细胞 (作为分母的基底)
df_cd8 <- df_gex %>%
  filter(minor_celltype %in% cd8_clts) %>%
  filter(anatomic_site == 'tumor') %>%
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post")),
    response_status = ifelse(response_mpr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

# 3. 标记 Ttr (假设你有一个包含 Ttr 细胞 ID 的列表或数据框)
# 如果你之前是用 cell_id 列表，建议这样操作：
tTtr_ids <- read.csv("output/tumor_CXCL13Ttr_cellids.csv")$cell_id # 确保读取了ID
# 或者如果你已经有了 df_tTtr 且里面有 cell_id 列：
tTtr_ids <- df_tTtr$cell_id 

df_cd8 <- df_cd8 %>%
  mutate(Ttr_Status = ifelse(cell_id %in% tTtr_ids, "Ttr", "Non-Ttr"))

# 4. 计算分母 (每个病人每个阶段的总 CD8 细胞数)
total_cd8_counts <- df_cd8 %>%
  group_by(patient, treatment_stage) %>%
  summarise(total_n = n(), .groups = "drop")

# 5. 计算分子并合并 (Ttr 细胞数)
input <- df_cd8 %>%
  group_by(patient, treatment_stage, response_status, group_label, Ttr_Status) %>%
  summarise(n_subset = n(), .groups = "drop") %>%
  
  # 关键：补全缺失值。如果某个病人没有 Ttr，如果不补全，他就会从数据中消失，而不是频率为0
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           Ttr_Status = c("Ttr", "Non-Ttr"), 
           fill = list(n_subset = 0)) %>%
  
  # 合并分母
  left_join(total_cd8_counts, by = c("patient", "treatment_stage")) %>%
  
  # 计算频率
  mutate(freq = n_subset / total_n) %>%
  
  # 移除无效数据 (防止分母为0的情况，虽然一般不会有)
  filter(total_n > 0)

# 设置因子水平
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
input$group_label <- factor(input$group_label, levels = target_order)

# 6. 绘图
# pdf(file = "output/Boxplot_Ttr_Proportion_in_CD8.pdf", width = 8, height = 6)

# *** 关键修正 ***：绘图前只保留 Ttr_Status == "Ttr" 的行
plot_data <- input %>% filter(Ttr_Status == "Ttr")
pdf("output/Boxplot_TtrCD8T.pdf",width = 10,height = 6)
ggplot(plot_data, aes(x = group_label, y = freq)) +
  geom_boxplot(aes(color = group_label), outlier.shape = NA, lwd = 0.8, width = 0.5, fill = NA) +
  geom_jitter(aes(color = group_label), size = 1.5, width = 0.2) + # 使用 geom_jitter 替代 geom_point + position
  theme_pubr() + 
  labs(x = "", y = "Frequency (% of CD8+ T)", title = "Tumor-reactive-like CD8+T cells") + # 修正 Y 轴标签
  scale_color_manual(values = c(
    "NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF","NR.Post"="#003C67FF",
    "R.Pre"="#CD534CFF","R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  scale_y_continuous(labels = scales::percent) + # 自动把 0.1 变成 10%
  theme(
    strip.text.x = element_text(size = 15),
    strip.background = element_rect(fill = NA, color = 'white', size = 1), 
    axis.text.x = element_text(size = 15, angle = 45, hjust = 1, vjust = 1), 
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15),
    plot.title = element_text(hjust = 0.5, size = 18),
    legend.position = 'none',
    plot.margin = margin(t = 20, r = 20, b = 10, l = 10)
  )
dev.off()
#calculating p
my_comparisons <- list(
  c("NR.Pre", "R.Pre"),
  c("NR.On", "R.On"),
  c("NR.Post", "R.Post"),
  c("R.Pre","R.On"),
  c("R.Pre","R.Post"),
  c("R.On","R.Post"),
  c("NR.Pre","NR.On"),
  c("NR.On","NR.Post"),
  c("NR.Pre","NR.Post")
)
stat_result <- plot_data %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.5)
print(tmp)

## 以CD45为分母

df_gex <- read.delim('input/df_1216.tsv', header = T) 
df_gex$minor_celltype <- ifelse(df_gex$minor_celltype == "c10_CD8_Teff_GZMK", 
                                "c10_CD8_Tem/Teff_GZMK", 
                                df_gex$minor_celltype)
cd45_majors <- c("B cell", "Myeloid cell", "T&ILC cell")

df_cd45 <- df_gex %>%
  filter(major_celltype %in% cd45_majors) %>%
  filter(anatomic_site == 'tumor') %>%
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post")),
    response_status = ifelse(response_mpr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

tTtr_ids <- read.csv("output/tumor_CXCL13Ttr_cellids.csv")$cell_id 
# 或者是 df_tTtr$cell_id

df_cd45 <- df_cd45 %>%
  mutate(Ttr_Status = ifelse(cell_id %in% tTtr_ids, "Ttr", "Non-Ttr"))

# 4. 计算分母 (每个病人每个阶段的总 CD45+ 细胞数)
total_cd45_counts <- df_cd45 %>%
  group_by(patient, treatment_stage) %>%
  summarise(total_n = n(), .groups = "drop")

# 5. 计算分子并合并 (Ttr 细胞数)
input <- df_cd45 %>%
  group_by(patient, treatment_stage, response_status, group_label, Ttr_Status) %>%
  summarise(n_subset = n(), .groups = "drop") %>%
  
  # 关键：补全缺失值。
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           Ttr_Status = c("Ttr", "Non-Ttr"), 
           fill = list(n_subset = 0)) %>%
  
  # 合并分母 (使用新的 CD45 总数)
  left_join(total_cd45_counts, by = c("patient", "treatment_stage")) %>%
  
  # 计算频率 (Ttr count / Total CD45 count)
  mutate(freq = n_subset / total_n) %>%
  
  # 移除无效数据
  filter(total_n > 0)

# 设置因子水平
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
input$group_label <- factor(input$group_label, levels = target_order)

plot_data <- input %>% filter(Ttr_Status == "Ttr")

pdf("output/Boxplot_Ttr_in_CD45.pdf", width = 10, height = 6)
ggplot(plot_data, aes(x = group_label, y = freq)) +
  geom_boxplot(aes(color = group_label), outlier.shape = NA, lwd = 0.8, width = 0.5, fill = NA) +
  geom_jitter(aes(color = group_label), size = 1.5, width = 0.2) + 
  theme_pubr() + 
  # *** 修改点：更新 Y 轴标签 ***
  labs(x = "", y = "Frequency (% of CD45+)", title = "Tumor-reactive-like CD8+T cells") + 
  scale_color_manual(values = c(
    "NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF","NR.Post"="#003C67FF",
    "R.Pre"="#CD534CFF","R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  scale_y_continuous(labels = scales::percent) + 
  theme(
    strip.text.x = element_text(size = 15),
    strip.background = element_rect(fill = NA, color = 'white', size = 1), 
    axis.text.x = element_text(size = 15, angle = 45, hjust = 1, vjust = 1), 
    axis.text.y = element_text(size = 15),
    axis.title = element_text(size = 15),
    plot.title = element_text(hjust = 0.5, size = 18),
    legend.position = 'none',
    plot.margin = margin(t = 20, r = 20, b = 10, l = 10)
  )
dev.off()

# Calculating p-values
my_comparisons <- list(
  c("NR.Pre", "R.Pre"),
  c("NR.On", "R.On"),
  c("NR.Post", "R.Post"),
  c("R.Pre","R.On"),
  c("R.Pre","R.Post"),
  c("R.On","R.Post"),
  c("NR.Pre","NR.On"),
  c("NR.On","NR.Post"),
  c("NR.Pre","NR.Post")
)

stat_result <- plot_data %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(group1, group2, p, p.adj, p.adj.signif)

tmp <- stat_result %>%
  filter(p < 0.5) # 修正：通常筛选 p < 0.05，原代码是 p < 0.5 可能偏大，按需调整
print(tmp)

############ 6 Ttr的克隆扩增和GINI系数在R/NR之间的差异##########################
### loading files
df <- read.delim("input/gex_tcr_combined_1216.tsv")

# *** 修改点 1: 读取 Ttr 细胞 ID ***
tTtr_ids <- read.csv("output/tumor_CXCL13Ttr_cellids.csv")$cell_id

############ Pre R 
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor", treatment_stage=="pre") %>%
  # *** 修改点 2: 筛选 Ttr 细胞 ***
  filter(!is.na(clone.id), cell_id %in% tTtr_ids) %>%
  # *** 修改点 3: 将 majorCluster 定义为 "Ttr" ***
  mutate(Cell_Name=cell_id, loc=anatomic_site, majorCluster="Ttr") %>%
  select(Cell_Name, clone.id, patient, majorCluster, loc)

in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run Pre R")
# 注意：如果某组细胞数太少可能会报错，建议加个判断
if(nrow(in.dat) > 10) {
  out1 <- Startrac.run(in.dat, proj="ESCC", verbose=F)
  
  ### visualization
  pdf("output/expa_Ttr_preR.pdf", width = 8, height = 8)
  Startrac::plot(out1, index.type="cluster.all", byPatient=F)
  dev.off()
} else {
  out1 <- NULL # 标记为空
}
toc()

########## Pre NR 
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor", treatment_stage=="pre") %>%
  filter(!is.na(clone.id), cell_id %in% tTtr_ids) %>%
  mutate(Cell_Name=cell_id, loc=anatomic_site, majorCluster="Ttr") %>%
  select(Cell_Name, clone.id, patient, majorCluster, loc)

in.dat <- as.data.table(in.dat)

tic("Startrac.run Pre NR")
if(nrow(in.dat) > 10) {
  out2 <- Startrac.run(in.dat, proj="ESCC", verbose=F)
  pdf("output/expa_Ttr_preNR.pdf", width = 8, height = 8)
  Startrac::plot(out2, index.type="cluster.all", byPatient=F)
  dev.off()
} else { out2 <- NULL }
toc()

######### On R 
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor", treatment_stage=="on") %>%
  filter(!is.na(clone.id), cell_id %in% tTtr_ids) %>%
  mutate(Cell_Name=cell_id, loc=anatomic_site, majorCluster="Ttr") %>%
  select(Cell_Name, clone.id, patient, majorCluster, loc)

in.dat <- as.data.table(in.dat)

tic("Startrac.run On R")
if(nrow(in.dat) > 10) {
  out3 <- Startrac.run(in.dat, proj="ESCC", verbose=F)
  pdf("output/expa_Ttr_onR.pdf", width = 8, height = 8)
  Startrac::plot(out3, index.type="cluster.all", byPatient=F)
  dev.off()
} else { out3 <- NULL }
toc()

######### On NR 
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor", treatment_stage=="on") %>%
  filter(!is.na(clone.id), cell_id %in% tTtr_ids) %>%
  mutate(Cell_Name=cell_id, loc=anatomic_site, majorCluster="Ttr") %>%
  select(Cell_Name, clone.id, patient, majorCluster, loc)

in.dat <- as.data.table(in.dat)

tic("Startrac.run On NR")
if(nrow(in.dat) > 10) {
  out4 <- Startrac.run(in.dat, proj="ESCC", verbose=F)
  pdf("output/expa_Ttr_onNR.pdf", width = 8, height = 8)
  Startrac::plot(out4, index.type="cluster.all", byPatient=F)
  dev.off()
} else { out4 <- NULL }
toc()

########## Post R 
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor", treatment_stage=="post") %>%
  filter(!is.na(clone.id), cell_id %in% tTtr_ids) %>%
  mutate(Cell_Name=cell_id, loc=anatomic_site, majorCluster="Ttr") %>%
  select(Cell_Name, clone.id, patient, majorCluster, loc)

in.dat <- as.data.table(in.dat)

tic("Startrac.run Post R")
if(nrow(in.dat) > 10) {
  out5 <- Startrac.run(in.dat, proj="ESCC", verbose=F)
  pdf("output/expa_Ttr_PostR.pdf", width = 8, height = 8)
  Startrac::plot(out5, index.type="cluster.all", byPatient=F)
  dev.off()
} else { out5 <- NULL }
toc()


######### Post NR 
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor", treatment_stage=="post") %>%
  filter(!is.na(clone.id), cell_id %in% tTtr_ids) %>%
  mutate(Cell_Name=cell_id, loc=anatomic_site, majorCluster="Ttr") %>%
  select(Cell_Name, clone.id, patient, majorCluster, loc)

in.dat <- as.data.table(in.dat)

tic("Startrac.run Post NR")
if(nrow(in.dat) > 10) {
  out6 <- Startrac.run(in.dat, proj="ESCC", verbose=F)
  pdf("output/expa_Ttr_PostNR.pdf", width = 8, height = 8)
  Startrac::plot(out6, index.type="cluster.all", byPatient=F)
  dev.off()
} else { out6 <- NULL }
toc()


### 把数据合在一起绘制箱线图
# 辅助函数：提取数据，处理可能为空的情况
extract_data <- function(out_obj, group_name) {
  if (is.null(out_obj)) return(NULL)
  out_obj@cluster.data %>% 
    mutate(group = group_name, patient = aid) %>%
    mutate(minor_celltype = majorCluster) %>% # 这里 majorCluster 已经是 "Ttr"
    select(group, patient, minor_celltype, expa, gini, NCells)
}

PreR_dat   <- extract_data(out1, "R.Pre")
PreNR_dat  <- extract_data(out2, "NR.Pre")
OnR_dat    <- extract_data(out3, "R.On")
OnNR_dat   <- extract_data(out4, "NR.On")
PostR_dat  <- extract_data(out5, "R.Post")
PostNR_dat <- extract_data(out6, "NR.Post")

df_combined <- rbind(PreR_dat, PreNR_dat, OnR_dat, OnNR_dat, PostR_dat, PostNR_dat)

# 去掉细胞数过少的数据点（增加鲁棒性，StarTrac通常建议>10或>20，这里保留你的>30设置）
df_combined <- df_combined %>%
  filter(NCells > 30)

# 定义比较的组别
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
df_combined$group <- factor(df_combined$group, levels = target_order)

# ----------------- 绘图: Expa -----------------
p_expa <- ggplot(df_combined, aes(x = group, y = expa)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_jitter(aes(color=group), size=1.5, stroke=1, width = 0.2) + # 使用 jitter 替代 point+position
  theme_pubr() + 
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  labs(x = NULL, y = "STARTRAC-Expa", title = "Tumor-reactive-like CD8+ T cells") +
  theme(strip.text.x = element_text(size = 15),
        strip.background = element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=15, angle = 45, hjust = 1, vjust = 1), 
        axis.text.y = element_text(size=15),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5, size = 18),
        legend.position = 'none',
        plot.margin = margin(t=30, l=10)
  )

pdf(file = "output/Boxplot_Expa_Ttr_byResponse.pdf", width = 10, height = 6)
print(p_expa)
dev.off()

# 统计检验 (Expa)
my_comparisons <- list(
  c("NR.Pre", "R.Pre"),
  c("NR.On", "R.On"),
  c("NR.Post", "R.Post"),
  c("R.Pre","R.On"),
  c("R.Pre","R.Post"),
  c("R.On","R.Post"),
  c("NR.Pre","NR.On"),
  c("NR.On","NR.Post"),
  c("NR.Pre","NR.Post")
)

stat_result_expa <- df_combined %>%
  group_by(minor_celltype) %>%
  wilcox_test(expa ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)

print("Expa Statistics:")
print(stat_result_expa %>% filter(p < 0.5)) # 打印显著的结果

# ----------------- 绘图: Gini -----------------
p_gini <- ggplot(df_combined, aes(x = group, y = gini)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_jitter(aes(color=group), size=1.5, stroke=1, width = 0.2) +
  theme_pubr() + 
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  labs(x = NULL, y = "STARTRAC-Gini", title = "Tumor-reactive-like CD8+ T cells") +
  theme(strip.text.x = element_text(size = 15),
        strip.background = element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=15, angle = 45, hjust = 1, vjust = 1), 
        axis.text.y = element_text(size=15),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5, size = 18),
        legend.position = 'none',
        plot.margin = margin(t=30, l=10)
  )

pdf(file = "output/Boxplot_Gini_Ttr_byResponse.pdf", width = 10, height = 6)
print(p_gini)
dev.off()

# 统计检验 (Gini)
stat_result_gini <- df_combined %>%
  group_by(minor_celltype) %>%
  wilcox_test(gini ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)

print("Gini Statistics:")
print(stat_result_gini %>% filter(p < 0.5))







#################7 Ttr的克隆动态变化在R/NR之间的差异############################
df <- read.delim("input/gex_tcr_combined_1216.tsv")
tTtr_ids <- read.csv("output/tumor_CXCL13Ttr_cellids.csv")$cell_id 

## 2. wash data (针对 Ttr 进行筛选和处理)
in.data <- df %>%
  filter(anatomic_site == "tumor") %>%
  # *** 关键修改：筛选 Ttr ID，并过滤掉无 Clone ID 的细胞 ***
  filter(cell_id %in% tTtr_ids, !is.na(clone.id)) %>%
  # *** 关键修改：将这一组细胞统一命名为 Ttr，方便函数处理 ***
  mutate(minor_celltype = "Ttr") %>%
  mutate(
    response_group = case_when(
      response_mpr == 1 ~ "R",      
      response_mpr == 0 ~ "NR",  
      TRUE ~ NA_character_
    ),
    stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.", 
      TRUE ~ NA_character_
    )
  ) %>%
  # 过滤掉无法定义的行
  filter(!is.na(response_group), !is.na(stage_group))

# --- 全局设置 ---
my_colors <- c(
  "Post=0"    = "#0073C2FF",
  "Pre<=Post" = "#EFC000FF",
  "Pre>Post"  = "#868686FF",
  "Pre=0"     = "#CD534CFF"
)

# --- 3. 定义分析核心函数 ---
plot_clonal_dynamics <- function(current_ct, data_source) {
  
  message(paste("Processing:", current_ct))
  
  # A. 提取数据
  df_subset <- data_source %>% filter(minor_celltype == current_ct)
  
  # 细胞数过少检查
  if (nrow(df_subset) < 30) {
    message("Cell count too low, skipping.")
    return(NULL)
  }
  
  #### MPR point plot
  # 计算分母：每个病人每个阶段该亚群(Ttr)的总细胞数
  df_summarized <- df_subset %>%
    mutate(stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    group_by(patient_number, stage_group) %>%
    summarise(total_cells_in_stage = n(), .groups = "drop")
  
  plot_data <- df_subset %>%
    # 仅分析 MPR 患者 (R)
    filter(response_mpr == 1) %>%
    mutate(stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    
    group_by(patient_number, stage_group, clone.id) %>%
    summarise(clone_size = n(), .groups = "drop") %>%
    
    ## 去掉前后克隆细胞数均小于3者
    group_by(patient_number, clone.id) %>%
    filter(any(clone_size >= 3)) %>%
    ungroup() %>%
    
    # 关联分母
    left_join(df_summarized, by = c("patient_number", "stage_group")) %>%
    
    # 计算对数占比
    mutate(proportion_log10 = log10(clone_size / total_cells_in_stage)) %>%
    
    # 转换为宽表格式
    select(patient_number, clone.id, stage_group, clone_size, proportion_log10) %>%
    pivot_wider(
      names_from = stage_group, 
      values_from = c(clone_size, proportion_log10),
      names_glue = "{stage_group}_{.value}"
    ) %>%
    
    # 四分类逻辑判断
    mutate(category = case_when(
      is.na(`On./Post._proportion_log10`) & !is.na(`Pre._proportion_log10`) ~ "Post=0",
      !is.na(`On./Post._proportion_log10`) & is.na(`Pre._proportion_log10`) ~ "Pre=0",
      `Pre._proportion_log10` > `On./Post._proportion_log10`              ~ "Pre>Post",
      `Pre._proportion_log10` <= `On./Post._proportion_log10`             ~ "Pre<=Post",
      TRUE                                                                ~ "Unknown"
    ))
  
  plot_data <- plot_data %>%
    # 将 NA 替换为 -4 (用于可视化显示在坐标轴边缘)
    mutate(
      `Pre._proportion_log10` = replace_na(`Pre._proportion_log10`, -4),
      `On./Post._proportion_log10` = replace_na(`On./Post._proportion_log10`, -4),
      `On./Post._clone_size` = replace_na(`On./Post._clone_size`,0),
      `Pre._clone_size` = replace_na(`Pre._clone_size`,0)
    )
  
  # 绘图 P1 (MPR Scatter)
  p1 <- ggplot(plot_data, aes(
    x = `Pre._proportion_log10`, 
    y = `On./Post._proportion_log10`, 
    size = `Pre._clone_size` + `On./Post._clone_size`, 
    color = category
  )) +
    geom_point(alpha = 0.6) + 
    scale_x_continuous(limits = c(-4, max(plot_data$`Pre._proportion_log10`, na.rm = TRUE) + 0.5)) + 
    scale_y_continuous(limits = c(-4, max(plot_data$`On./Post._proportion_log10`, na.rm = TRUE) + 0.5)) + 
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    labs(
      title = paste("Tumor-reactive-like cells", "Clonal Dynamics in MPR(R) Patients", sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.Ttr))"), # 修正标签
      y = expression(Log[10] * "(Proportion(% On./Post Ttr))"), # 修正标签
      size = "Clone Size", 
      color = "Clone Category"
    ) +
    theme_pubr() + 
    scale_color_manual(values = my_colors) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "none",
      title = element_text(size=12),
      axis.title = element_text(size = 12)
    )
  
  #### MPR barplot
  df_clone <- plot_data %>%
    group_by(category) %>%
    summarise(value = n()) %>%
    mutate(method = "Clone")
  
  df_cell <- plot_data %>%
    group_by(category) %>%
    summarise(value = sum(`On./Post._clone_size` + `Pre._clone_size`)) %>%
    mutate(method = "Cell")
  
  plot_df <- bind_rows(df_clone, df_cell) %>%
    mutate(method = factor(method, levels = c("Clone", "Cell"))) %>%
    mutate(category_ft = factor(category, levels = c("Post=0", "Pre>Post", "Pre<=Post", "Pre=0")))
  
  # 绘图 P2 (MPR Bar)
  p2 <- ggplot(plot_df, aes(x = method, y = value, fill = category_ft)) +
    geom_bar(stat = "identity", position = "fill", width = 0.7) +
    scale_y_continuous(labels = percent_format()) +
    labs(x = NULL, y = "Percentage", fill = "Category") +
    theme_pubr() + 
    scale_fill_manual(values = my_colors) +
    theme(
      legend.position = "right",
      title = element_text(size=15),
      axis.title = element_text(size = 15)
    )
  
  #### Non-MPR point plot
  # 计算分母 (NR)
  df_summarized_nr <- df_subset %>%
    mutate(stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    group_by(patient_number, stage_group) %>%
    summarise(total_cells_in_stage = n(), .groups = "drop")
  
  plot_data_nr <- df_subset %>%
    # 仅分析 Non-MPR 患者 (NR)
    filter(response_mpr == 0) %>%
    mutate(stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    group_by(patient_number, stage_group, clone.id) %>%
    summarise(clone_size = n(), .groups = "drop") %>%
    group_by(patient_number, clone.id) %>%
    filter(any(clone_size >= 3)) %>%
    ungroup() %>%
    left_join(df_summarized_nr, by = c("patient_number", "stage_group")) %>%
    mutate(proportion_log10 = log10(clone_size / total_cells_in_stage)) %>%
    select(patient_number, clone.id, stage_group, clone_size, proportion_log10) %>%
    pivot_wider(
      names_from = stage_group, 
      values_from = c(clone_size, proportion_log10),
      names_glue = "{stage_group}_{.value}"
    ) %>%
    mutate(category = case_when(
      is.na(`On./Post._proportion_log10`) & !is.na(`Pre._proportion_log10`) ~ "Post=0",
      !is.na(`On./Post._proportion_log10`) & is.na(`Pre._proportion_log10`) ~ "Pre=0",
      `Pre._proportion_log10` > `On./Post._proportion_log10`              ~ "Pre>Post",
      `Pre._proportion_log10` <= `On./Post._proportion_log10`             ~ "Pre<=Post",
      TRUE                                                                ~ "Unknown"
    ))
  
  plot_data_nr <- plot_data_nr %>%
    mutate(
      `Pre._proportion_log10` = replace_na(`Pre._proportion_log10`, -4),
      `On./Post._proportion_log10` = replace_na(`On./Post._proportion_log10`, -4),
      `On./Post._clone_size` = replace_na(`On./Post._clone_size`,0),
      `Pre._clone_size` = replace_na(`Pre._clone_size`,0)
    )
  
  # 绘图 P3 (Non-MPR Scatter)
  p3 <- ggplot(plot_data_nr, aes(
    x = `Pre._proportion_log10`, 
    y = `On./Post._proportion_log10`, 
    size = `Pre._clone_size` + `On./Post._clone_size`, 
    color = category
  )) +
    geom_point(alpha = 0.6) + 
    scale_x_continuous(limits = c(-4, max(plot_data_nr$`Pre._proportion_log10`, na.rm = TRUE) + 0.5)) + 
    scale_y_continuous(limits = c(-4, max(plot_data_nr$`On./Post._proportion_log10`, na.rm = TRUE) + 0.5)) + 
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    labs(
      title = paste("Tumor-reactive-like cells", "Clonal Dynamics in Non-MPR(NR) Patients", sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.Ttr))"),
      y = expression(Log[10] * "(Proportion(% On./Post Ttr))"),
      size = "Clone Size", 
      color = "Clone Category"
    ) +
    theme_pubr() + 
    scale_color_manual(values = my_colors) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "none",
      title = element_text(size=12),
      axis.title = element_text(size = 12)
    )
  
  #### Non-MPR barplot
  df_clone_nr <- plot_data_nr %>%
    group_by(category) %>%
    summarise(value = n()) %>%
    mutate(method = "Clone")
  
  df_cell_nr <- plot_data_nr %>%
    group_by(category) %>%
    summarise(value = sum(`On./Post._clone_size` + `Pre._clone_size`)) %>%
    mutate(method = "Cell")
  
  plot_df_nr <- bind_rows(df_clone_nr, df_cell_nr) %>%
    mutate(method = factor(method, levels = c("Clone", "Cell"))) %>%
    mutate(category_ft = factor(category, levels = c("Post=0", "Pre>Post", "Pre<=Post", "Pre=0")))
  
  # 绘图 P4 (Non-MPR Bar)
  p4 <- ggplot(plot_df_nr, aes(x = method, y = value, fill = category_ft)) +
    geom_bar(stat = "identity", position = "fill", width = 0.7) +
    scale_y_continuous(labels = percent_format()) +
    labs(x = NULL, y = "Percentage", fill = "Category") +
    theme_pubr() + 
    scale_fill_manual(values = my_colors) +
    theme(
      legend.position = "right",
      title = element_text(size=15),
      axis.title = element_text(size = 15)
    )
  
  # 拼图返回
  final_design <- p1 + p2 + p3 + p4 + plot_layout(ncol=2, guides = "collect")
  return(final_design)
}

# --- 4. 执行并输出 PDF ---
pdf("output/Clonal_Dynamics_Report_Ttr.pdf", width = 12, height = 10)

# 仅对 Ttr 执行一次
tryCatch({
  p <- plot_clonal_dynamics("Ttr", in.data)
  if (!is.null(p)) print(p)
}, error = function(e) {
  message(paste("Error plotting Ttr:", e$message))
})

dev.off()
message("PDF 文件已生成！")

