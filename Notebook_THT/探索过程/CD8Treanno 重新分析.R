####
##这个脚本就是用于绘制重新注释的CD8T细胞的UMAP,组织分布,打分
## 2026/2/25 THT
####

###目录
##1 UMAP
##2 组织富集热图
##3 组织分布柱状图
##4 打分箱线图
## Tmp-Tex和Texp打分
## Tmp 看一下 CXCR4 CD69 ZFP36L2三个基因在R和NR间的差异
##5-1 瘤内各亚群比例的动态变化-箱线图+UMAP+相关性点图
##5-2 各个亚群在基线的比例与影像退缩率的相关性
##5-3 瘤内各亚群比例的动态变化-freq change的箱线图
## Tmp-c01在pCR和Non-pCR的基线浸润比例是否有差异
##5-2 各个亚群在基线的比例与影像退缩率的相关性
##6-1 各亚群的扩增指数和Gini指数-箱线图+柱状图+散点图
##7 各亚群的相互转化-总的和瘤内-热图
##8 各亚群前后变化的桑基图
##9 Tmp-治疗后Tex-Tem与其它Tem的转录组差异
##10 各亚群的克隆动态变化
##11 c01的增长来源
##12 CD4及CD8的GSEA分析
##13 CD8T各亚群被调控的情况-cellchat 作为接收方的受配体数目
##14 CD8T各亚群被调控的情况-NicheNet 哪些配体起到了主要作用
##15 CD8T各亚群趋化因子受体的表达情况






setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

## loading pkgs
library(dplyr)
library(tidyr)
library(pheatmap)
library(grid)
library(Seurat)
library(UCell)
library(ggpubr)
library(rstatix)
library(patchwork)
library(ggplot2)
library(ggrepel)
library(tibble) # 用于 rownames_to_column
library(readr)
library(sceasy)
library(reticulate)
library(ggalluvial)
library(VISION)
library(scales)
library(stringr)
library(org.Mm.eg.db)
library(babelgene)
library(clusterProfiler)
library(ggraph)
library(igraph)
library(tidygraph)
library(tidydr)
library(data.table)
library(tictoc)
library(Startrac)

## loading data
df_gex <- read.delim("input/df_CD8T_225.tsv")
df_regression <- read.csv("input/影像缓解率.csv",fileEncoding = "GBK")
df_regression$住院号[which(df_regression$住院号==2306458)] <- 2306548
df_regression$退缩比例 <- as.numeric(gsub("%", "", df_regression$退缩比例))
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

## set color
cd8t_subtype_col <- c(
  "CD8_c01_Tem/Teff_CXCR4"= '#F2D7D0',
  "CD8_c02_Tem/Teff_CCL5"= '#E8A7BA',
  "CD8_c03_Tex_CXCL13"='#8A7FA0',
  "CD8_c04_Tex_GNLY"= '#F4EFA9',
  "CD8_c05_Tex_IFNG"= '#E77772',
  "CD8_c06_T_IL7R"= '#4D4199',
  "CD8_c07_Temra_FGFBP2"= '#F1B9AE'
)


#########################1 UMAP##################################
pdf(file="output/UMAP_CD8Treanno.pdf",width = 10,height = 6)
df_gex %>% 
  ggplot(aes(x=minor_umap1, y=minor_umap2, color=minor_celltype)) + 
  geom_point(size=.5, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  scale_color_manual(values = cd8t_subtype_col, name='Subtypes') + 
  labs(x="UMAP1",y="UMAP2",title="Cell subsets in CD8+ T cells\n(N = 66,799 cells)")+
  theme( plot.title = element_text(size = 22, hjust = 0.5),
         plot.margin = margin(t = 60, r = 60, b = 60, l = 60, unit = "pt"),
         panel.grid = element_blank(),
         axis.line = element_blank(),        # 去掉坐标轴线条
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 15, face = 'bold'),
         legend.key.size = unit(1.4,'line'),
         legend.text = element_text(size = 16),
         legend.title = element_text(size = 18),
         legend.position = 'right')+
  guides(colour = guide_legend(override.aes = list(size=5, alpha = 1)))
dev.off()


########################2 组织富集热图###########################
# 定义计算函数
calculate_RoRe <- function(df, cluster_col, tissue_col) {
  
  # 1. 创建列联表 (Counts Table)
  # 行为 Cluster，列为 Tissue
  counts_matrix <- table(df[[cluster_col]], df[[tissue_col]])
  
  # 2. 计算 Ro (Observed Ratio)
  # 计算每一行（每个Cluster）中，各 Tissue 的比例
  # prop.table(x, 1) 表示按行求比例
  Ro <- prop.table(counts_matrix, margin = 1)
  
  # 3. 计算 Re (Expected Ratio)
  # 计算整个数据集（所有Cluster合计）中，各 Tissue 的背景比例
  # colSums 计算每种 Tissue 的总细胞数，除以总细胞数
  Re <- colSums(counts_matrix) / sum(counts_matrix)3+9
  
  # 4. 计算 Ro/Re
  # 注意：Ro 是矩阵，Re 是向量。
  # R语言中矩阵除以向量是按列进行的，需要利用转置技巧或 sweep 函数
  # 这里的逻辑是：Ro的每一行（每个Cluster）都要除以同样的 Re（背景分布）
  Ro_Re_matrix <- t(t(Ro) / Re)
  
  return(Ro_Re_matrix)
}


# 计算矩阵
ro_re_mat <- calculate_RoRe(df = df_gex, 
                            cluster_col = "minor_celltype", 
                            tissue_col = "Tissue") # 改成你的组织列名

# 查看结果
print(ro_re_mat)

## 绘制CD8热图
data_toplot <- ro_re_mat[grep("CD8", rownames(ro_re_mat)), ]
desired_order <- c("Blood", "Tumor") 
existing_cols <- intersect(desired_order, colnames(data_toplot))
data_toplot_sorted <-data_toplot[, existing_cols]

pdf(file = "output/CD8Treanno_tissuedistri.pdf",height = 6,width = 6)
pheatmap(data_toplot_sorted,
         cluster_rows = FALSE, 
         cluster_cols = FALSE, 
         display_numbers = FALSE, 
         color = colorRampPalette(c("white", "#D73027"))(100),
         breaks = seq(0, 3, length.out = 101), 
         border_color = "black",
         cellwidth = 30, 
         cellheight = 15,
         main = ""  # <--- 【核心修改】：先不在这里写标题
)

# 2. 画完图后，立刻运行下面这行代码加上不加粗的标题
grid.text("Tissue Distribution (Ro/Re)", 
          x=0.45,
          y = 0.7,  # 控制标题的高度，0.98 差不多在最顶端
          gp = gpar(fontsize = 16, fontface = "plain")) # fontface="plain" 就是正常的、不加粗的字体

dev.off()

########################3 组织分布柱状图##########################
celltype_levels <- names(cd8t_subtype_col)

plot_data <- df_gex %>%
  mutate(
    Stage = factor(Stage, levels = c("Pre", "On", "Post")),
    minor_celltype = factor(minor_celltype, levels = celltype_levels)) %>%
  filter(Tissue=="Tumor") %>%
  group_by(Stage,minor_celltype) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(freq = n / sum(n)) %>%
  
  # 3. 关键：将 Stage 转换为数字，以便画连续的面积图 (Area Plot)
  mutate(Stage_num = case_when(
    Stage == "Pre" ~ 1,
    Stage == "On" ~ 2,
    Stage == "Post" ~ 3
  ))

### area plot
p1 <- ggplot(plot_data, aes(x = Stage_num, y = freq, fill = minor_celltype)) +
  geom_area(alpha = 0.9, size = 0.5, color = NA) + # color=NA 去掉面积块之间的轮廓线，看起来更干净
  
  scale_x_continuous(
    breaks = c(1, 2, 3), 
    labels = c("Pre", "On", "Post"),
    expand = expansion(mult = c(0.05, 0.05)) # X轴左右留白
  ) +
  scale_y_continuous(
    labels = scales::percent, 
    expand = expansion(mult = c(0.02, 0.05)) # Y轴：底部贴合(0)，顶部留白(10%)
  ) +
  
  # --- 样式美化 ---
  theme_pubr() +
  scale_fill_manual(values = cd8t_subtype_col) + 
  labs(x = "", y = "Proportion", 
       title = "Tumor",
       fill = "Cell Type") +
  
  theme(
    # 去掉X轴原本的刻度线，因为有白色虚线了
    axis.ticks.x = element_blank(),
    axis.text.x = element_text(size=15, vjust = -1), 
    axis.text.y = element_text(size=15),
    axis.title = element_text(size = 18),
    axis.line = element_line(size = .5),
    plot.title = element_text(hjust = 0.5,size = 22),
    legend.position = 'none',
    # 调整边距
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  )
plot_data2 <- df_gex %>%
  filter(Tissue=="Blood") %>%
  group_by(Stage,minor_celltype) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(freq = n / sum(n))

# 2. 绘图：单根柱状图
p2 <- ggplot(plot_data2, aes(x = Stage, y = freq, fill = minor_celltype)) +
  geom_bar(stat = "identity", position = "stack") + # width=0.5 让柱子细一点
  theme_pubr() +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0.02, 0.05))) +
  scale_fill_manual(values = cd8t_subtype_col) +
  
  labs(x = "", y = "", 
       title = "Blood",
       fill = "Cell Type") +
  
  theme(
    # 去掉X轴原本的刻度线，因为有白色虚线了
    axis.ticks.x = element_blank(),
    axis.text.x = element_text(size=15, vjust = -1), 
    axis.text.y = element_text(size=15),
    axis.title.y = element_text(size = 18),
    axis.title.x = element_blank(),
    axis.line = element_line(size = .5),
    plot.title = element_text(hjust = 0.5,size = 22),
    legend.position = 'none',
  )

combined_plot <- p1 + p2 + plot_layout(widths = c(3, 1)) 
pdf("output/CD8reanno_subcluster_pror.pdf",width = 8,height = 6)
print(combined_plot)
dev.off()

##############################4 打分箱线图######################################
##4-1 生成对应的Seurat对象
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

if(0){
Idents(Tcell_seurat_obj) <- "minor_celltype"
receiver_celltype <- "CD8_c01_Tem/Teff_CXCR4"
related_subtypes <- c("CD8_c02_Tem/Teff_CCL5", "CD8_c03_Tex_CXCL13", 
  "CD8_c04_Tex_GNLY", "CD8_c05_Tex_IFNG", "CD8_c06_T_IL7R", "CD8_c07_Temra_FGFBP2")
deg_receiver <- FindMarkers(
  Tcell_seurat_obj,
  ident.1 = receiver_celltype,
  ident.2 = related_subtypes,
  logfc.threshold = 0,
  min.pct = 0,
  only.pos = FALSE
)

deg_receiver_up <- deg_receiver %>%
  tibble::rownames_to_column("gene") %>%
  filter(avg_log2FC > 0.5, p_val_adj < 0.05)
write.csv(deg_receiver_up,"tmp/c01_up_genes.csv",row.names = F)
}

##4-2-CD8T基因集打分
##loading data 
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
geneset_df <- wlh_db %>%
  pivot_longer(everything(), names_to = "geneset", values_to = "gene") %>%
  filter(!is.na(gene))
db <- read_csv("input/Tex_Texp_GeneSet.csv", show_col_types = FALSE) #Sade-Feldman
geneset_df1 <- db %>%
  pivot_longer(
    cols = everything(),
    names_to = "geneset",
    values_to = "gene"
  ) %>%
  filter(
    !is.na(gene),
    gene != ""
  ) %>%
  mutate(
    geneset = case_when(
      geneset %in% c(
        "Texp signature",
        "Tpex signature",
        "Texp"
      ) ~ "CD8_G",
      
      geneset %in% c(
        "Tex signature",
        "Tex"
      ) ~ "CD8_B",
      
      TRUE ~ geneset
    )
  )

geneset_df <- rbind(geneset_df1,geneset_df)
table(geneset_df$geneset)


gene_list <- split(geneset_df[[2]], geneset_df[[1]])

gene_list <- lapply(gene_list, function(x) {
  intersect(x, rownames(Tcell_seurat_obj))
})

##score
Tcell_seurat_obj <- AddModuleScore_UCell(Tcell_seurat_obj, features = gene_list)


score_columns <- c("Activation:Effector function_UCell","Adhesion_UCell","Anergy_UCell",                    
                   "Anti-apoptosis_UCell","Chemokine/Chemokine receptor_UCell","Cytokine/Cytokine receptor_UCell",
                   "Cytotoxicity_UCell", "Exhaustion_UCell","Fatty acid metabolism_UCell",       
                   "Glycolysis_UCell","IFN Response_UCell","MAPK Signaling_UCell",                
                   "Naive_UCell","NFKB Signaling_UCell","Oxidative phosphorylation_UCell",    
                   "Pro-apoptosis_UCell","Senescence_UCell","Stress response_UCell",             
                   "TCR Signaling_UCell","CD8_B_UCell","CD8_G_UCell")

data_all <- Tcell_seurat_obj@meta.data %>%
  mutate(
    # --- 1. 提取 patient_id ---
    patient_id = str_extract(sample, "\\d+$"),
    
    # --- 2. 生成 Stage ---
    Stage = case_when(
      str_detect(sample, regex("preC1", ignore_case = TRUE)) ~ "Pre",
      str_detect(sample, regex("PreC2", ignore_case = TRUE)) ~ "On",  
      str_detect(sample, regex("op", ignore_case = TRUE))    ~ "Post",
      TRUE ~ NA_character_ 
    ),
    
    # --- 3. 生成 Tissue ---
    Tissue = if_else(
      condition = str_detect(sample, regex("pbmc", ignore_case = TRUE)), 
      true      = "Blood", 
      false     = "Tumor"
    )
  ) %>%
  select(minor_celltype, Tissue, all_of(score_columns)) %>% 
  pivot_longer(
    cols = all_of(score_columns), 
    names_to = "Score_Type", 
    values_to = "Score_Value"
  ) %>%
  mutate(Score_Type = str_remove(Score_Type, "_UCell"))

## 绘制打分箱线图
## 定义需要的三种评分
target_scores <- c("Naive", "Exhaustion", "Cytotoxicity") #,"Texp signature"

# ==============================================================================
# 2. 定义分面绘图函数 (统一按 Naive 排序)
# ==============================================================================
plot_faceted_scores <- function(input_data, scores_to_plot, sort_by = "Naive", my_colors, title_text = "") {
  
  # 1. 筛选需要的三个评分数据
  plot_df <- input_data %>% 
    filter(Score_Type %in% scores_to_plot)
  
  # 2. 关键步骤：单独提取出用于排序的评分 (Naive)，计算其中位数并获取排序后的因子 levels
  sort_df <- plot_df %>% filter(Score_Type == sort_by)
  # 使用 reorder 从大到小排列 (负号代表 descending)，这样在图上得分最高的会在最上方
  ordered_levels <- levels(reorder(sort_df$minor_celltype, -sort_df$Score_Value, median, na.rm = TRUE))
  
  # 3. 将全局数据的 minor_celltype 和 Score_Type 转为有序因子
  plot_df <- plot_df %>%
    mutate(
      # 应用我们刚刚基于 Naive 计算出的排序
      minor_celltype = factor(minor_celltype, levels = ordered_levels),
      # 锁定分面的从左到右显示顺序：Naive -> Exhaustion -> Cytotoxicity
      Score_Type = factor(Score_Type, levels = scores_to_plot) 
    )
  
  # 4. 绘图 (使用 facet_wrap)
  p <- ggplot(plot_df, aes(y = minor_celltype, x = Score_Value, fill = minor_celltype)) +
    geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.7, color = "black") +
    theme_pubr() +
    scale_fill_manual(values = my_colors) +
    # 按照评分类型进行分面，x轴设为自由缩放 (free_x)，排成一行3列
    facet_wrap(~ Score_Type, scales = "free_x", ncol = 4) + 
    labs(x = "Score", y = "", title = title_text) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
      axis.text.x = element_text(size = 13),
      # 分面后左侧统一共用一个Y轴，建议显示名称。如果你只想靠颜色区分，可以改回 element_blank()
      axis.text.y = element_text(size = 12), 
      axis.title = element_text(size = 14),
      axis.line = element_line(linewidth = 0.5), # 现在的 ggplot 推荐用 linewidth 替代 size
      legend.position = 'none',
      strip.text = element_text(size = 14, face = "bold"), # 分面标题的字体大小
      strip.background = element_blank(),                  # 移除分面标题的灰色背景
      panel.spacing = unit(1, "lines"),                    # 增加分面之间的间距
      plot.margin = margin(t = 15, l = 5, r = 10, b = 10) 
    )
  
  return(p)
}

# ==============================================================================
# 3. 数据处理与输出
# ==============================================================================

# --- 第一组：所有组织 ---
p_all <- plot_faceted_scores(
  input_data = data_all, 
  scores_to_plot = target_scores, 
  sort_by = "Naive", 
  my_colors = cd8t_subtype_col, 
  title_text = "" # 原来是空标题，我加了一个方便区分，你可以改为空 ""
)

# --- 第二组：仅瘤内 (Tumor Only) ---
data_tumor <- data_all %>% 
  filter(
    Tissue == "Tumor"
  ) 

p_tumor <- plot_faceted_scores(
  input_data = data_tumor, 
  scores_to_plot = target_scores, 
  sort_by = "Naive", 
  my_colors = cd8t_subtype_col, 
  title_text = "In Tumor"
)

# ==============================================================================
# 4. 直接输出PDF (不再需要 patchwork 拼图)
# ==============================================================================

pdf(file="output/CD8Treanno_subcluster_geneset_score_Sorted.pdf", width = 10, height = 6) # width 稍微加宽一点适应分面
print(p_all)
print(p_tumor)
dev.off()

print("绘图完成，文件已保存至 output/CD8Treanno_subcluster_geneset_score_Sorted.pdf")

########################## tmp Sade-Feldman的打分绘图 #################################
## 之前的代码
if(0){
Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds")
print(Tcell_seurat_obj)

##先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

##
##loading data 
db <- read_csv("input/Tex_Texp_GeneSet.csv", show_col_types = FALSE) #Sade-Feldman
geneset_df <- db %>%
  pivot_longer(everything(), names_to = "geneset", values_to = "gene") %>%
  filter(!is.na(gene))
gene_list <- split(geneset_df[[2]], geneset_df[[1]])

gene_list <- lapply(gene_list, function(x) {
  intersect(x, rownames(Tcell_seurat_obj))
})

##score
Tcell_seurat_obj <- AddModuleScore_UCell(Tcell_seurat_obj, features = gene_list)
# 找到包含 "_UCell" 的列并将其替换掉
colnames(Tcell_seurat_obj@meta.data) <- gsub("_UCell", "", colnames(Tcell_seurat_obj@meta.data))

# 1. 提取完整的元数据
meta_data <- Tcell_seurat_obj@meta.data

# 2. 第一步过滤：排除 sample 列中包含 "pbmc"（忽略大小写）的血细胞
# 注意：如果你的样本来源列名不是 "sample"（例如是 "orig.ident" 或 "source"），请将下方下划线处的 `sample` 替换为实际列名
pbmc_indices <- grepl("pbmc", meta_data$sample, ignore.case = TRUE)
non_blood_cells <- rownames(meta_data)[!pbmc_indices]

# 提取非血细胞的元数据子集，以此作为新的计算基线
meta_data_filtered <- meta_data[non_blood_cells, ]


# 3. 第二步：在非血细胞背景下，重新计算基于 UCell 得分的 Median 和 MAD
tex_scores  <- meta_data_filtered$`Tex signature`
texp_scores <- meta_data_filtered$`Texp signature`

# 计算校正后的统计阈值
thresh_tex  <- median(tex_scores, na.rm = TRUE) + 1 * mad(tex_scores, na.rm = TRUE)
thresh_texp <- median(texp_scores, na.rm = TRUE) + 1 * mad(texp_scores, na.rm = TRUE)


# 4. 筛选最终的目标细胞（满足双重打分条件）
final_selected_cells <- rownames(meta_data_filtered)[which(
  tex_scores < thresh_tex & texp_scores > thresh_texp
)]


# 5. 从原始 Seurat 对象中提取最终的子集
Tcell_target_subset <- subset(Tcell_seurat_obj, cells = final_selected_cells)


# 6. 计算最终子集中 minor_celltype 的百分比占比
plot_data <- Tcell_target_subset@meta.data %>%
  filter(!is.na(minor_celltype)) %>%  # 过滤缺失值
  count(minor_celltype) %>%
  mutate(Percentage = (n / sum(n)) * 100)


# 7. 绘制专业学术风格的降序百分比柱状图
ggplot(plot_data, aes(x = reorder(minor_celltype, -Percentage), y = Percentage)) +
  # 使用经典的石板蓝/深海蓝系微调色，适合生物信息学文章
  geom_col(fill = "#2c6e8f", width = 0.6, color = NA) + 
  # 动态添加百分比标签
  geom_text(aes(label = sprintf("%.1f%%", Percentage)), vjust = -0.5, size = 3.5, color = "black") +
  labs(
    x = "Minor Cell Type",
    y = "Percentage (%)",
    title = "Minor Cell Type Composition (Excluding PBMC & Double-Filtered)"
  ) +
  # 适度拓宽 Y 轴上边界，防止标签文字被画布切掉
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  theme_classic() + 
  theme(
    plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, face = "bold"),
    panel.grid = element_blank()
  )

# 假设你的 Seurat 对象名为 seurat_obj


####密度曲线图

# ==========================================
# 2. 提取打分数据并转换为长格式 (Long format)
# ==========================================
# 此时列名变成了 "Tex signature" 和 "Texp signature"（注意中间可能有空格，需要反引号）
plot_data <- Tcell_seurat_obj@meta.data %>%
  # 提取这两列得分
  select(`Tex signature`, `Texp signature`) %>% 
  # 将宽表转换为长表，方便 ggplot2 按组映射颜色
  pivot_longer(cols = everything(), 
               names_to = "Signature", 
               values_to = "Score")


# ==========================================
# 3. 绘制密度曲线图
# ==========================================
p <- ggplot(plot_data, aes(x = Score, fill = Signature, color = Signature)) +
  # 绘制密度图，alpha 控制透明度，使两层重叠部分可见
  geom_density(alpha = 0.5, size = 0.8) + 
  
  # 自定义颜色（可以根据个人喜好调整）
  scale_fill_manual(values = c("Tex signature" = "#E64B35FF", 
                               "Texp signature" = "#4DBBD5FF")) +
  scale_color_manual(values = c("Tex signature" = "#E64B35FF", 
                                "Texp signature" = "#4DBBD5FF")) +
  
  # 设置坐标轴标签和标题
  labs(
    x = "Signature Score", 
    y = "Density", 
    title = "Distribution of Tex and Texp Signatures"
  ) +
  
  # 使用经典的学术风格主题
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.text = element_text(color = "black", size = 11),
    axis.title = element_text(color = "black", size = 12),
    legend.position = "top", # 将图例放在顶部
    legend.title = element_blank(), # 去掉图例标题
    legend.text = element_text(size = 11)
  )

# 打印图像
print(p)

# 如果需要保存为 PDF
# ggsave("output/Signature_Density_Plot.pdf", plot = p, width = 6, height = 4)


### 拟流式图
# 假设你初步根据密度图猜测的阈值如下（你需要根据实际图表修改这两个数字）
threshold_texp <- 0.15  # Texp 得分要大于这个值
threshold_tex <- 0.10   # Tex 得分要小于这个值

# 提取数据画散点图
scatter_data <- Tcell_seurat_obj@meta.data

p_scatter <- ggplot(scatter_data, aes(x = `Tex signature`, y = `Texp signature`)) +
  # 用 hexbin 或普通散点画图（如果细胞量极大，建议用 geom_bin2d）
  geom_point(alpha = 0.4, size = 0.5, color = "grey50") +
  
  # 添加水平和垂直的阈值线（十字准星）
  geom_vline(xintercept = threshold_tex, linetype = "dashed", color = "red", size = 0.8) +
  geom_hline(yintercept = threshold_texp, linetype = "dashed", color = "red", size = 0.8) +
  
  # 标记你想要的那个象限（左上角）
  annotate("rect", xmin = -Inf, xmax = threshold_tex, 
           ymin = threshold_texp, ymax = Inf, 
           alpha = 0.2, fill = "blue") +
  annotate("text", x = min(scatter_data$`Tex signature`), 
           y = max(scatter_data$`Texp signature`), 
           label = "Target: Texp Cells", color = "blue", hjust = 0, vjust = 1, size = 5) +
  
  theme_classic() +
  labs(title = "Threshold selection for Texp population",
       x = "Tex signature Score",
       y = "Texp signature Score")

print(p_scatter)

##### 看一下各个亚群的得分箱线图
score_columns <- c("Tex signature","Texp signature")
data_all <- Tcell_seurat_obj@meta.data %>%
  mutate(
    # --- 1. 提取 patient_id ---
    patient_id = str_extract(sample, "\\d+$"),
    
    # --- 2. 生成 Stage ---
    Stage = case_when(
      str_detect(sample, regex("preC1", ignore_case = TRUE)) ~ "Pre",
      str_detect(sample, regex("PreC2", ignore_case = TRUE)) ~ "On",  
      str_detect(sample, regex("op", ignore_case = TRUE))    ~ "Post",
      TRUE ~ NA_character_ 
    ),
    
    # --- 3. 生成 Tissue ---
    Tissue = if_else(
      condition = str_detect(sample, regex("pbmc", ignore_case = TRUE)), 
      true      = "Blood", 
      false     = "Tumor"
    )
  ) %>%
  select(minor_celltype, Tissue, all_of(score_columns)) %>% 
  pivot_longer(
    cols = all_of(score_columns), 
    names_to = "Score_Type", 
    values_to = "Score_Value"
  ) 

# 定义需要的三种评分
target_scores <- c("Texp signature")

# ==============================================================================
# 2. 定义分面绘图函数 (统一按 Naive 排序)
# ==============================================================================
plot_faceted_scores <- function(input_data, scores_to_plot, sort_by = "Texp signature", my_colors, title_text = "") {
  
  # 1. 筛选需要的三个评分数据
  plot_df <- input_data %>% 
    filter(Score_Type %in% scores_to_plot)
  
  # 2. 关键步骤：单独提取出用于排序的评分 (Naive)，计算其中位数并获取排序后的因子 levels
  sort_df <- plot_df %>% filter(Score_Type == sort_by)
  # 使用 reorder 从大到小排列 (负号代表 descending)，这样在图上得分最高的会在最上方
  ordered_levels <- levels(reorder(sort_df$minor_celltype, -sort_df$Score_Value, median, na.rm = TRUE))
  
  # 3. 将全局数据的 minor_celltype 和 Score_Type 转为有序因子
  plot_df <- plot_df %>%
    mutate(
      # 应用我们刚刚基于 Naive 计算出的排序
      minor_celltype = factor(minor_celltype, levels = ordered_levels),
      # 锁定分面的从左到右显示顺序：Naive -> Exhaustion -> Cytotoxicity
      Score_Type = factor(Score_Type, levels = scores_to_plot) 
    )
  
  # 4. 绘图 (使用 facet_wrap)
  p <- ggplot(plot_df, aes(y = minor_celltype, x = Score_Value, fill = minor_celltype)) +
    geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.7, color = "black") +
    theme_pubr() +
    scale_fill_manual(values = my_colors) +
    # 按照评分类型进行分面，x轴设为自由缩放 (free_x)，排成一行3列
    facet_wrap(~ Score_Type, scales = "free_x", ncol = 3) + 
    labs(x = "Score", y = "", title = title_text) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
      axis.text.x = element_text(size = 13),
      # 分面后左侧统一共用一个Y轴，建议显示名称。如果你只想靠颜色区分，可以改回 element_blank()
      axis.text.y = element_text(size = 12), 
      axis.title = element_text(size = 14),
      axis.line = element_line(linewidth = 0.5), # 现在的 ggplot 推荐用 linewidth 替代 size
      legend.position = 'none',
      strip.text = element_text(size = 14, face = "bold"), # 分面标题的字体大小
      strip.background = element_blank(),                  # 移除分面标题的灰色背景
      panel.spacing = unit(1, "lines"),                    # 增加分面之间的间距
      plot.margin = margin(t = 15, l = 5, r = 10, b = 10) 
    )
  
  return(p)
}

# ==============================================================================
# 3. 数据处理与输出
# ==============================================================================

# --- 第二组：仅瘤内 (Tumor Only) ---
data_tumor <- data_all %>% 
  filter(
    Tissue == "Tumor"
  ) 

p_tumor <- plot_faceted_scores(
  input_data = data_tumor, 
  scores_to_plot = target_scores, 
  sort_by = "Texp signature", 
  my_colors = cd8t_subtype_col, 
  title_text = "In Tumor"
)

# ==============================================================================
# 4. 直接输出PDF (不再需要 patchwork 拼图)
# ==============================================================================
print(p_tumor)
}

## 需要先在上一步打好分数
grep(
  "CD8_[GB].*UCell",
  colnames(Tcell_seurat_obj@meta.data),
  value = TRUE
)

## 绘制打分的UMAP
score_colors <- c(
  "#0A3D7C",  # 低分
  "#F6F6F6",  # 中间
  "#810426"   # 高分
)

umap_score_data <- Tcell_seurat_obj@meta.data %>%
  mutate(
    cell_id = rownames(Tcell_seurat_obj@meta.data)
  )

required_columns <- c(
  "minor_UMAP1",
  "minor_UMAP2",
  "CD8_G_UCell",
  "CD8_B_UCell"
)

missing_columns <- setdiff(
  required_columns,
  colnames(umap_score_data)
)

if (length(missing_columns) > 0) {
  stop(
    "metadata中缺少以下列：",
    paste(missing_columns, collapse = ", ")
  )
}

## 绘制CD8_G评分UMAP
plot_data_cd8g <- umap_score_data %>%
  filter(
    !is.na(minor_UMAP1),
    !is.na(minor_UMAP2),
    !is.na(CD8_G_UCell)
  ) %>%
  arrange(CD8_G_UCell)
p_umap_cd8g <- ggplot(
  plot_data_cd8g,
  aes(
    x = minor_UMAP1,
    y = minor_UMAP2,
    color = CD8_G_UCell
  )
) +
  geom_point(
    size = 0.25,
    alpha = 0.9
  ) +
  scale_color_gradientn(
    colors = score_colors,
    values = c(0, 0.5, 1),
    name = "CD8_G\nUCell score"
  ) +
  coord_fixed() +
  labs(
    title = NULL,
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme_dr() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_blank(),        # 去掉坐标轴线条
    axis.ticks = element_blank(),       # 去掉刻度线
    axis.text = element_blank(),        # 去掉刻度标签（如数值）
    plot.title = element_text(
      hjust = 0.5,
      size = 16,
      face = "bold"
    ),
    legend.position = "right",
    legend.title = element_text(
      size = 10
    ),
    legend.text = element_text(
      size = 9
    ),
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 5,
      l = 5
    )
  )

print(p_umap_cd8g)
ggsave(
  filename = "output/CD8_G_UCell_UMAP.pdf",
  plot = p_umap_cd8g,
  width = 6,
  height = 5
)


### 绘制CD8_B评分UMAP
plot_data_cd8b <- umap_score_data %>%
  filter(
    !is.na(minor_UMAP1),
    !is.na(minor_UMAP2),
    !is.na(CD8_B_UCell)
  ) %>%
  arrange(CD8_B_UCell)
p_umap_cd8b <- ggplot(
  plot_data_cd8b,
  aes(
    x = minor_UMAP1,
    y = minor_UMAP2,
    color = CD8_B_UCell
  )
) +
  geom_point(
    size = 0.25,
    alpha = 0.9
  ) +
  scale_color_gradientn(
    colors = score_colors,
    values = c(0, 0.5, 1),
    name = "CD8_B\nUCell score"
  ) +
  coord_fixed() +
  labs(
    title = NULL,
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme_void() +
  theme(
    panel.grid = element_blank(),
    axis.line = element_blank(),        # 去掉坐标轴线条
    axis.ticks = element_blank(),       # 去掉刻度线
    axis.text = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      size = 16,
      face = "bold"
    ),
    legend.position = "right",
    legend.title = element_text(
      size = 10
    ),
    legend.text = element_text(
      size = 9
    ),
    plot.margin = margin(
      t = 5,
      r = 5,
      b = 5,
      l = 5
    )
  )

print(p_umap_cd8b)


p_umap_combined <- p_umap_cd8g + p_umap_cd8b +
  plot_layout(
    nrow = 1
  )

print(p_umap_combined)

ggsave(
  filename = "output/CD8_G_CD8_B_UCell_UMAP.pdf",
  plot = p_umap_combined,
  width = 12,
  height = 5
)

## 绘制CD8_G/CD8_B比值的箱线图
# ============================================================================
# 每个细胞计算CD8_G/CD8_B评分比值
# ============================================================================

epsilon <- 1e-4

plot_ratio_data <- Tcell_seurat_obj@meta.data %>%
  filter(
    !is.na(minor_celltype),
    !is.na(CD8_G_UCell),
    !is.na(CD8_B_UCell)
  ) %>%
  mutate(
    # 原始比值
    CD8_G_B_ratio = (
      CD8_G_UCell + epsilon
    ) / (
      CD8_B_UCell + epsilon
    ),
    
    # 推荐用于绘图的log2比值
    CD8_G_B_log2ratio = log2(
      CD8_G_B_ratio
    )
  )

cluster_order <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG",
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2"
)

plot_ratio_data <- plot_ratio_data %>%
  mutate(
    minor_celltype = factor(
      minor_celltype,
      levels = cluster_order
    )
  ) %>%
  filter(
    !is.na(minor_celltype)
  )

p_ratio_boxplot <- ggplot(
  plot_ratio_data,
  aes(
    y = minor_celltype,
    x = CD8_G_B_log2ratio,
    fill = minor_celltype
  )
) +
  geom_boxplot(
    alpha = 0.8,
    outlier.shape = NA,
    width = 0.7,
    color = "black"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.6
  ) +
  theme_pubr() +
  scale_fill_manual(
    values = cd8t_subtype_col
  ) +
  labs(
    x = expression(
      log[2](
        (CD8[G] + epsilon) /
          (CD8[B] + epsilon)
      )
    ),
    y = NULL,
    title = "Relative CD8_G/CD8_B Signature Score"
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 18,
      face = "bold"
    ),
    axis.text.x = element_text(
      size = 13,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 12,
      color = "black"
    ),
    axis.title = element_text(
      size = 14
    ),
    axis.line = element_line(
      linewidth = 0.5
    ),
    legend.position = "none",
    plot.margin = margin(
      t = 15,
      l = 5,
      r = 10,
      b = 10
    )
  )

print(p_ratio_boxplot)

#-------------------------------------------------------------------------------
#Tmp 看一下 CXCR4 CD69 ZFP36L2三个基因在R和NR间的差异
#-------------------------------------------------------------------------------
if(1){
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(tidyr)
library(tibble)

# ==============================================================================
# 1. 提取Tumor组织细胞并映射临床信息
# ==============================================================================

df_tumor <- df_gex %>%
  filter(Tissue == "Tumor")

meta_info <- df_tumor %>%
  mutate(
    Response = case_when(
      response_mpr == 1 ~ "R",
      response_mpr == 0 ~ "NR",
      TRUE ~ NA_character_
    ),
    Patient = patient
  ) %>%
  select(
    sample,
    Patient,
    Stage,
    Response
  ) %>%
  distinct() %>%
  
  # 删除Response为NA的样本
  filter(
    !is.na(Response),
    Response %in% c("R", "NR")
  ) %>%
  column_to_rownames("sample")

cells_to_keep <- colnames(Tcell_seurat_obj)[
  Tcell_seurat_obj$sample %in% rownames(meta_info)
]

seurat_tumor <- subset(
  Tcell_seurat_obj,
  cells = cells_to_keep
)

seurat_tumor$Stage <- meta_info[
  seurat_tumor$sample,
  "Stage"
]

seurat_tumor$Response <- meta_info[
  seurat_tumor$sample,
  "Response"
]

seurat_tumor$Patient <- meta_info[
  seurat_tumor$sample,
  "Patient"
]

table(
  seurat_tumor$Response,
  useNA = "always"
)


tem_teff_clusters <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5"
)

tex_clusters <- c(
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG"
)

"minor_celltype" %in% colnames(seurat_tumor@meta.data)

table(
  seurat_tumor$minor_celltype,
  useNA = "always"
)

seurat_tumor$Tcell_subset <- case_when(
  seurat_tumor$minor_celltype %in% tem_teff_clusters ~ "Tem/Teff",
  seurat_tumor$minor_celltype %in% tex_clusters ~ "Tex",
  TRUE ~ NA_character_
)

cells_to_keep_subset <- colnames(seurat_tumor)[
  !is.na(seurat_tumor$Tcell_subset) &
    !is.na(seurat_tumor$Response) &
    seurat_tumor$Response %in% c("R", "NR")
]

seurat_tumor <- subset(
  seurat_tumor,
  cells = cells_to_keep_subset
)

seurat_tumor$Tcell_subset <- factor(
  seurat_tumor$Tcell_subset,
  levels = c("Tem/Teff", "Tex")
)

seurat_tumor$Response <- factor(
  seurat_tumor$Response,
  levels = c("R", "NR")
)

table(
  seurat_tumor$Tcell_subset,
  seurat_tumor$Response,
  useNA = "always"
)


genes_to_plot <- c(
  "CXCR4",
  "CD69",
  "ZFP36L2"
)

expr_data <- FetchData(
  seurat_tumor,
  vars = c(
    "sample",
    "Tcell_subset",
    genes_to_plot
  )
)

sample_level_df <- expr_data %>%
  filter(
    !is.na(Tcell_subset),
    Tcell_subset %in% c("Tem/Teff", "Tex")
  ) %>%
  group_by(
    sample,
    Tcell_subset
  ) %>%
  summarise(
    n_cells = n(),
    across(
      all_of(genes_to_plot),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  ) %>%
  left_join(
    meta_info %>%
      tibble::rownames_to_column("sample"),
    by = "sample"
  ) %>%
  filter(
    Stage %in% c("Pre", "On", "Post"),
    !is.na(Response),
    Response %in% c("R", "NR")
  ) %>%
  mutate(
    Stage = factor(
      Stage,
      levels = c("Pre", "On", "Post")
    ),
    Response = factor(
      Response,
      levels = c("R", "NR")
    ),
    Tcell_subset = factor(
      Tcell_subset,
      levels = c("Tem/Teff", "Tex")
    )
  )


sample_level_df %>%
  group_by(
    Tcell_subset,
    Stage,
    Response
  ) %>%
  summarise(
    n_samples = n_distinct(sample),
    median_cells_per_sample = median(n_cells),
    min_cells_per_sample = min(n_cells),
    max_cells_per_sample = max(n_cells),
    .groups = "drop"
  )

plot_paired_gene <- function(
    df,
    gene_name,
    subset_name,
    p_cutoff = 0.3
) {
  
  # ==========================================================================
  # 1. 筛选指定T细胞子集
  # ==========================================================================
  
  df_sub <- df %>%
    filter(
      as.character(Tcell_subset) == subset_name
    ) %>%
    select(
      sample,
      Patient,
      Stage,
      Response,
      Expression = all_of(gene_name)
    ) %>%
    filter(
      !is.na(Patient),
      !is.na(Stage),
      !is.na(Response),
      Response %in% c("R", "NR"),
      is.finite(Expression)
    ) %>%
    mutate(
      Stage = factor(
        Stage,
        levels = c("Pre", "On", "Post")
      ),
      Response = factor(
        Response,
        levels = c("R", "NR")
      )
    )
  
  if (nrow(df_sub) == 0) {
    stop(
      gene_name,
      "在",
      subset_name,
      "子集中没有可用于绘图的数据。"
    )
  }
  
  # 同一患者在同一Stage中如果有多个样本，先计算均值
  df_patient <- df_sub %>%
    group_by(
      Patient,
      Stage,
      Response
    ) %>%
    summarise(
      Expression = mean(
        Expression,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    filter(
      is.finite(Expression)
    )
  
  # 设置R和NR在同一个Stage中的横坐标偏移
  response_offset <- c(
    "R" = -0.18,
    "NR" = 0.18
  )
  
  stage_number <- c(
    "Pre" = 1,
    "On" = 2,
    "Post" = 3
  )
  
  df_patient <- df_patient %>%
    mutate(
      Stage_number = stage_number[as.character(Stage)],
      x_position =
        Stage_number +
        response_offset[as.character(Response)]
    )
  
  # ==========================================================================
  # 2. 同一个Response组内进行Stage之间的配对Wilcoxon检验
  # ==========================================================================
  
  calc_strict_paired_p <- function(
    data,
    stage1,
    stage2
  ) {
    
    result_list <- list()
    
    for (resp in c("R", "NR")) {
      
      data_resp <- data %>%
        filter(
          as.character(Response) == resp,
          as.character(Stage) %in% c(stage1, stage2)
        )
      
      # 找到在两个Stage中都有数据的患者
      valid_patients <- data_resp %>%
        group_by(Patient) %>%
        summarise(
          n_stage = n_distinct(Stage),
          .groups = "drop"
        ) %>%
        filter(n_stage == 2) %>%
        pull(Patient)
      
      if (length(valid_patients) >= 3) {
        
        paired_data <- data_resp %>%
          filter(
            Patient %in% valid_patients
          ) %>%
          mutate(
            Stage = as.character(Stage)
          ) %>%
          select(
            Patient,
            Stage,
            Expression
          ) %>%
          pivot_wider(
            names_from = Stage,
            values_from = Expression
          ) %>%
          filter(
            is.finite(.data[[stage1]]),
            is.finite(.data[[stage2]])
          )
        
        if (nrow(paired_data) >= 3) {
          
          test_result <- tryCatch(
            wilcox.test(
              paired_data[[stage1]],
              paired_data[[stage2]],
              paired = TRUE,
              exact = FALSE
            ),
            error = function(e) NULL
          )
          
          if (!is.null(test_result)) {
            
            result_list[[length(result_list) + 1]] <- data.frame(
              comparison_type = "Within response",
              Response = resp,
              Stage_comparison = paste(
                stage1,
                stage2,
                sep = "_vs_"
              ),
              group1 = stage1,
              group2 = stage2,
              p = test_result$p.value,
              n = nrow(paired_data),
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
    
    bind_rows(result_list)
  }
  
  stat_paired <- bind_rows(
    calc_strict_paired_p(
      df_patient,
      "Pre",
      "On"
    ),
    calc_strict_paired_p(
      df_patient,
      "On",
      "Post"
    ),
    calc_strict_paired_p(
      df_patient,
      "Pre",
      "Post"
    )
  )
  
  if (nrow(stat_paired) > 0) {
    
    stat_paired <- stat_paired %>%
      mutate(
        xmin =
          stage_number[group1] +
          response_offset[Response],
        
        xmax =
          stage_number[group2] +
          response_offset[Response]
      )
  }
  
  # ==========================================================================
  # 3. 每个Stage内比较R与NR
  # ==========================================================================
  
  calc_response_p <- function(
    data,
    stage_name
  ) {
    
    stage_data <- data %>%
      filter(
        as.character(Stage) == stage_name,
        Response %in% c("R", "NR")
      )
    
    r_values <- stage_data %>%
      filter(Response == "R") %>%
      pull(Expression)
    
    nr_values <- stage_data %>%
      filter(Response == "NR") %>%
      pull(Expression)
    
    if (
      length(r_values) >= 3 &&
      length(nr_values) >= 3
    ) {
      
      test_result <- tryCatch(
        wilcox.test(
          r_values,
          nr_values,
          paired = FALSE,
          exact = FALSE
        ),
        error = function(e) NULL
      )
      
      if (!is.null(test_result)) {
        
        return(
          data.frame(
            comparison_type = "R versus NR",
            Response = NA_character_,
            Stage_comparison = stage_name,
            group1 = "R",
            group2 = "NR",
            p = test_result$p.value,
            n = length(r_values) + length(nr_values),
            xmin =
              stage_number[stage_name] +
              response_offset["R"],
            xmax =
              stage_number[stage_name] +
              response_offset["NR"],
            stringsAsFactors = FALSE
          )
        )
      }
    }
    
    return(data.frame())
  }
  
  stat_response <- bind_rows(
    calc_response_p(
      df_patient,
      "Pre"
    ),
    calc_response_p(
      df_patient,
      "On"
    ),
    calc_response_p(
      df_patient,
      "Post"
    )
  )
  
  # ==========================================================================
  # 4. 合并统计结果，只保留p < p_cutoff
  # ==========================================================================
  
  stat_all <- bind_rows(
    stat_paired,
    stat_response
  )
  
  stat_final <- stat_all %>%
    filter(
      is.finite(p),
      p < p_cutoff
    ) %>%
    mutate(
      p.format = case_when(
        p < 0.001 ~ "p < 0.001",
        TRUE ~ paste0(
          "p = ",
          sprintf("%.3f", p)
        )
      ),
      bracket_span = xmax - xmin
    ) %>%
    arrange(
      bracket_span,
      xmin
    )
  
  # 设置P值标注高度
  y_min <- min(
    df_patient$Expression,
    na.rm = TRUE
  )
  
  y_max <- max(
    df_patient$Expression,
    na.rm = TRUE
  )
  
  y_range <- y_max - y_min
  
  if (
    !is.finite(y_range) ||
    y_range == 0
  ) {
    y_range <- max(
      abs(y_max),
      1
    )
  }
  
  if (nrow(stat_final) > 0) {
    
    stat_final <- stat_final %>%
      mutate(
        y.position =
          y_max +
          seq_len(n()) * 0.10 * y_range
      )
    
    plot_y_max <- max(
      stat_final$y.position,
      na.rm = TRUE
    ) + 0.08 * y_range
    
  } else {
    
    plot_y_max <- y_max + 0.10 * y_range
  }
  
  # 打印统计结果
  message(
    "\n",
    gene_name,
    " - ",
    subset_name,
    "：全部统计检验结果"
  )
  
  print(
    stat_all %>%
      arrange(p)
  )
  
  message(
    "图中标记了",
    nrow(stat_final),
    "个p < ",
    p_cutoff,
    "的比较。"
  )
  
  # ==========================================================================
  # 5. 绘图
  # ==========================================================================
  
  p <- ggplot(
    df_patient,
    aes(y = Expression)
  ) +
    geom_line(
      aes(
        x = x_position,
        group = Patient
      ),
      color = "grey60",
      alpha = 0.65,
      linewidth = 0.6
    ) +
    geom_boxplot(
      aes(
        x = x_position,
        group = interaction(
          Stage,
          Response
        ),
        fill = Response
      ),
      width = 0.30,
      outlier.shape = NA,
      alpha = 0.8,
      color = "black",
      linewidth = 0.7
    ) +
    geom_point(
      aes(
        x = x_position,
        fill = Response
      ),
      shape = 21,
      color = "black",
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
    scale_x_continuous(
      breaks = c(1, 2, 3),
      labels = c(
        "Pre",
        "On",
        "Post"
      ),
      limits = c(
        0.55,
        3.45
      )
    ) +
    scale_y_continuous(
      limits = c(
        min(0, y_min),
        plot_y_max
      ),
      expand = expansion(
        mult = c(0.03, 0.03)
      )
    ) +
    labs(
      x = NULL,
      y = paste0(
        gene_name,
        " expression"
      ),
      fill = "Response",
      title = paste0(
        gene_name,
        " expression in CD8+ ",
        subset_name,
        " cells"
      )
    ) +
    theme_classic(
      base_size = 14
    ) +
    theme(
      axis.text = element_text(
        color = "black"
      ),
      axis.text.x = element_text(
        angle = 0,
        hjust = 0.5
      ),
      legend.position = "top",
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 14
      ),
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 1
      )
    )
  
  # 只有存在p < p_cutoff的结果时才添加标注
  if (nrow(stat_final) > 0) {
    
    p <- p +
      stat_pvalue_manual(
        stat_final,
        xmin = "xmin",
        xmax = "xmax",
        y.position = "y.position",
        label = "p.format",
        tip.length = 0.01,
        size = 3.8,
        bracket.size = 0.5,
        inherit.aes = FALSE
      )
  }
  
  return(p)
}


p_cxcr4_temteff <- plot_paired_gene(
  sample_level_df,
  gene_name = "CXCR4",
  subset_name = "Tem/Teff",
  p_cutoff = 0.3
)

p_cxcr4_tex <- plot_paired_gene(
  sample_level_df,
  gene_name = "CXCR4",
  subset_name = "Tex",
  p_cutoff = 0.3
)

p_cd69_temteff <- plot_paired_gene(
  sample_level_df,
  gene_name = "CD69",
  subset_name = "Tem/Teff",
  p_cutoff = 0.3
)

p_zfp36l2_temteff <- plot_paired_gene(
  sample_level_df,
  gene_name = "ZFP36L2",
  subset_name = "Tem/Teff",
  p_cutoff = 0.3
)

p_zfp36l2_tex <- plot_paired_gene(
  sample_level_df,
  gene_name = "ZFP36L2",
  subset_name = "Tex",
  p_cutoff = 0.3
)

genes_to_plot <- c(
  "CXCR4",
  "CD69",
  "ZFP36L2"
)

subsets_to_plot <- c(
  "Tem/Teff",
  "Tex"
)

plot_list <- list()

for (gene_name in genes_to_plot) {
  
  for (subset_name in subsets_to_plot) {
    
    plot_name <- paste(
      gene_name,
      subset_name,
      sep = "_"
    )
    
    plot_list[[plot_name]] <- plot_paired_gene(
      df = sample_level_df,
      gene_name = gene_name,
      subset_name = subset_name,
      p_cutoff = 0.3
    )
    
    safe_subset_name <- gsub(
      "/",
      "",
      subset_name
    )
    
    output_file <- paste0(
      gene_name,
      "_",
      safe_subset_name,
      "_paired_boxplot.pdf"
    )
    
    ggsave(
      filename = output_file,
      plot = plot_list[[plot_name]],
      width = 7,
      height = 6
    )
  }
}

}



##############5-1 瘤内亚群比例的动态变化-箱线图+UMAP#############################
df_old <- read.delim('input/df_1216.tsv',header = T)
df_updated <- df_old %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )

## 箱线图
df <- df_updated %>%
  filter(major_celltype %in% c("B cell","Myeloid cell","T&ILC cell"))
clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG"
)

df_tumor_base <- df %>% 
  filter(anatomic_site == 'tumor') %>%
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post"))
  )

total_immune_counts <- df_tumor_base %>%
  group_by(patient, treatment_stage) %>%
  summarise(total_n = n(), .groups = "drop")

meta_clean <- df_tumor_base %>%
  filter(minor_celltype %in% clts) %>%
  mutate(
    response_status = ifelse(response_mpr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

input <- meta_clean %>%
  group_by(patient, treatment_stage, response_status, group_label, minor_celltype) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  # 补全缺失组合为 0
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           minor_celltype = clts, 
           fill = list(n1 = 0)) %>%
  # --- 关键修改开始 ---
  # 将之前算好的 total_immune_counts 合并进来
  left_join(total_immune_counts, by = c("patient", "treatment_stage")) %>%
  # 计算频率：分子(特定cluster) / 分母(该病人该阶段所有免疫细胞)
  mutate(freq = n1 / total_n) %>%
  # --- 关键修改结束 ---
  ungroup()

# 设置绘图顺序
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
input$group_label <- factor(input$group_label, levels = target_order)

#head(input)
#summary(input$freq)

### Plotting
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
stat_result <- input %>%
  group_by(minor_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)
plot_cluster_with_custom_p <- function(celltype_name) {
  
  # 提取该 Cluster 的绘图数据
  plot_data <- input %>% filter(minor_celltype == celltype_name)
  
  # 核心步骤：从 P 值表中找出该 Cluster 且 P < 0.3 的所有对比组
  # 转换为 list(c("group1", "group2"), ...) 格式
  current_comparisons <- stat_result %>%
    filter(minor_celltype == celltype_name & p < 0.3) %>%
    select(group1, group2) %>%
    purrr::transpose() %>%
    lapply(unlist)
  # 连线和散点共用同一个 jitter
  jitter_position <- position_jitter(
    width = 0.15,
    height = 0,
    seed = 123
  )
  # 开始绘图
  p <- ggplot(plot_data, aes(x=group_label, y=freq)) +
    # 同一患者不同时间点配对连线
    geom_line(
      aes(group = patient),
      color = "grey75",
      linewidth = 0.3,
      alpha = 0.8,
      position = jitter_position
    ) +
    geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
    geom_point(aes(color=group_label), size=1.5, stroke=1,
               position = jitter_position) +
    theme_pubr() +
    scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                  "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                  "R.On"="#A73030FF","R.Post"="#810D14FF")) +
    labs(x="", y="Frequency(% CD45)", title = celltype_name)
  
  # 只有当存在 P < 0.2 的对比时，才添加 P 值层
  if (length(current_comparisons) > 0) {
    p <- p + stat_compare_means(
      comparisons = current_comparisons,
      method = "wilcox.test",
      label = "p.value", # 显示星号
      step.increase = 0.2
    )
  }
  
  # 调整坐标轴留白和样式
  p <- p + 
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) + # 顶部留 30% 给 P 值
    theme(
      strip.text.x = element_text(size = 12),
      strip.background = element_rect(fill=NA, color = 'white', size = 1), 
      axis.text.x = element_text(size=12, angle = 45, hjust = 1, vjust = 1), 
      axis.text.y = element_text(size=12),
      axis.title = element_text(size = 12),
      axis.line = element_line(size = .5),
      plot.title = element_text(hjust = 0.5, size = 15),
      legend.position = 'none',
      plot.margin = unit(c(5, 5, 2, 5), "pt")
    )
  
  return(p)
}
# ============================================================================
# c01单独绘制并保存
# ============================================================================

c01_name <- "CD8_c01_Tem/Teff_CXCR4"

p_c01 <- plot_cluster_with_custom_p(c01_name)

p_c01_final <- wrap_plots(
  list(p_c01),
  nrow = 1
) +
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      )
    )
  )

pdf(
  file = "output/CD8_c01_TemTeff_CXCR4_Boxplot_inTumor_byResponse.pdf",
  width = 6,
  height = 6
)

print(p_c01_final)

dev.off()


# ============================================================================
# c02单独绘制并保存
# ============================================================================

c02_name <- "CD8_c02_Tem/Teff_CCL5"

p_c02 <- plot_cluster_with_custom_p(c02_name)

p_c02_final <- wrap_plots(
  list(p_c02),
  nrow = 1
) +
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      )
    )
  )

pdf(
  file = "output/CD8_c02_TemTeff_CCL5_Boxplot_inTumor_byResponse.pdf",
  width = 6,
  height = 6
)

print(p_c02_final)

dev.off()


# ============================================================================
# c03-c05三个Tex亚群排成一行并保存
# ============================================================================

tex_clusters <- c(
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG"
)

tex_plot_list <- lapply(
  tex_clusters,
  function(celltype_name) {
    plot_cluster_with_custom_p(celltype_name)
  }
)

p_tex_combined <- wrap_plots(
  tex_plot_list,
  nrow = 1
) +
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      )
    )
  )

pdf(
  file = "output/CD8_c03-c05_Tex_Boxplot_inTumor_byResponse.pdf",
  width = 18,
  height = 6
)

print(p_tex_combined)

dev.off()

### 之前5群合在一块绘图的代码

if(0){
all_clusters <- unique(input$minor_celltype)
plot_list <- lapply(seq_along(all_clusters), function(i) {
  
  celltype_name <- all_clusters[i]
  
  # 调用我们之前定义的绘图函数生成基础图
  p <- plot_cluster_with_custom_p(celltype_name)
  
  # --- 新增逻辑：如果是前 3 张图，隐藏横坐标文字 ---
  if (i <= 3) {
    p <- p + theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(), # 可选：同时隐藏刻度线
      axis.title.x = element_blank()  # 确保标题也被移除
    )
  }
  if (i %in% c(2, 4)) {
    p <- p + theme(
      axis.title.y = element_blank()
    )
  }
  
  return(p)
})
combined_plot <- wrap_plots(plot_list, nrow = 3) & 
  theme(
    # 既然第一行没文字了，我们可以让行间距更紧凑
    panel.spacing.y = unit(-0.5, "lines"), 
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
  )

combined_plot <- combined_plot + 
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 20))
  )

# 显示
print(combined_plot)
dev.off()
}
##UMAP
pdf(file="output/CD8Treanno_UMAP_byStagebyResponse.pdf",width = 6,height = 8)
df_gex %>%
  mutate(UMAP1=umap1,
         UMAP2=umap2,
         Response=ifelse(response_mpr==1,"R",
                  ifelse(response_mpr==0,"NR",NA))) %>%
  filter(Tissue=="Tumor",
         !is.na(Response)) %>%
  ggplot(aes(x=UMAP1, y=UMAP2)) + 
  facet_grid(rows=vars(factor(Stage, levels=c('Pre','On','Post'))),
             cols=vars(Response)) +
  geom_point(aes(x=UMAP1, y=UMAP2, color=minor_celltype), size=.01, alpha=1) + 
  scale_color_manual(values = cd8t_subtype_col)+
  theme_pubr() +
  labs(title = expression(underline("In Tumor")),)+
  theme(plot.title = element_text(size=22,hjust = 0.5),
        strip.text.y= element_text(angle = 0),
        strip.text = element_text(size = 18),
        strip.background =element_rect( color = NA, size = .1), 
        axis.text = element_blank(),
        axis.title = element_text(size = 18),
        axis.line = element_line(size = .8),
        legend.position = 'none',
        legend.key.size = unit(1.4,'line'),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        plot.margin = margin(b=0, l=10, t=10, r=10))
dev.off()

## Tmp-c01在pCR和Non-pCR的基线浸润比例是否有差异-没有
df_old <- read.delim('input/df_1216.tsv',header = T)
df_updated <- df_old %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )

## 箱线图
df <- df_updated %>%
  filter(major_celltype %in% c("B cell","Myeloid cell","T&ILC cell"))
clts <- c("CD8_c01_Tem/Teff_CXCR4")

df_tumor_base <- df %>% 
  filter(anatomic_site == 'tumor') %>%
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post"))
  )

total_immune_counts <- df_tumor_base %>%
  group_by(patient, treatment_stage) %>%
  summarise(total_n = n(), .groups = "drop")

meta_clean <- df_tumor_base %>%
  filter(minor_celltype %in% clts) %>%
  mutate(
    response_status = ifelse(response_pcr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

input <- meta_clean %>%
  group_by(patient, treatment_stage, response_status, group_label,minor_celltype) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  # 补全缺失组合为 0
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           minor_celltype = clts, 
           fill = list(n1 = 0)) %>%
  # --- 关键修改开始 ---
  # 将之前算好的 total_immune_counts 合并进来
  left_join(total_immune_counts, by = c("patient", "treatment_stage")) %>%
  # 计算频率：分子(特定cluster) / 分母(该病人该阶段所有免疫细胞)
  mutate(freq = n1 / total_n) %>%
  # --- 关键修改结束 ---
  ungroup()

# 设置绘图顺序
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
input$group_label <- factor(input$group_label, levels = target_order)

#head(input)
#summary(input$freq)

### Plotting
pdf(file = "output/CD8reanno_c01_Boxplot_inTumor_byCD8Minor(CD45)_byResponse.pdf",width = 6,height = 9)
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
stat_result <- input %>%
  group_by(minor_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)
plot_cluster_with_custom_p <- function(celltype_name) {
  
  # 提取该 Cluster 的绘图数据
  plot_data <- input %>% filter(minor_celltype == celltype_name)
  
  # 核心步骤：从 P 值表中找出该 Cluster 且 P < 0.3 的所有对比组
  # 转换为 list(c("group1", "group2"), ...) 格式
  current_comparisons <- stat_result %>%
    filter(minor_celltype == celltype_name & p < 0.3) %>%
    select(group1, group2) %>%
    purrr::transpose() %>%
    lapply(unlist)
  
  # 开始绘图
  p <- ggplot(plot_data, aes(x=group_label, y=freq)) +
    geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
    geom_point(aes(color=group_label), size=1.5, stroke=1, position = position_jitter(width=.15)) +
    theme_pubr() +
    scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                  "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                  "R.On"="#A73030FF","R.Post"="#810D14FF")) +
    labs(x="", y="Frequency(% CD45)", title = celltype_name)
  
  # 只有当存在 P < 0.2 的对比时，才添加 P 值层
  if (length(current_comparisons) > 0) {
    p <- p + stat_compare_means(
      comparisons = current_comparisons,
      method = "wilcox.test",
      label = "p.value", # 显示星号
      step.increase = 0.2
    )
  }
  
  # 调整坐标轴留白和样式
  p <- p + 
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) + # 顶部留 30% 给 P 值
    theme(
      strip.text.x = element_text(size = 12),
      strip.background = element_rect(fill=NA, color = 'white', size = 1), 
      axis.text.x = element_text(size=12, angle = 45, hjust = 1, vjust = 1), 
      axis.text.y = element_text(size=12),
      axis.title = element_text(size = 12),
      axis.line = element_line(size = .5),
      plot.title = element_text(hjust = 0.5, size = 15),
      legend.position = 'none',
      plot.margin = unit(c(5, 5, 2, 5), "pt")
    )
  
  return(p)
}
all_clusters <- unique(input$minor_celltype)
plot_list <- lapply(seq_along(all_clusters), function(i) {
  
  celltype_name <- all_clusters[i]
  
  # 调用我们之前定义的绘图函数生成基础图
  p <- plot_cluster_with_custom_p(celltype_name)
  
  # --- 新增逻辑：如果是前 3 张图，隐藏横坐标文字 ---
  if (i <= 3) {
    p <- p + theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(), # 可选：同时隐藏刻度线
      axis.title.x = element_blank()  # 确保标题也被移除
    )
  }
  if (i %in% c(2, 4)) {
    p <- p + theme(
      axis.title.y = element_blank()
    )
  }
  
  return(p)
})
combined_plot <- wrap_plots(plot_list, nrow = 3) & 
  theme(
    # 既然第一行没文字了，我们可以让行间距更紧凑
    panel.spacing.y = unit(-0.5, "lines"), 
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
  )

combined_plot <- combined_plot + 
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 20))
  )

# 显示
print(combined_plot)
dev.off()

## Tmp-c01在MPR和Non-MPR的血的比例是否有差异-没有
df_old <- read.delim('input/df_1216.tsv',header = T)
df_updated <- df_old %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )

## 箱线图
df <- df_updated %>%
  filter(major_celltype %in% c("B cell","Myeloid cell","T&ILC cell"))
clts <- c("CD8_c01_Tem/Teff_CXCR4")

df_tumor_base <- df %>% 
  filter(anatomic_site == 'blood') %>%
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post"))
  )

total_immune_counts <- df_tumor_base %>%
  group_by(patient, treatment_stage) %>%
  summarise(total_n = n(), .groups = "drop")

meta_clean <- df_tumor_base %>%
  filter(minor_celltype %in% clts) %>%
  mutate(
    response_status = ifelse(response_mpr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

input <- meta_clean %>%
  group_by(patient, treatment_stage, response_status, group_label,minor_celltype) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  # 补全缺失组合为 0
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           minor_celltype = clts, 
           fill = list(n1 = 0)) %>%
  # --- 关键修改开始 ---
  # 将之前算好的 total_immune_counts 合并进来
  left_join(total_immune_counts, by = c("patient", "treatment_stage")) %>%
  # 计算频率：分子(特定cluster) / 分母(该病人该阶段所有免疫细胞)
  mutate(freq = n1 / total_n) %>%
  # --- 关键修改结束 ---
  ungroup()

# 设置绘图顺序
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
input$group_label <- factor(input$group_label, levels = target_order)

#head(input)
#summary(input$freq)

### Plotting
#pdf(file = "output/CD8reanno_c01_Boxplot_inTumor_byCD8Minor(CD45)_byResponse.pdf",width = 6,height = 9)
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
stat_result <- input %>%
  group_by(minor_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)
plot_cluster_with_custom_p <- function(celltype_name) {
  
  # 提取该 Cluster 的绘图数据
  plot_data <- input %>% filter(minor_celltype == celltype_name)
  
  # 核心步骤：从 P 值表中找出该 Cluster 且 P < 0.3 的所有对比组
  # 转换为 list(c("group1", "group2"), ...) 格式
  current_comparisons <- stat_result %>%
    filter(minor_celltype == celltype_name & p < 0.3) %>%
    select(group1, group2) %>%
    purrr::transpose() %>%
    lapply(unlist)
  
  # 开始绘图
  p <- ggplot(plot_data, aes(x=group_label, y=freq)) +
    geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
    geom_point(aes(color=group_label), size=1.5, stroke=1, position = position_jitter(width=.15)) +
    theme_pubr() +
    scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                  "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                  "R.On"="#A73030FF","R.Post"="#810D14FF")) +
    labs(x="", y="Frequency(% CD45)", title = celltype_name)
  
  # 只有当存在 P < 0.2 的对比时，才添加 P 值层
  if (length(current_comparisons) > 0) {
    p <- p + stat_compare_means(
      comparisons = current_comparisons,
      method = "wilcox.test",
      label = "p.value", # 显示星号
      step.increase = 0.2
    )
  }
  
  # 调整坐标轴留白和样式
  p <- p + 
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) + # 顶部留 30% 给 P 值
    theme(
      strip.text.x = element_text(size = 12),
      strip.background = element_rect(fill=NA, color = 'white', size = 1), 
      axis.text.x = element_text(size=12, angle = 45, hjust = 1, vjust = 1), 
      axis.text.y = element_text(size=12),
      axis.title = element_text(size = 12),
      axis.line = element_line(size = .5),
      plot.title = element_text(hjust = 0.5, size = 15),
      legend.position = 'none',
      plot.margin = unit(c(5, 5, 2, 5), "pt")
    )
  
  return(p)
}
all_clusters <- unique(input$minor_celltype)
plot_list <- lapply(seq_along(all_clusters), function(i) {
  
  celltype_name <- all_clusters[i]
  
  # 调用我们之前定义的绘图函数生成基础图
  p <- plot_cluster_with_custom_p(celltype_name)
  
  # --- 新增逻辑：如果是前 3 张图，隐藏横坐标文字 ---
  if (i <= 3) {
    p <- p + theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(), # 可选：同时隐藏刻度线
      axis.title.x = element_blank()  # 确保标题也被移除
    )
  }
  if (i %in% c(2, 4)) {
    p <- p + theme(
      axis.title.y = element_blank()
    )
  }
  
  return(p)
})
combined_plot <- wrap_plots(plot_list, nrow = 3) & 
  theme(
    # 既然第一行没文字了，我们可以让行间距更紧凑
    panel.spacing.y = unit(-0.5, "lines"), 
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5)
  )

combined_plot <- combined_plot + 
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 20))
  )

# 显示
print(combined_plot)
dev.off()


#==============================================================================
##5-2 各个亚群在基线的比例与影像退缩率的相关性
#==============================================================================
df_old <- read.delim('input/df_1216.tsv',header = T)
df_updated <- df_old %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )
df_updated <- df_updated %>%
  mutate(住院号=patient_id) %>%
  left_join(df_regression,by="住院号")

df <- df_updated %>%
  filter(major_celltype %in% c("B cell","Myeloid cell","T&ILC cell"))
clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG",
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2"
)
df_base <- df %>% 
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post"))
  )

total_immune_counts <- df_base %>%
  group_by(patient, treatment_stage) %>%
  summarise(total_n = n(), .groups = "drop")

meta_clean <- df_base %>%
  filter(minor_celltype %in% clts) %>%
  mutate(
    response_status = ifelse(response_pcr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

input <- meta_clean %>%
  group_by(patient, treatment_stage, response_status, group_label,minor_celltype) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  # 补全缺失组合为 0
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           minor_celltype = clts, 
           fill = list(n1 = 0)) %>%
  # --- 关键修改开始 ---
  # 将之前算好的 total_immune_counts 合并进来
  left_join(total_immune_counts, by = c("patient", "treatment_stage")) %>%
  # 计算频率：分子(特定cluster) / 分母(该病人该阶段所有免疫细胞)
  mutate(freq = n1 / total_n) %>%
  # --- 关键修改结束 ---
  ungroup() %>%
  filter(treatment_stage=="Pre")

# 1. Extract regression proportion per patient from the base dataframe
# Ensure the column name matches your data (assuming "退缩比例")
patient_regression <- df_base %>%
  select(patient, 退缩比例) %>%
  distinct()

# If '退缩比例' is stored as a string with a percentage sign (e.g., "-20%"), 
# convert it to numeric first. Uncomment the next line if needed.
# patient_regression$退缩比例 <- as.numeric(gsub("%", "", patient_regression$退缩比例))

# 2. Join the regression data with the calculated frequencies
input_with_regression <- input %>%
  left_join(patient_regression, by = "patient")

# 3. Calculate correlation for each subpopulation (minor_celltype)
library(purrr)
library(broom)

correlation_results <- input_with_regression %>%
  # Remove rows with NA in either freq or regression to avoid calculation errors
  filter(!is.na(freq), !is.na(退缩比例)) %>%
  group_by(minor_celltype) %>%
  # Use nest and map to apply cor.test to each group
  nest() %>%
  mutate(
    cor_test = map(data, ~cor.test(.x$freq, .x$退缩比例, method = "pearson")), # Use spearman if data is not normally distributed
    tidied = map(cor_test, tidy)
  ) %>%
  unnest(tidied) %>%
  dplyr::select(minor_celltype, estimate, p.value, conf.low, conf.high) %>%
  dplyr::rename(correlation_coefficient = estimate) %>%
  arrange(p.value)

# Print the results
print(correlation_results)

##画图
# 1. 准备数据并转换为正数
plot_data <- input_with_regression %>%
  filter(!is.na(freq), !is.na(退缩比例)) %>%
  # 新增一列：取退缩比例的绝对值（使其变为正数）
  mutate(退缩正数 = abs(退缩比例)) 

# 获取所有独特的亚群名称
celltypes <- unique(plot_data$minor_celltype)

# 创建文件夹
if(!dir.exists("Correlation_Plots_Positive")) dir.create("Correlation_Plots_Positive")

# 2. 循环绘制并保存每个亚群的图
for (ct in celltypes) {
  
  # 提取当前亚群的数据
  sub_data <- plot_data %>% filter(minor_celltype == ct)
  
  # 绘图：注意这里的 y 换成了 退缩正数
  p_single <- ggplot(sub_data, aes(x = freq, y = 退缩正数)) +
    geom_point(color = "black", size = 2.5, alpha = 0.8) +
    # 添加线性拟合线和 95% 置信区间
    geom_smooth(method = "lm", formula = y ~ x, color = "blue", fill = "grey70", alpha = 0.4) +
    # 添加相关系数 R 和 P 值
    stat_cor(method = "pearson", size = 5, label.x.npc = "left", label.y.npc = "top") +
    theme_classic() + 
    labs(
      title = ct,
      x = "Proportion of Total Immune Cells",
      y = "Tumor Regression (%)" # 标签可以保持不变，或者改成 "Absolute Tumor Regression (%)"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10)
    )
  
  # 构建安全的文件名
  safe_filename <- gsub("/", "_", ct)
  file_path <- paste0("Correlation_Plots_Positive/", safe_filename, "_correlation.pdf")
  
  # 保存为 PDF
  ggsave(filename = file_path, plot = p_single, width = 5, height = 5)
  
  message(paste("Saved plot for:", ct))
}

###pre-post比例变化与影像退缩率的相关性点图
#------------------------------------------------------------------------------
# 1. 更新细胞亚群注释并合并影像退缩信息
#------------------------------------------------------------------------------
df_old <- read.delim(
  "input/df_1216.tsv",
  header = TRUE
)
df_updated <- df_old %>%
  rows_update(
    df_gex %>%
      select(cell_id, minor_celltype),
    by = "cell_id"
  )
df_updated <- df_updated %>%
  mutate(
    住院号 = patient_id
  ) %>%
  left_join(
    df_regression,
    by = "住院号"
  )

#------------------------------------------------------------------------------
# 2. 筛选免疫细胞和目标CD8 T细胞亚群
#------------------------------------------------------------------------------
df <- df_updated %>%
  filter(
    major_celltype %in% c(
      "B cell",
      "Myeloid cell",
      "T&ILC cell"
    )
  )
clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG",
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2"
)

# 这里只分析肿瘤样本
df_base <- df %>%
  filter(
    anatomic_site == "tumor",
    !is.na(response_mpr)
  ) %>%
  mutate(
    treatment_stage = str_to_title(
      treatment_stage
    ),
    treatment_stage = factor(
      treatment_stage,
      levels = c("Pre", "On", "Post")
    )
  )
#------------------------------------------------------------------------------
# 3. 计算每位患者、每个阶段的CD45+细胞总数
#------------------------------------------------------------------------------
total_immune_counts <- df_base %>%
  group_by(
    patient,
    treatment_stage
  ) %>%
  summarise(
    total_n = n(),
    .groups = "drop"
  )
#------------------------------------------------------------------------------
# 4. 计算每位患者、每个阶段、每个亚群的细胞数
#------------------------------------------------------------------------------
cluster_counts <- df_base %>%
  filter(
    minor_celltype %in% clts
  ) %>%
  group_by(
    patient,
    treatment_stage,
    minor_celltype
  ) %>%
  summarise(
    n1 = n(),
    .groups = "drop"
  )
#------------------------------------------------------------------------------
# 5. 补全缺失亚群并计算Freq(CD45)
#------------------------------------------------------------------------------
patient_stage_data <- total_immune_counts %>%
  filter(
    treatment_stage %in% c("Pre", "Post")
  )

input <- tidyr::crossing(
  patient_stage_data,
  minor_celltype = clts
) %>%
  left_join(
    cluster_counts,
    by = c(
      "patient",
      "treatment_stage",
      "minor_celltype"
    )
  ) %>%
  mutate(
    n1 = tidyr::replace_na(n1, 0L),
    freq = n1 / total_n
  ) %>%
  ungroup()

#------------------------------------------------------------------------------
# 6. 转为宽表，只保留具有Pre和Post配对样本的患者
#------------------------------------------------------------------------------

paired_input <- input %>%
  select(
    patient,
    minor_celltype,
    treatment_stage,
    freq
  ) %>%
  pivot_wider(
    names_from = treatment_stage,
    values_from = freq,
    names_prefix = "freq_"
  ) %>%
  filter(
    !is.na(freq_Pre),
    !is.na(freq_Post)
  ) %>%
  mutate(
    # 核心指标：治疗后比例减去治疗前比例
    delta_freq = freq_Post - freq_Pre
  )
paired_patient_number <- paired_input %>%
  distinct(patient) %>%
  summarise(
    n_paired_patients = n()
  )

print(paired_patient_number)

#------------------------------------------------------------------------------
# 7. 提取每位患者的影像退缩率
#------------------------------------------------------------------------------

patient_regression <- df_base %>%
  select(
    patient,
    退缩比例
  ) %>%
  filter(
    !is.na(patient),
    !is.na(退缩比例)
  ) %>%
  distinct()

# 如果退缩比例是字符型百分数，请取消下面代码的注释
#
# patient_regression <- patient_regression %>%
#   mutate(
#     退缩比例 = as.numeric(
#       gsub("%", "", 退缩比例)
#     )
#   )
#------------------------------------------------------------------------------
# 8. 合并Freq变化与影像退缩率
#------------------------------------------------------------------------------

input_with_regression <- paired_input %>%
  left_join(
    patient_regression,
    by = "patient"
  )
#------------------------------------------------------------------------------
# 9. 准备相关性分析数据
#------------------------------------------------------------------------------

plot_data <- input_with_regression %>%
  filter(
    !is.na(delta_freq),
    !is.na(退缩比例)
  ) %>%
  mutate(
    退缩正数 = abs(退缩比例)
  )
#------------------------------------------------------------------------------
# 10. 计算每个亚群的Pearson相关性
#------------------------------------------------------------------------------

correlation_results <- plot_data %>%
  group_by(minor_celltype) %>%
  nest() %>%
  mutate(
    n = map_int(
      data,
      nrow
    ),
    cor_test = map(
      data,
      ~ cor.test(
        .x$delta_freq,
        .x$退缩正数,
        method = "pearson"
      )
    ),
    tidied = map(
      cor_test,
      tidy
    )
  ) %>%
  unnest(tidied) %>%
  dplyr::select(
    minor_celltype,
    n,
    estimate,
    p.value,
    conf.low,
    conf.high
  ) %>%
  dplyr::rename(
    correlation_coefficient = estimate
  ) %>%
  arrange(p.value)

print(correlation_results)

#------------------------------------------------------------------------------
# 11. 为每个亚群分别绘图并保存
#------------------------------------------------------------------------------

celltypes <- unique(
  plot_data$minor_celltype
)

if (!dir.exists("Correlation_Plots_Pre_Post_Change")) {
  dir.create("Correlation_Plots_Pre_Post_Change")
}

for (ct in celltypes) {
  
  # 提取当前亚群的数据
  sub_data <- plot_data %>%
    filter(
      minor_celltype == ct
    )
  
  # 保持原来的绘图风格
  p_single <- ggplot(
    sub_data,
    aes(
      x = delta_freq,
      y = 退缩正数
    )
  ) +
    geom_point(
      color = "black",
      size = 2.5,
      alpha = 0.8
    ) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      color = "blue",
      fill = "grey70",
      alpha = 0.4
    ) +
    stat_cor(
      method = "pearson",
      size = 5,
      label.x.npc = "left",
      label.y.npc = "top"
    ) +
    theme_classic() +
    labs(
      title = ct,
      x = "Change in Proportion of Total Immune Cells (Post - Pre)",
      y = "Tumor Regression (%)"
    ) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 14
      ),
      axis.title = element_text(
        size = 12
      ),
      axis.text = element_text(
        size = 10
      )
    )
  
  # 构建安全文件名
  safe_filename <- gsub(
    "/",
    "_",
    ct
  )
  
  file_path <- paste0(
    "Correlation_Plots_Pre_Post_Change/",
    safe_filename,
    "_Pre_Post_change_correlation.pdf"
  )
  
  # 保存为PDF
  ggsave(
    filename = file_path,
    plot = p_single,
    width = 5,
    height = 5
  )
  
  message(
    paste(
      "Saved plot for:",
      ct
    )
  )
}

### 折线图
#==============================================================================
# 1. 数据准备
#==============================================================================

clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG"
)

df_tumor <- df_updated %>%
  filter(
    major_celltype %in% c(
      "B cell",
      "Myeloid cell",
      "T&ILC cell"
    ),
    anatomic_site == "tumor",
    !is.na(response_mpr)
  ) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(
      treatment_stage,
      levels = c("Pre", "On", "Post")
    ),
    response_status = ifelse(
      response_mpr == 1,
      "R",
      "NR"
    ),
    response_status = factor(
      response_status,
      levels = c("NR", "R")
    )
  ) %>%
  filter(
    treatment_stage %in% c("Pre", "On", "Post")
  )

#==============================================================================
# 2. 每个患者、每个阶段的CD45+细胞总数
#==============================================================================

total_immune_counts <- df_tumor %>%
  group_by(
    patient,
    response_status,
    treatment_stage
  ) %>%
  summarise(
    total_n = n(),
    .groups = "drop"
  )

#==============================================================================
# 3. 每个患者、每个阶段、每个亚群的细胞数
#==============================================================================

cluster_counts <- df_tumor %>%
  filter(
    minor_celltype %in% clts
  ) %>%
  group_by(
    patient,
    response_status,
    treatment_stage,
    minor_celltype
  ) %>%
  summarise(
    n1 = n(),
    .groups = "drop"
  )

#==============================================================================
# 4. 补齐没有检测到相应亚群的样本，并计算Freq(CD45)
#==============================================================================
patient_stage_data <- total_immune_counts %>%
  filter(
    treatment_stage %in% c("Pre", "On", "Post")
  )

frequency_data <- tidyr::crossing(
  patient_stage_data,
  minor_celltype = clts
) %>%
  left_join(
    cluster_counts,
    by = c(
      "patient",
      "response_status",
      "treatment_stage",
      "minor_celltype"
    )
  ) %>%
  mutate(
    n1 = tidyr::replace_na(n1, 0L),
    freq = n1 / total_n
  ) %>%
  ungroup()

#==============================================================================
# 5. 筛选至少具有两个治疗阶段样本的患者
#==============================================================================

eligible_patients <- total_immune_counts %>%
  distinct(
    patient,
    response_status,
    treatment_stage
  ) %>%
  group_by(
    patient,
    response_status
  ) %>%
  summarise(
    n_stages = n_distinct(treatment_stage),
    has_pre = any(treatment_stage == "Pre"),
    has_on = any(treatment_stage == "On"),
    has_post = any(treatment_stage == "Post"),
    .groups = "drop"
  ) %>%
  filter(
    n_stages >= 2
  )
plot_data <- frequency_data %>%
  semi_join(
    eligible_patients,
    by = c(
      "patient",
      "response_status"
    )
  ) %>%
  mutate(
    treatment_stage = factor(
      treatment_stage,
      levels = c("Pre", "On", "Post")
    ),
    response_status = factor(
      response_status,
      levels = c("NR", "R")
    )
  ) %>%
  arrange(
    minor_celltype,
    response_status,
    patient,
    treatment_stage
  )

#==============================================================================
# 6. 同一Response内不同阶段的配对Wilcoxon检验
#==============================================================================

stage_comparisons <- list(
  c("Pre", "On"),
  c("Pre", "Post"),
  c("On", "Post")
)

paired_test_results <- list()
result_index <- 1

for (ct in clts) {
  
  for (resp in c("NR", "R")) {
    
    current_data <- plot_data %>%
      filter(
        minor_celltype == ct,
        response_status == resp
      )
    
    for (pair in stage_comparisons) {
      
      stage1 <- pair[1]
      stage2 <- pair[2]
      
      # 转换为患者配对宽表
      paired_data <- current_data %>%
        filter(
          treatment_stage %in% c(stage1, stage2)
        ) %>%
        select(
          patient,
          treatment_stage,
          freq
        ) %>%
        pivot_wider(
          names_from = treatment_stage,
          values_from = freq
        )
      
      # 只保留同时具有这两个阶段的患者
      paired_data <- paired_data %>%
        filter(
          !is.na(.data[[stage1]]),
          !is.na(.data[[stage2]])
        )
      
      n_pairs <- nrow(paired_data)
      
      if (n_pairs >= 2) {
        
        test_result <- tryCatch(
          wilcox.test(
            paired_data[[stage1]],
            paired_data[[stage2]],
            paired = TRUE,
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
      
      paired_test_results[[result_index]] <- data.frame(
        minor_celltype = ct,
        response_status = resp,
        group1 = paste(resp, stage1, sep = "."),
        group2 = paste(resp, stage2, sep = "."),
        stage1 = stage1,
        stage2 = stage2,
        n_pairs = n_pairs,
        test = "Paired Wilcoxon signed-rank test",
        p_value = p_value
      )
      
      result_index <- result_index + 1
    }
  }
}

paired_p_values <- bind_rows(
  paired_test_results
)

#==============================================================================
# 7. 同一阶段R与NR之间的非配对Wilcoxon检验
#==============================================================================

response_test_results <- list()
result_index <- 1

for (ct in clts) {
  
  for (stage_name in c("Pre", "On", "Post")) {
    
    current_data <- plot_data %>%
      filter(
        minor_celltype == ct,
        treatment_stage == stage_name
      )
    
    nr_data <- current_data %>%
      filter(response_status == "NR") %>%
      pull(freq)
    
    r_data <- current_data %>%
      filter(response_status == "R") %>%
      pull(freq)
    
    n_nr <- length(nr_data)
    n_r <- length(r_data)
    
    if (n_nr >= 2 && n_r >= 2) {
      
      test_result <- tryCatch(
        wilcox.test(
          nr_data,
          r_data,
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
    
    response_test_results[[result_index]] <- data.frame(
      minor_celltype = ct,
      treatment_stage = stage_name,
      group1 = paste("NR", stage_name, sep = "."),
      group2 = paste("R", stage_name, sep = "."),
      n_group1 = n_nr,
      n_group2 = n_r,
      test = "Wilcoxon rank-sum test",
      p_value = p_value
    )
    
    result_index <- result_index + 1
  }
}

response_p_values <- bind_rows(
  response_test_results
)

#==============================================================================
# 8. 汇总统计结果
#==============================================================================

all_p_values <- bind_rows(
  paired_p_values %>%
    mutate(
      comparison_type = "Within-response stage comparison",
      n_group1 = n_pairs,
      n_group2 = n_pairs
    ) %>%
    select(
      minor_celltype,
      comparison_type,
      response_status,
      group1,
      group2,
      n_group1,
      n_group2,
      test,
      p_value
    ),
  
  response_p_values %>%
    mutate(
      comparison_type = "R versus NR at the same stage",
      response_status = NA_character_
    ) %>%
    select(
      minor_celltype,
      comparison_type,
      response_status,
      group1,
      group2,
      n_group1,
      n_group2,
      test,
      p_value
    )
) %>%
  group_by(
    comparison_type
  ) %>%
  mutate(
    p_adjust_BH = p.adjust(
      p_value,
      method = "BH"
    )
  ) %>%
  ungroup() %>%
  arrange(
    minor_celltype,
    comparison_type,
    p_value
  )

print(
  all_p_values,
  n = Inf
)

dir.create(
  "output",
  recursive = TRUE,
  showWarnings = FALSE
)

#==============================================================================
# 9. 单个亚群折线图函数
#==============================================================================

plot_cluster_line <- function(celltype_name) {
  
  input_single <- plot_data %>%
    filter(
      minor_celltype == celltype_name
    )
  
  p <- input_single %>%
    mutate(
      group_label = paste(
        response_status,
        treatment_stage,
        sep = "_"
      )
    ) %>%
    ggplot(
      aes(
        x = treatment_stage,
        y = freq,
        color = response_status,
        group = patient
      )
    ) +
    geom_point(
      size = 2,
      stroke = 2
    ) +
    geom_line(
      alpha = 0.5
    ) +
    scale_color_manual(
      values = c(
        "NR" = "#0073C2FF",
        "R" = "#CD534CFF"
      ),
      name = "Response"
    ) +
    xlab(
      NULL
    ) +
    ylab(
      "Frequency(%CD45+ cells)"
    ) +
    labs(
      title = paste0(
        "Cellular abundance of ",
        celltype_name
      )
    ) +
    facet_wrap(
      ~response_status
    ) +
    theme_pubr() +
    theme(
      strip.text.x = element_text(
        size = 18
      ),
      strip.background = element_rect(
        fill = NA,
        color = NA,
        size = 1
      ),
      axis.text.x = element_text(
        size = 15,
        angle = 0,
        hjust = 0.5
      ),
      axis.text.y = element_text(
        size = 15
      ),
      axis.title = element_text(
        size = 18
      ),
      axis.line = element_line(
        size = 0.8
      ),
      legend.position = "none",
      legend.key.size = unit(
        1.4,
        "line"
      ),
      legend.text = element_text(
        size = 13
      ),
      legend.title = element_text(
        size = 15,
        face = "bold"
      ),
      plot.margin = margin(
        b = 10,
        t = 10,
        l = 10,
        r = 10
      ),
      plot.title = element_text(
        size = 20
      )
    )
  
  return(p)
}

#==============================================================================
# 10. c01
#==============================================================================

c01_name <- "CD8_c01_Tem/Teff_CXCR4"

p_c01 <- plot_cluster_line(
  c01_name
)

print(p_c01)

ggsave(
  filename = "output/CD8_c01_TemTeff_CXCR4_paired_lineplot.pdf",
  plot = p_c01,
  width = 8,
  height = 6
)

#==============================================================================
# 11. c02
#==============================================================================

c02_name <- "CD8_c02_Tem/Teff_CCL5"

p_c02 <- plot_cluster_line(
  c02_name
)

print(p_c02)

ggsave(
  filename = "output/CD8_c02_TemTeff_CCL5_paired_lineplot.pdf",
  plot = p_c02,
  width = 8,
  height = 6
)

#==============================================================================
# 12. c03-c05 Tex组合图
#==============================================================================

tex_clusters <- c(
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG"
)

tex_plot_list <- lapply(
  tex_clusters,
  plot_cluster_line
)

p_tex_combined <- wrap_plots(
  tex_plot_list,
  nrow = 1,
  ncol = 3
)

print(p_tex_combined)

ggsave(
  filename = "output/CD8_c03-c05_Tex_paired_lineplots.pdf",
  plot = p_tex_combined,
  width = 24,
  height = 6
)



#-------------------------------------------------------------------------------
### 5-3 瘤内各亚群比例的动态变化-freq change的箱线图
#-------------------------------------------------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(readr)

# ============================================================
# 1. 读取数据
# ============================================================

df_cd8 <- read.delim(
  "input/df_CD8T_225.tsv",
  header = TRUE,
  stringsAsFactors = FALSE
)

df_all <- read.delim(
  "input/df_1216.tsv",
  header = TRUE,
  stringsAsFactors = FALSE
)

output_dir <- "output/R_NR_post_minus_pre_frequency"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 2. 检查并更新CD8 T细胞注释
# ============================================================

required_cd8_cols <- c("cell_id", "minor_celltype")
required_all_cols <- c(
  "cell_id",
  "major_celltype",
  "minor_celltype",
  "anatomic_site",
  "treatment_stage",
  "patient_id",
  "response_mpr"
)

if (!all(required_cd8_cols %in% colnames(df_cd8))) {
  stop("df_cd8缺少cell_id或minor_celltype列。")
}

if (!all(required_all_cols %in% colnames(df_all))) {
  stop("df_all缺少分析所需的列。")
}

# 检查CD8注释中是否存在重复cell_id
cd8_duplicate <- df_cd8 %>%
  count(cell_id) %>%
  filter(n > 1)

if (nrow(cd8_duplicate) > 0) {
  stop("df_cd8中存在重复的cell_id，请先检查。")
}

# 提取新的CD8注释
cd8_annotation <- df_cd8 %>%
  transmute(
    cell_id = as.character(cell_id),
    minor_celltype_cd8_new = as.character(minor_celltype)
  )

# 根据cell_id替换df_all中的CD8注释
df_all_updated <- df_all %>%
  mutate(cell_id = as.character(cell_id)) %>%
  left_join(cd8_annotation, by = "cell_id") %>%
  mutate(
    minor_celltype_old = minor_celltype,
    minor_celltype = if_else(
      !is.na(minor_celltype_cd8_new) &
        minor_celltype_cd8_new != "",
      minor_celltype_cd8_new,
      as.character(minor_celltype)
    )
  ) %>%
  select(-minor_celltype_cd8_new)

cat(
  "成功更新CD8注释的细胞数：",
  sum(df_all_updated$cell_id %in% df_cd8$cell_id),
  "\n"
)


# ============================================================
# 3. 筛选肿瘤组织、疗效明确、pre和post样本
# ============================================================

immune_major <- c(
  "B cell",
  "Myeloid cell",
  "T&ILC cell"
)

df_use <- df_all_updated %>%
  mutate(
    anatomic_site = tolower(trimws(as.character(anatomic_site))),
    treatment_stage = tolower(trimws(as.character(treatment_stage))),
    patient_id = as.character(patient_id),
    response_mpr = as.numeric(as.character(response_mpr)),
    Response = case_when(
      response_mpr == 1 ~ "R",
      response_mpr == 0 ~ "NR",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    anatomic_site == "tumor",
    treatment_stage %in% c("pre", "post"),
    !is.na(Response),
    !is.na(patient_id),
    patient_id != "",
    !is.na(major_celltype),
    !is.na(minor_celltype)
  )


# ============================================================
# 4. 检查每位患者的疗效信息是否一致
# ============================================================

response_check <- df_use %>%
  distinct(patient_id, Response) %>%
  count(patient_id) %>%
  filter(n > 1)

if (nrow(response_check) > 0) {
  stop(
    "以下患者存在不一致的response_mpr：",
    paste(response_check$patient_id, collapse = ", ")
  )
}


# ============================================================
# 5. 仅保留pre和post均存在的配对患者
# ============================================================

paired_patients <- df_use %>%
  distinct(patient_id, treatment_stage) %>%
  count(patient_id, name = "n_stage") %>%
  filter(n_stage == 2) %>%
  pull(patient_id)

df_use <- df_use %>%
  filter(patient_id %in% paired_patients)

patient_response <- df_use %>%
  distinct(patient_id, Response)

cat("配对患者总数：", length(paired_patients), "\n")
cat(
  "R组患者数：",
  sum(patient_response$Response == "R"),
  "\n"
)
cat(
  "NR组患者数：",
  sum(patient_response$Response == "NR"),
  "\n"
)


# ============================================================
# 6. 建立minor_celltype和major_celltype对应关系
# ============================================================

celltype_mapping <- df_use %>%
  distinct(minor_celltype, major_celltype)

# 检查一个minor_celltype是否对应多个major_celltype
mapping_check <- celltype_mapping %>%
  count(minor_celltype) %>%
  filter(n > 1)

if (nrow(mapping_check) > 0) {
  stop(
    "以下minor_celltype对应多个major_celltype：",
    paste(mapping_check$minor_celltype, collapse = ", ")
  )
}

celltype_mapping <- celltype_mapping %>%
  mutate(
    is_immune = major_celltype %in% immune_major
  )


# ============================================================
# 7. 计算各亚群的细胞数及分母
# ============================================================

# 每位患者每个阶段每个minor亚群的细胞数
minor_counts <- df_use %>%
  count(
    patient_id,
    Response,
    treatment_stage,
    minor_celltype,
    name = "cell_count"
  )

# CD45+细胞总数
immune_denominator <- df_use %>%
  filter(major_celltype %in% immune_major) %>%
  count(
    patient_id,
    treatment_stage,
    name = "CD45_count"
  )

# 每个major_celltype的细胞总数
major_denominator <- df_use %>%
  count(
    patient_id,
    treatment_stage,
    major_celltype,
    name = "major_count"
  )

# 患者和阶段组合
patient_stage <- df_use %>%
  distinct(
    patient_id,
    Response,
    treatment_stage
  )

# 构造所有患者×阶段×亚群组合
# 未出现的minor亚群细胞数自动补0
freq_data <- tidyr::crossing(
  patient_stage,
  celltype_mapping
) %>%
  left_join(
    minor_counts,
    by = c(
      "patient_id",
      "Response",
      "treatment_stage",
      "minor_celltype"
    )
  ) %>%
  left_join(
    immune_denominator,
    by = c(
      "patient_id",
      "treatment_stage"
    )
  ) %>%
  left_join(
    major_denominator,
    by = c(
      "patient_id",
      "treatment_stage",
      "major_celltype"
    )
  ) %>%
  mutate(
    cell_count = replace_na(cell_count, 0L),
    
    # 免疫细胞使用全部CD45+作为分母；
    # 非免疫细胞使用其所属major_celltype作为分母
    denominator = if_else(
      is_immune,
      as.numeric(CD45_count),
      as.numeric(major_count)
    ),
    
    freq = if_else(
      !is.na(denominator) & denominator > 0,
      cell_count / denominator,
      NA_real_
    )
  )


# ============================================================
# 8. 计算每位患者的post - pre频率差值
# ============================================================

delta_data <- freq_data %>%
  select(
    patient_id,
    Response,
    major_celltype,
    minor_celltype,
    treatment_stage,
    freq
  ) %>%
  pivot_wider(
    names_from = treatment_stage,
    values_from = freq
  ) %>%
  mutate(
    delta_freq = post - pre,
    Response = factor(
      Response,
      levels = c("NR", "R")
    )
  ) %>%
  filter(
    is.finite(delta_freq)
  )

cat(
  "用于统计的患者-亚群记录数：",
  nrow(delta_data),
  "\n"
)


# ============================================================
# 9. R组与NR组之间进行Wilcoxon秩和检验
#    使用原始P值，不进行多重校正
# ============================================================

stat_results <- delta_data %>%
  group_by(
    major_celltype,
    minor_celltype
  ) %>%
  group_modify(
    ~ {
      x_nr <- .x$delta_freq[.x$Response == "NR"]
      x_r  <- .x$delta_freq[.x$Response == "R"]
      
      p_value <- if (
        length(x_nr) >= 2 &&
        length(x_r) >= 2
      ) {
        wilcox.test(
          x_r,
          x_nr,
          paired = FALSE,
          exact = FALSE
        )$p.value
      } else {
        NA_real_
      }
      
      tibble(
        n_NR = length(x_nr),
        n_R = length(x_r),
        median_NR = if (length(x_nr) > 0) {
          median(x_nr, na.rm = TRUE)
        } else {
          NA_real_
        },
        median_R = if (length(x_r) > 0) {
          median(x_r, na.rm = TRUE)
        } else {
          NA_real_
        },
        p_value = p_value
      )
    }
  ) %>%
  ungroup() %>%
  mutate(
    significance = case_when(
      is.na(p_value)  ~ "NA",
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE            ~ "ns"
    )
  ) %>%
  arrange(p_value)

print(stat_results)


# ============================================================
# 10. 保存频率、差值和统计结果
# ============================================================

write_tsv(
  freq_data,
  file.path(
    output_dir,
    "minor_celltype_frequency_pre_post.tsv"
  )
)

write_tsv(
  delta_data,
  file.path(
    output_dir,
    "minor_celltype_post_minus_pre_frequency.tsv"
  )
)

write_tsv(
  stat_results,
  file.path(
    output_dir,
    "R_vs_NR_wilcoxon_statistics.tsv"
  )
)


# ============================================================
# 11. 准备原始P值的绘图标签位置
# ============================================================

plot_label <- delta_data %>%
  group_by(
    major_celltype,
    minor_celltype
  ) %>%
  summarise(
    y_min = min(delta_freq, na.rm = TRUE),
    y_max = max(delta_freq, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    y_range = y_max - y_min,
    y_position = y_max + if_else(
      y_range > 0,
      y_range * 0.18,
      0.01
    )
  ) %>%
  left_join(
    stat_results %>%
      select(
        major_celltype,
        minor_celltype,
        p_value,
        significance
      ),
    by = c(
      "major_celltype",
      "minor_celltype"
    )
  ) %>%
  mutate(
    label = case_when(
      is.na(p_value) ~ "P = NA",
      p_value < 0.001 ~ paste0(
        "P < 0.001 ",
        significance
      ),
      TRUE ~ paste0(
        "P = ",
        formatC(
          p_value,
          format = "f",
          digits = 3
        ),
        " ",
        significance
      )
    )
  )



# ============================================================
# 12. 设置亚群排列顺序
# ============================================================

celltype_levels <- celltype_mapping %>%
  arrange(
    factor(
      major_celltype,
      levels = c(
        "B cell",
        "Myeloid cell",
        "T&ILC cell",
        "Endothelial cell",
        "Epithelial cell",
        "Fibrocyte"
      )
    ),
    minor_celltype
  ) %>%
  pull(minor_celltype)

delta_data <- delta_data %>%
  mutate(
    minor_celltype = factor(
      minor_celltype,
      levels = celltype_levels
    )
  )

plot_label <- plot_label %>%
  mutate(
    minor_celltype = factor(
      minor_celltype,
      levels = celltype_levels
    )
  )


# ============================================================
# 13. 绘制所有亚群的分面箱线图
# ============================================================

p_all <- ggplot(
  delta_data,
  aes(
    x = Response,
    y = delta_freq,
    fill = Response
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey50"
  ) +
  geom_boxplot(
    width = 0.62,
    outlier.shape = NA,
    alpha = 0.8,
    linewidth = 0.5
  ) +
  geom_jitter(
    aes(color = Response),
    width = 0.13,
    size = 1.5,
    alpha = 0.75,
    show.legend = FALSE
  ) +
  geom_text(
    data = plot_label,
    aes(
      x = 1.5,
      y = y_position,
      label = label
    ),
    inherit.aes = FALSE,
    size = 2.6
  ) +
  facet_wrap(
    ~ minor_celltype,
    scales = "free_y",
    ncol = 4
  ) +
  scale_fill_manual(
    values = c(
      "NR" = "#E69F00",
      "R" = "#4C78A8"
    )
  ) +
  scale_color_manual(
    values = c(
      "NR" = "#E69F00",
      "R" = "#4C78A8"
    )
  ) +
  scale_y_continuous(
    labels = label_percent(accuracy = 0.1),
    expand = expansion(mult = c(0.08, 0.28))
  ) +
  labs(
    x = NULL,
    y = "Frequency change (Post - Pre)",
    fill = "Response"
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.text = element_text(
      size = 8,
      face = "bold"
    ),
    axis.text = element_text(
      color = "black"
    ),
    legend.position = "top",
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.4
    )
  )

ggsave(
  filename = file.path(
    output_dir,
    "R_vs_NR_all_minor_celltypes_post_minus_pre.pdf"
  ),
  plot = p_all,
  width = 15,
  height = 22,
  limitsize = FALSE
)

ggsave(
  filename = file.path(
    output_dir,
    "R_vs_NR_all_minor_celltypes_post_minus_pre.png"
  ),
  plot = p_all,
  width = 15,
  height = 22,
  dpi = 400,
  limitsize = FALSE
)


# ============================================================
# 14. 按major_celltype分别保存PDF
# ============================================================

major_types <- unique(
  delta_data$major_celltype
)

for (major_name in major_types) {
  
  current_data <- delta_data %>%
    filter(
      major_celltype == major_name
    ) %>%
    droplevels()
  
  current_label <- plot_label %>%
    filter(
      major_celltype == major_name
    ) %>%
    mutate(
      minor_celltype = droplevels(minor_celltype)
    )
  
  number_celltypes <- n_distinct(
    current_data$minor_celltype
  )
  
  number_rows <- ceiling(
    number_celltypes / 4
  )
  
  p_major <- ggplot(
    current_data,
    aes(
      x = Response,
      y = delta_freq,
      fill = Response
    )
  ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.4,
      color = "grey50"
    ) +
    geom_boxplot(
      width = 0.62,
      outlier.shape = NA,
      alpha = 0.8
    ) +
    geom_jitter(
      aes(color = Response),
      width = 0.13,
      size = 1.7,
      alpha = 0.8,
      show.legend = FALSE
    ) +
    geom_text(
      data = current_label,
      aes(
        x = 1.5,
        y = y_position,
        label = label
      ),
      inherit.aes = FALSE,
      size = 2.8
    ) +
    facet_wrap(
      ~ minor_celltype,
      scales = "free_y",
      ncol = 4
    ) +
    scale_fill_manual(
      values = c(
        "NR" = "#E69F00",
        "R" = "#4C78A8"
      )
    ) +
    scale_color_manual(
      values = c(
        "NR" = "#E69F00",
        "R" = "#4C78A8"
      )
    ) +
    scale_y_continuous(
      labels = label_percent(accuracy = 0.1),
      expand = expansion(mult = c(0.08, 0.28))
    ) +
    labs(
      title = major_name,
      x = NULL,
      y = "Frequency change (Post - Pre)",
      fill = "Response"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      strip.text = element_text(
        size = 8,
        face = "bold"
      ),
      axis.text = element_text(
        color = "black"
      ),
      legend.position = "top",
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.4
      )
    )
  
  safe_major_name <- gsub(
    "[^A-Za-z0-9_-]",
    "_",
    major_name
  )
  
  ggsave(
    filename = file.path(
      output_dir,
      paste0(
        safe_major_name,
        "_R_vs_NR_post_minus_pre.pdf"
      )
    ),
    plot = p_major,
    width = 14,
    height = max(4.5, number_rows * 3.6),
    limitsize = FALSE
  )
}

message("分析完成，结果保存在：", output_dir)
















###tmp-看下R和NR组影像退缩率有无显著关系
#==============================================================================
# 配对样本患者中R与NR组影像退缩率的比较
#==============================================================================
#------------------------------------------------------------------------------
# 1. 提取患者层面的影像退缩率
#------------------------------------------------------------------------------

patient_regression <- df_updated %>%
  select(
    patient,
    退缩比例
  ) %>%
  filter(
    !is.na(patient),
    !is.na(退缩比例)
  ) %>%
  distinct()
#------------------------------------------------------------------------------
# 2. 仅保留有配对样本的患者
#------------------------------------------------------------------------------

regression_plot_data <- paired_patients %>%
  select(
    patient,
    response_status
  ) %>%
  distinct() %>%
  left_join(
    patient_regression,
    by = "patient"
  ) %>%
  filter(
    !is.na(退缩比例)
  ) %>%
  mutate(
    # 与前面的相关性分析保持一致
    退缩正数 = abs(退缩比例),
    
    response_status = factor(
      response_status,
      levels = c("NR", "R")
    )
  )
#------------------------------------------------------------------------------
# 3. 比较R与NR组的影像退缩率
#------------------------------------------------------------------------------

regression_stat <- regression_plot_data %>%
  wilcox_test(
    退缩正数 ~ response_status
  ) %>%
  add_significance("p")

print(regression_stat)

#------------------------------------------------------------------------------
# 4. 绘制箱线图
#------------------------------------------------------------------------------

p_regression <- ggplot(
  regression_plot_data,
  aes(
    x = response_status,
    y = 退缩正数
  )
) +
  geom_boxplot(
    aes(color = response_status),
    outlier.color = NA,
    linewidth = 1,
    width = 0.5,
    fill = NA
  ) +
  geom_point(
    aes(color = response_status),
    size = 2.5,
    stroke = 1,
    position = position_jitter(
      width = 0.15
    )
  ) +
  stat_compare_means(
    comparisons = list(
      c("NR", "R")
    ),
    method = "wilcox.test",
    label = "p.value"
  ) +
  theme_pubr() +
  scale_color_manual(
    values = c(
      "NR" = "#0073C2FF",
      "R"  = "#CD534CFF"
    )
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0.05, 0.20)
    )
  ) +
  labs(
    x = "",
    y = "Tumor Regression (%)",
    title = "Radiological Tumor Regression"
  ) +
  theme(
    axis.text.x = element_text(
      size = 12,
      color = "black"
    ),
    axis.text.y = element_text(
      size = 12,
      color = "black"
    ),
    axis.title = element_text(
      size = 12
    ),
    axis.line = element_line(
      linewidth = 0.5
    ),
    plot.title = element_text(
      hjust = 0.5,
      size = 15
    ),
    legend.position = "none",
    plot.margin = unit(
      c(5, 5, 2, 5),
      "pt"
    )
  )

print(p_regression)




##############6-1 瘤内各亚群的扩增指数和Gini指数-箱线图 ##########################
##原来的运行STARTRAC的代码
if(0){
### loading files
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )
cd8_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG")


####Pre R#################################
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor",treatment_stage=="pre") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out1 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/CD8Treanno_expa_Intumor_preR.pdf",width = 8,height = 8)
Startrac::plot(out1,index.type="cluster.all",byPatient=F)
dev.off()

############################Pre NR#################################
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor",treatment_stage=="pre") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out2 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/CD8Treanno_expa_Intumor_preNR.pdf",width = 8,height = 8)
Startrac::plot(out2,index.type="cluster.all",byPatient=F)
dev.off()

############################On R#################################
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor",treatment_stage=="on") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out3 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/CD8Treanno_expa_Intumor_onR.pdf",width = 8,height = 8)
Startrac::plot(out3,index.type="cluster.all",byPatient=F)
dev.off()

############################On NR#################################
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor",treatment_stage=="on") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out4 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/CD8Treanno_expa_Intumor_onNR.pdf",width = 8,height = 8)
Startrac::plot(out4,index.type="cluster.all",byPatient=F)
dev.off()

############################Post R#################################
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor",treatment_stage=="post") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out5 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/CD8Treanno_expa_Intumor_PostR.pdf",width = 8,height = 8)
Startrac::plot(out5,index.type="cluster.all",byPatient=F)
dev.off()


############################Post NR#################################
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor",treatment_stage=="post") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out6 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/CD8Treanno_expa_Intumor_PostNR.pdf",width = 8,height = 8)
Startrac::plot(out6,index.type="cluster.all",byPatient=F)
dev.off()


### 把数据合在一起绘制箱线图
PreR <- out1@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="R.Pre",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
PreNR <- out2@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="NR.Pre",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
OnR <- out3@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="R.On",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
OnNR <- out4@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="NR.On",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
PostR <- out5@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="R.Post",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
PostNR <- out6@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="NR.Post",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)

df_combined <- rbind(PreR,PreNR,OnR,OnNR,PostR,PostNR)
#去掉小于30细胞者
df_combined <- df_combined %>%
  filter(NCells>30)
# 定义比较的组别 (用于统计检验)
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
df_combined$group <- factor(df_combined$group, levels = target_order)
}

#==============================================================================
# 一次性计算所有阶段及R/NR患者的STARTRAC指标
#==============================================================================

### loading files
df <- read.delim("input/gex_tcr_combined_1216.tsv")

df <- df %>%
  rows_update(
    df_gex %>%
      select(cell_id, minor_celltype),
    by = "cell_id"
  )

cd8_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG"
)

#------------------------------------------------------------------------------
# 1. 准备所有肿瘤TCR细胞
#------------------------------------------------------------------------------

startrac_data <- df %>%
  filter(
    anatomic_site == "tumor",
    treatment_stage %in% c("pre", "on", "post"),
    response_mpr %in% c(0, 1),
    !is.na(clone.id),
    minor_celltype %in% cd8_clts
  ) %>%
  mutate(
    response_status = ifelse(
      response_mpr == 1,
      "R",
      "NR"
    ),
    
    stage_label = case_when(
      treatment_stage == "pre"  ~ "Pre",
      treatment_stage == "on"   ~ "On",
      treatment_stage == "post" ~ "Post"
    ),
    
    group = paste(
      response_status,
      stage_label,
      sep = "."
    ),
    
    # 将每个患者的每个治疗阶段作为独立样本
    # 后续STARTRAC结果中的aid即对应此变量
    startrac_sample_id = paste(
      patient,
      group,
      sep = "___"
    )
  )
#------------------------------------------------------------------------------
# 2. 保存样本编号与患者、阶段、疗效组的对应关系
#------------------------------------------------------------------------------

sample_metadata <- startrac_data %>%
  distinct(
    startrac_sample_id,
    patient,
    group,
    response_status,
    stage_label
  )
#------------------------------------------------------------------------------
# 3. 构建STARTRAC输入数据
#------------------------------------------------------------------------------

in.dat <- startrac_data %>%
  mutate(
    Cell_Name = cell_id,
    loc = anatomic_site,
    majorCluster = minor_celltype,
    
    # STARTRAC以patient列区分样本
    patient = startrac_sample_id
  ) %>%
  dplyr::select(
    Cell_Name,
    clone.id,
    patient,
    majorCluster,
    loc
  )

in.dat <- as.data.table(in.dat)

head(in.dat)
#------------------------------------------------------------------------------
# 4. 一次性运行STARTRAC
#------------------------------------------------------------------------------

tic("Startrac.run")

out <- Startrac.run(
  in.dat,
  proj = "ESCC",
  verbose = FALSE
)

toc()
#------------------------------------------------------------------------------
# 5. 提取患者-阶段层面的STARTRAC结果
#------------------------------------------------------------------------------

df_combined <- out@cluster.data %>%
  as.data.frame() %>%
  mutate(
    startrac_sample_id = as.character(aid),
    minor_celltype = majorCluster
  ) %>%
  # 只保留能够匹配患者-阶段样本编号的结果
  inner_join(
    sample_metadata,
    by = "startrac_sample_id"
  ) %>%
  dplyr::select(
    group,
    patient,
    minor_celltype,
    expa,
    gini,
    NCells
  )
#------------------------------------------------------------------------------
# 6. 去掉细胞数不超过30的患者-阶段-亚群
#------------------------------------------------------------------------------

df_combined <- df_combined %>%
  filter(NCells > 30)
target_order <- c(
  "NR.Pre",
  "NR.On",
  "NR.Post",
  "R.Pre",
  "R.On",
  "R.Post"
)

df_combined$group <- factor(
  df_combined$group,
  levels = target_order
)



# 绘图-expa
# 1. 预先计算统计结果 (基于 expa 变量)
my_comparisons <- list(
  c("NR.Pre", "R.Pre"), c("NR.On", "R.On"), c("NR.Post", "R.Post"),
  c("R.Pre","R.On"), c("R.Pre","R.Post"), c("R.On","R.Post"),
  c("NR.Pre","NR.On"), c("NR.On","NR.Post"), c("NR.Pre","NR.Post")
)
stat_result_expa <- df_combined %>%
  group_by(minor_celltype) %>%
  wilcox_test(expa ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")

# 2. 定义单个 Cluster 的绘图函数
plot_cluster_expa <- function(celltype_name) {
  
  # 提取数据
  plot_data <- df_combined %>% filter(minor_celltype == celltype_name)
  
  # 筛选该 Cluster 显著性 p < 0.3 的组
  current_comparisons <- stat_result_expa %>%
    filter(minor_celltype == celltype_name & p < 0.3) %>%
    select(group1, group2) %>%
    purrr::transpose() %>%
    lapply(unlist)
  
  # 基础绘图
  p <- ggplot(plot_data, aes(x = group, y = expa)) +
    geom_boxplot(aes(color = group), outlier.color = NA, lwd = 1, width = .5, fill = NA) +
    geom_point(aes(color = group), size = 1.5, stroke = 1, position = position_jitter(width = .15)) +
    theme_pubr() +
    scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                  "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                  "R.On"="#A73030FF","R.Post"="#810D14FF")) +
    labs(x = NULL, y = "STARTRAC-Expa", title = celltype_name)
  
  # 添加 P 值标注
  if (length(current_comparisons) > 0) {
    p <- p + stat_compare_means(
      comparisons = current_comparisons,
      method = "wilcox.test",
      label = "p.format",
      step.increase = 0.15
    )
  }
  
  # 统一样式调整
  p <- p + 
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) + 
    theme(
      axis.text.x = element_text(size = 15, angle = 45, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 15),
      axis.title = element_text(size = 15),
      plot.title = element_text(hjust = 0.5, size = 20),
      legend.position = 'none',
      plot.margin = unit(c(5, 5, 5, 5), "pt")
    )
  
  return(p)
}

# 3. 循环生成列表并个性化修改 (参考之前的逻辑：前3个隐藏x轴，2和4隐藏y轴)
## 之前的绘图代码
if(0){
all_clusters <- unique(df_combined$minor_celltype)
plot_list <- lapply(seq_along(all_clusters), function(i) {
  
  p <- plot_cluster_expa(all_clusters[i])
  
  # --- 逻辑：第一行 (前3个) 隐藏横坐标文字 ---
  if (i <= 0) {
    p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  }
  
  # --- 逻辑：第2和第4个隐藏纵坐标标题 ---
  if (i %in% c(2,3,4,5)) {
    p <- p + theme(axis.title.y = element_blank())
  }
  
  return(p)
})

# 4. 拼接并保存 PDF
# 假设有 6 个 cluster，排成 2 行 3 列 (nrow=2)；如果 cluster 更多，可改 nrow=3
combined_expa_plot <- wrap_plots(plot_list, nrow = 1) & 
  theme(panel.spacing.y = unit(-0.3, "lines"))

combined_expa_plot <- combined_expa_plot + 
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 20))
  )

pdf(file = "output/CD8Treanno_Boxplot_Expa_byCD8minor_byResponse.pdf", width = 18, height = 6)
print(combined_expa_plot)
dev.off()
}

#==============================================================================
# c01单独绘制并保存
#==============================================================================

c01_name <- "CD8_c01_Tem/Teff_CXCR4"

p_c01_expa <- plot_cluster_expa(c01_name)

p_c01_expa <- wrap_plots(
  list(p_c01_expa),
  nrow = 1
) +
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      )
    )
  )

pdf(
  file = "output/CD8Treanno_Boxplot_Expa_c01_byResponse.pdf",
  width = 6,
  height = 6
)

print(p_c01_expa)

dev.off()


#==============================================================================
# c02单独绘制并保存
#==============================================================================

c02_name <- "CD8_c02_Tem/Teff_CCL5"

p_c02_expa <- plot_cluster_expa(c02_name)

p_c02_expa <- wrap_plots(
  list(p_c02_expa),
  nrow = 1
) +
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      )
    )
  )

pdf(
  file = "output/CD8Treanno_Boxplot_Expa_c02_byResponse.pdf",
  width = 6,
  height = 6
)

print(p_c02_expa)

dev.off()


#==============================================================================
# c03-c05合并成一行并保存
#==============================================================================

tex_clusters <- c(
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG"
)

tex_expa_plot_list <- lapply(
  tex_clusters,
  plot_cluster_expa
)

combined_tex_expa_plot <- wrap_plots(
  tex_expa_plot_list,
  nrow = 1
) &
  theme(
    panel.spacing.y = unit(-0.3, "lines")
  )

combined_tex_expa_plot <- combined_tex_expa_plot +
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      )
    )
  )

pdf(
  file = "output/CD8Treanno_Boxplot_Expa_c03-c05_byResponse.pdf",
  width = 18,
  height = 6
)

print(combined_tex_expa_plot)

dev.off()








# 绘图-gini

# 1. 预先计算统计结果 (基于 expa 变量)
my_comparisons <- list(
  c("NR.Pre", "R.Pre"), c("NR.On", "R.On"), c("NR.Post", "R.Post"),
  c("R.Pre","R.On"), c("R.Pre","R.Post"), c("R.On","R.Post"),
  c("NR.Pre","NR.On"), c("NR.On","NR.Post"), c("NR.Pre","NR.Post")
)
stat_result_gini <- df_combined %>%
  group_by(minor_celltype) %>%
  wilcox_test(gini ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")

# 2. 定义单个 Cluster 的绘图函数
plot_cluster_gini <- function(celltype_name) {
  
  # 提取数据
  plot_data <- df_combined %>% filter(minor_celltype == celltype_name)
  
  # 筛选该 Cluster 显著性 p < 0.3 的组
  current_comparisons <- stat_result_gini %>%
    filter(minor_celltype == celltype_name & p < 0.3) %>%
    select(group1, group2) %>%
    purrr::transpose() %>%
    lapply(unlist)
  
  # 基础绘图
  p <- ggplot(plot_data, aes(x = group, y = gini)) +
    geom_boxplot(aes(color = group), outlier.color = NA, lwd = 1, width = .5, fill = NA) +
    geom_point(aes(color = group), size = 1.5, stroke = 1, position = position_jitter(width = .15)) +
    theme_pubr() +
    scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                  "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                  "R.On"="#A73030FF","R.Post"="#810D14FF")) +
    labs(x = NULL, y = "STARTRAC-Gini", title = celltype_name)
  
  # 添加 P 值标注
  if (length(current_comparisons) > 0) {
    p <- p + stat_compare_means(
      comparisons = current_comparisons,
      method = "wilcox.test",
      label = "p.format",
      step.increase = 0.15
    )
  }
  
  # 统一样式调整
  p <- p + 
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) + 
    theme(
      axis.text.x = element_text(size = 15, angle = 45, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 15),
      axis.title = element_text(size = 15),
      plot.title = element_text(hjust = 0.5, size = 20),
      legend.position = 'none',
      plot.margin = unit(c(5, 5, 5, 5), "pt")
    )
  
  return(p)
}

# 3. 循环生成列表并个性化修改 (参考之前的逻辑：前3个隐藏x轴，2和4隐藏y轴)

##之前的绘图代码
if(0){
all_clusters <- unique(df_combined$minor_celltype)
plot_list <- lapply(seq_along(all_clusters), function(i) {
  
  p <- plot_cluster_gini(all_clusters[i])
  
  # --- 逻辑：第一行 (前3个) 隐藏横坐标文字 ---
  if (i <= 0) {
    p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  }
  
  # --- 逻辑：第2和第4个隐藏纵坐标标题 ---
  if (i %in% c(2,3,4,5)) {
    p <- p + theme(axis.title.y = element_blank())
  }
  
  return(p)
})

# 4. 拼接并保存 PDF
# 假设有 6 个 cluster，排成 2 行 3 列 (nrow=2)；如果 cluster 更多，可改 nrow=3
combined_gini_plot <- wrap_plots(plot_list, nrow = 1) & 
  theme(panel.spacing.y = unit(-0.3, "lines"))

combined_gini_plot <- combined_gini_plot + 
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(plot.title = element_text(hjust = 0.5, size = 20))
  )

pdf(file = "output/CD8Treanno_Boxplot_Gini_byCD8minor_byResponse.pdf", width = 18, height = 6)
print(combined_gini_plot)
dev.off()
}
#==============================================================================
# c01单独绘制并保存
#==============================================================================

c01_name <- "CD8_c01_Tem/Teff_CXCR4"

p_c01_gini <- plot_cluster_gini(c01_name)

p_c01_gini <- wrap_plots(
  list(p_c01_gini),
  nrow = 1
) +
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      )
    )
  )

pdf(
  file = "output/CD8Treanno_Boxplot_Gini_c01_byResponse.pdf",
  width = 6,
  height = 6
)

print(p_c01_gini)

dev.off()


#==============================================================================
# c02单独绘制并保存
#==============================================================================

c02_name <- "CD8_c02_Tem/Teff_CCL5"

p_c02_gini <- plot_cluster_gini(c02_name)

p_c02_gini <- wrap_plots(
  list(p_c02_gini),
  nrow = 1
) +
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      )
    )
  )

pdf(
  file = "output/CD8Treanno_Boxplot_Gini_c02_byResponse.pdf",
  width = 6,
  height = 6
)

print(p_c02_gini)

dev.off()


#==============================================================================
# c03-c05合并成一行并保存
#==============================================================================

tex_clusters <- c(
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG"
)

tex_gini_plot_list <- lapply(
  tex_clusters,
  plot_cluster_gini
)

combined_tex_gini_plot <- wrap_plots(
  tex_gini_plot_list,
  nrow = 1
) &
  theme(
    panel.spacing.y = unit(-0.3, "lines")
  )

combined_tex_gini_plot <- combined_tex_gini_plot +
  plot_annotation(
    title = expression(underline("In Tumor")),
    theme = theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 20
      )
    )
  )

pdf(
  file = "output/CD8Treanno_Boxplot_Gini_c03-c05_byResponse.pdf",
  width = 18,
  height = 6
)

print(combined_tex_gini_plot)

dev.off()




##### 柱状图
## 总的柱状图
in.dat <- gex_tcr_combined %>%
  filter(!is.na(clone.id),str_detect(minor_celltype,"CD8")) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  dplyr::select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
plot_data <- out@cluster.data[c(1,2,3,4,5,6,7),] %>%
  mutate(minor_celltype=majorCluster) %>%
  select(minor_celltype,expa,gini,tran,NCells)

pdf(file = "output/Barplot_CD8T_Subsets_STARTRAC.pdf", width = 4/2.54, height = 4/2.54)

# 1. 转成长格式 + 首字母大写
plot_long <- plot_data %>%
  pivot_longer(
    cols = c(expa, gini, tran),
    names_to = "Index",
    values_to = "Value"
  ) %>%
  mutate(
    Index = str_to_title(Index),
    Index = factor(Index, levels = c("Expa", "Gini", "Tran"))
  )

# 2. 绘图
p <- plot_long %>% 
  ggplot(aes(x = minor_celltype, y = Value, fill = minor_celltype)) +
  geom_col(color = NULL, width = 0.7, size = 0.2) +
  facet_wrap(~Index, nrow = 3, scales = "free_y") +
  
  theme_pubr() + 
  scale_fill_manual(values = cd8t_subtype_col) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  # ===== 关键：x 轴只显示 cXX =====
scale_x_discrete(labels = function(x) str_extract(x, "c\\d+")) +
  labs(x = NULL, y = "STARTRAC Index", 
       title = NULL) +
  theme(
    strip.text = element_text(size = 6, margin = margin(t = 1, b = 1)),
    strip.background = element_blank(),
    panel.spacing.y = unit(1, "mm"),
    # ===== 取消旋转 =====
    axis.text.x = element_text(angle = 0, size = 6, hjust = 0.5, vjust = 1), 
    axis.text.y = element_text(size = 4),
    axis.title.y = element_text(size = 6),
    axis.line = element_line(size = .25),
    axis.ticks = element_line(size = .25),
    axis.ticks.length = unit(1, "pt"),
    plot.title = element_text(hjust = 0.5, size = 6),
    legend.position = 'none',
    plot.margin = margin(t = 2, r = 2, b = 2, l = 2)
  )

print(p)
dev.off()


#############7 各亚群的相互转化-总的和瘤内-热图#####################

### loading files
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )
cd8_t_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG")
cd8_all_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG", 
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2")

## 总的
in.dat <- df %>%
  mutate(cluster=minor_celltype) %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_all_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=cluster) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
pdf("output/CD8reanno_heatmap_tran.pdf",width = 8,height = 6)
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()
#write.table(out@pIndex.tran,"output/startrac_prepost_tran.tsv",sep = "\t",quote = F,row.names = F)

### 绘制TCR share的的热图
tcr_share_df <- df %>%
  filter(
    !is.na(clone.id),
    clone.id != "",
    !is.na(patient),
    patient != "",
    minor_celltype %in% cd8_all_clts
  ) %>%
  transmute(
    cell_id,
    patient = as.character(patient),
    clone.id = as.character(clone.id),
    cluster = as.character(minor_celltype),
    
    # 不同患者的clone.id不能直接视为同一个克隆
    tcr_id = paste(
      patient,
      clone.id,
      sep = "___"
    )
  ) %>%
  distinct(
    tcr_id,
    cluster
  )

tcr_number_by_cluster <- tcr_share_df %>%
  group_by(cluster) %>%
  summarise(
    n_unique_TCR = n_distinct(tcr_id),
    .groups = "drop"
  )

print(tcr_number_by_cluster)

cluster_order <- cd8_all_clts

tcr_share_matrix <- matrix(
  NA_real_,
  nrow = length(cluster_order),
  ncol = length(cluster_order),
  dimnames = list(
    cluster_order,
    cluster_order
  )
)

for (row_cluster in cluster_order) {
  
  row_tcr <- unique(
    tcr_share_df$tcr_id[
      tcr_share_df$cluster == row_cluster
    ]
  )
  
  for (column_cluster in cluster_order) {
    
    column_tcr <- unique(
      tcr_share_df$tcr_id[
        tcr_share_df$cluster == column_cluster
      ]
    )
    
    if (length(row_tcr) == 0) {
      
      tcr_share_matrix[
        row_cluster,
        column_cluster
      ] <- NA_real_
      
    } else {
      
      n_shared <- length(
        intersect(
          row_tcr,
          column_tcr
        )
      )
      
      tcr_share_matrix[
        row_cluster,
        column_cluster
      ] <- (
        n_shared /
          length(row_tcr) *
          100
      )
    }
  }
}

round(
  tcr_share_matrix,
  2
)

cluster_labels <- c(
  "CD8_c01_Tem/Teff_CXCR4" = "Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5" = "Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13" = "Tex_CXCL13",
  "CD8_c04_Tex_GNLY" = "Tex_GNLY",
  "CD8_c05_Tex_IFNG" = "Tex_IFNG",
  "CD8_c06_T_IL7R" = "T_IL7R",
  "CD8_c07_Temra_FGFBP2" = "Temra_FGFBP2"
)
display_number_matrix <- matrix(
  ifelse(
    is.na(tcr_share_matrix),
    "",
    sprintf(
      "%.1f%%",
      tcr_share_matrix
    )
  ),
  nrow = nrow(tcr_share_matrix),
  ncol = ncol(tcr_share_matrix),
  dimnames = dimnames(tcr_share_matrix)
)
tcr_share_colors <- colorRampPalette(
  c(
    "#f5f8b4",
    "#efab63",
    "#9c6068"
  )
)(100)

tcr_share_breaks <- seq(
  0,
  100,
  length.out = 101
)

pdf(
  "output/CD8reanno_heatmap_TCR_share_percentage.pdf",
  width = 10,
  height = 8
)

pheatmap(
  tcr_share_matrix,
  
  color = tcr_share_colors,
  breaks = tcr_share_breaks,
  
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  
  labels_row = unname(
    cluster_labels[
      rownames(tcr_share_matrix)
    ]
  ),
  
  labels_col = unname(
    cluster_labels[
      colnames(tcr_share_matrix)
    ]
  ),
  
  display_numbers = display_number_matrix,
  number_color = "black",
  fontsize_number = 12,
  
  fontsize = 10,
  fontsize_row = 10,
  fontsize_col = 10,
  
  angle_col = "0",
  border_color = "white",
  na_col = "grey90",
  
  legend_breaks = c(
    0,
    25,
    50,
    75,
    100
  ),
  
  legend_labels = c(
    "0%",
    "25%",
    "50%",
    "75%",
    "100%"
  ),
  
  main = "TCR sharing between CD8 T-cell subsets"
)

dev.off()





############################Pre vs Post R#################################
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor",treatment_stage %in% c("pre","post")) %>%
  mutate(cluster=paste(treatment_stage,minor_celltype,sep="_")) %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_t_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=cluster) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
write.table(out@pIndex.tran,"output/CD8reanno_startrac_prepost_tran.tsv",sep = "\t",quote = F,row.names = F)

## 仅绘制pre vs post
mat <- out@pIndex.tran[6:10,3:8]
rownames(mat) <- mat$majorCluster
mat$majorCluster <- NULL
mat

#pdf("output/CD8reanno_startrac_prepostR_tran.pdf",width = 8,height = 6)
pheatmap(mat,
         main=expression(underline("In Tumor R Group")),
         cluster_rows = F,
         cluster_cols = F,
         fontsize = 15)
#dev.off()



############################Pre vs Post NR#################################
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor",treatment_stage %in% c("pre","post")) %>%
  mutate(cluster=paste(treatment_stage,minor_celltype,sep="_")) %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_t_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=cluster) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
write.table(out@pIndex.tran,"output/CD8reanno_startrac_prepost_tran.tsv",sep = "\t",quote = F,row.names = F)

## 仅绘制pre vs post
mat <- out@pIndex.tran[6:10,3:8]
rownames(mat) <- mat$majorCluster
mat$majorCluster <- NULL
mat

#pdf("output/CD8reanno_startrac_prepostNR_tran.pdf",width = 8,height = 6)
pheatmap(mat,
         main=expression(underline("In Tumor NR Group")),
         cluster_rows = F,
         cluster_cols = F,
         fontsize = 15)
#dev.off()







############## 8 各亚群前后变化的桑基图 #############################
# 假设你的数据框叫 meta
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )
target_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG")

# 只保留 Pre 和 Post，且有 Clone ID 的细胞
clean_meta <- df %>%
  mutate(Response_status=ifelse(response_mpr==1,"R",
                                ifelse(response_mpr==0,"NR",NA))) %>%
  filter(anatomic_site=="tumor") %>%
  mutate(Stage = str_to_title(treatment_stage)) %>%
  filter(minor_celltype %in% target_clts) %>%
  filter(Stage %in% c("Pre", "Post"),) %>%
  filter(!is.na(clone.id), clone.id != "") %>%
  filter(!is.na(Response_status)) # 确保有分面分组信息

# 1.3 找出 "Pre-Post 配对" 的病人
valid_patients <- clean_meta %>%
  group_by(patient_id) %>%
  summarise(
    has_Pre  = "Pre" %in% Stage,
    has_Post = "Post" %in% Stage,
  ) %>%
  filter(has_Pre & has_Post) %>%
  pull(patient_id)

print(paste("满足 Pre-Post 配对的病人数:", length(valid_patients)))

# 只保留这些配对病人的数据
paired_meta <- clean_meta %>%
  filter(patient_id %in% valid_patients)

# ==============================================================================
# 2. 计算主导表型 (Dominant Phenotype)
# ==============================================================================

dominant_clones <- paired_meta %>%
  filter(Stage %in% c("Pre", "Post")) %>% 
  group_by(patient_id, Response_status, Stage, clone.id, minor_celltype) %>%
  summarise(n_cells = n(), .groups = "drop_last") %>%
  arrange(patient_id, Stage, clone.id, desc(n_cells)) %>%
  group_by(patient_id, Stage, clone.id) %>%
  filter(row_number() == 1) %>%
  ungroup() %>%
  select(patient_id, clone.id, Response_status, Stage, dominant_cluster = minor_celltype)

# ==============================================================================
# 3. 筛选共享克隆 (Intersection) 并准备绘图数据
# ==============================================================================

# 3.1 转宽数据 (Wide Format)
# id_cols 中要包含 Response_statues，保证它保留下来
clone_wide <- dominant_clones %>%
  pivot_wider(
    id_cols = c(patient_id, clone.id, Response_status),
    names_from = Stage,
    values_from = dominant_cluster
  )

# 3.2 筛选：只保留 Pre 和 Post 都有值的克隆 (Shared Clones)
shared_clones <- clone_wide %>%
  drop_na(Pre, Post)

print(paste("Pre-Post 均存在的共享克隆数:", nrow(shared_clones)))

# 3.3 统计流量 (Flow Counts)
# 这里按 Response_statues 分组统计，这样画图时就能分面了
plot_data_counts <- shared_clones %>%
  group_by(Response_status, Pre, Post) %>%
  summarise(freq = n(), .groups = "drop")

# 3.4 转回长数据 (lodes format) 用于 ggalluvial
# key 是 X 轴 (Stage)，value 是 Y 轴堆叠项 (Cluster)
plot_data_lodes <- to_lodes_form(plot_data_counts,
                                 axes = c("Pre", "Post"),
                                 key = "Stage",
                                 value = "Cluster",
                                 id = "Cohort")

# 设定 Stage 的顺序，保证 Pre 在左，Post 在右
plot_data_lodes$Stage <- factor(plot_data_lodes$Stage, levels = c("Pre", "Post"))
plot_data_lodes$Response_status <- factor(plot_data_lodes$Response_status, levels = c("R","NR"))
clts_levels <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c04_Tex_GNLY",
  "CD8_c03_Tex_CXCL13",
  "CD8_c05_Tex_IFNG")
plot_data_lodes$Cluster <- factor(plot_data_lodes$Cluster,levels = clts_levels)

# ==============================================================================
# 4. 绘图 (带分面)
# ==============================================================================

pdf("output/CD8Treanno_Sankeyplot_byclonebystagebyR.pdf",width = 12,height = 6)
ggplot(plot_data_lodes,
       aes(x = Stage, stratum = Cluster, alluvium = Cohort,
           y = freq, fill = Cluster)) +
  
  # 绘制连线
  geom_flow(stat = "alluvium", lode.guidance = "frontback",
            color = "gray", alpha = 0.4, width = 1/4) +
  
  # 绘制柱子
  geom_stratum(width = 1/3, color = "black", alpha = 1) +
  
  # 分面：根据 Response_statues 拆分
  facet_wrap(~ Response_status, scales = "free_y") + 
  # scales="free_y" 允许不同响应组的Y轴高度不同（因为克隆总数可能差异很大）
  
  scale_fill_manual(values = cd8t_subtype_col) +
  
  labs(title = "",
       y = "Number of Shared Clones",
       x = "") +
  
  theme_pubr() +
  theme(
    legend.position = "right",
    strip.background = element_rect(fill = "white",colour = "white"), # 分面标签背景
    strip.text = element_text(size = 15),              # 分面标签字体
    axis.text.x = element_text(size = 15,color = "black"),
    axis.title.y = element_text(size = 15)
  )
dev.off()


################## 9 治疗后Tex-Tem与其它Tem的转录组差异 ########################

##Tem所在克隆在术后主要表型为Tem，在术前主要表型为Tex，即为Tex-Tem，其它又克隆信息但不满足此条件的作为对照
## 先定义细胞
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df_gex <- read.delim("input/df_CD8T_225.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )
target_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG")

# 只保留 Pre 和 Post，且有 Clone ID 的细胞
clean_meta <- df %>%
  mutate(Response_status=ifelse(response_mpr==1,"Responder",
                                ifelse(response_mpr==0,"Non-Responder",NA))) %>%
  filter(anatomic_site=="tumor") %>%
  mutate(Stage = str_to_title(treatment_stage)) %>%
  filter(minor_celltype %in% target_clts) %>%
  filter(Stage %in% c("Pre", "Post"),) %>%
  filter(!is.na(clone.id), clone.id != "") %>%
  filter(!is.na(Response_status)) # 确保有分面分组信息

# 1.3 找出 "Pre-Post 配对" 的病人
valid_patients <- clean_meta %>%
  group_by(patient_id) %>%
  summarise(
    has_Pre  = "Pre" %in% Stage,
    has_Post = "Post" %in% Stage,
  ) %>%
  filter(has_Pre & has_Post) %>%
  pull(patient_id)

print(paste("满足 Pre-Post 配对的病人数:", length(valid_patients)))

# 只保留这些配对病人的数据
paired_meta <- clean_meta %>%
  filter(patient_id %in% valid_patients)

# ==============================================================================
# 2. 计算主导表型 (Dominant Phenotype)
# ==============================================================================

dominant_clones <- paired_meta %>%
  filter(Stage %in% c("Pre", "Post")) %>% 
  group_by(patient_id, Response_status, Stage, clone.id, minor_celltype) %>%
  summarise(n_cells = n(), .groups = "drop_last") %>%
  arrange(patient_id, Stage, clone.id, desc(n_cells)) %>%
  group_by(patient_id, Stage, clone.id) %>%
  filter(row_number() == 1) %>%
  ungroup() %>%
  select(patient_id, clone.id, Response_status, Stage, dominant_cluster = minor_celltype)

# ==============================================================================
# 3. 筛选共享克隆 (Intersection) 并准备绘图数据
# ==============================================================================

# 3.1 转宽数据 (Wide Format)
# id_cols 中要包含 Response_statues，保证它保留下来
clone_wide <- dominant_clones %>%
  pivot_wider(
    id_cols = c(patient_id, clone.id, Response_status),
    names_from = Stage,
    values_from = dominant_cluster
  )

# 3.2 筛选：只保留 Pre 和 Post 都有值的克隆 (Shared Clones)
shared_clones <- clone_wide %>%
  drop_na(Pre, Post)

print(paste("Pre-Post 均存在的共享克隆数:", nrow(shared_clones)))

#===============================================================================
#4 挑选出Tex-Tem对应的克隆 
#===============================================================================
Tex2Tem_clones <- shared_clones %>%
  filter(Pre %in% c("CD8_c03_Tex_CXCL13",
                    "CD8_c04_Tex_GNLY",
                    "CD8_c05_Tex_IFNG"),
         Post %in% c("CD8_c01_Tem/Teff_CXCR4",
                     "CD8_c02_Tem/Teff_CCL5")) %>%
  dplyr::select(clone.id)
cells <- df %>%
  filter(!is.na(clone.id),treatment_stage=="post",minor_celltype %in% c("CD8_c01_Tem/Teff_CXCR4",
                                                                        "CD8_c02_Tem/Teff_CCL5")) %>%
  mutate(Category=ifelse(clone.id%in%Tex2Tem_clones$clone.id,"Post-Tex-Tem","Post-otherTems")) %>%
  dplyr::select(cell_id,Category)

### 看下DEG
Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds")
print(Tcell_seurat_obj)

##先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
wlh_long <- wlh_db %>%
  pivot_longer(everything(), names_to = "WLH__CD8T_anno", values_to = "gene") %>%
  filter(!is.na(gene)) %>%  # 去除空值
  distinct(gene, .keep_all = TRUE) # 去重：如果一个基因属于多个分类，这里默认保留第一个。

## 添加Categroy信息
meta_data <- Tcell_seurat_obj@meta.data
meta_data$cell_id <- rownames(meta_data)
meta_data <- meta_data %>%
  left_join(cells,by="cell_id")
  
Tcell_seurat_obj$Category <- meta_data$Category

## Post-Tex-Tem vs Post-other-Tem
### 2. 取出子集 (肿瘤内，MPR不为NA  & Stage为pre)
sub_seurat <- subset(
    x = Tcell_seurat_obj,
    subset = (!is.na(Category))
  )
  
# 检查一下提取后的细胞数
print(paste("子集细胞数量:", ncol(sub_seurat)))
print(table(sub_seurat$Category)) # 查看两组细胞数量
  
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
### 3. 差异基因分析 (MPR==1 vs MPR==0)
# 设置默认的一份为 MPR
Idents(sub_seurat_filtered) <- "Category"
# ident.1 是实验组(Responders, 1), ident.2 是对照组(Non-responders, 0)
  # test.use = 't' (t-test)
  # logfc.threshold = 0 (为了画图保留所有基因，如果只要显著基因可设为 0.25)
de_results <- FindMarkers(
    sub_seurat_filtered, 
    ident.1 = "Post-Tex-Tem",  # MPR == 1
    ident.2 = "Post-otherTems",  # MPR == 0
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
de_results_final <- de_results_annotated %>%
    mutate(label_gene = ifelse(!is.na(WLH__CD8T_anno),label_gene, NA))
  
#write.csv(de_results,file = "output/Ttr_RvsNR_pre_deg.csv",row.names = F,quote = F)
pdf(file="output/Vocaloplot_TexTem_vs_OtherTem.pdf",width = 8,height = 6)
ggplot(de_results) + 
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
    labs(title = "Post-treatment") +
    # 主题设置 (保留你的原代码)
    theme(plot.title = element_text(hjust = 0.5, size = 20),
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

#===============================================================================
## 10 瘤内各亚群的克隆动态变化
#===============================================================================
##loading data
df <- read.delim("input/gex_tcr_combined_1216.tsv")
cd8_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )

## wash data
in.data <- df %>%
  filter(anatomic_site=="tumor") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(
    response_group = case_when(
      response_mpr == 1 ~ "R",      # 1 代表 R
      response_mpr == 0 ~ "NR",  # 2 代表 NR (注意这里改成你的实际定义)
      TRUE ~ NA_character_
    ),
    stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.", # 将 On 和 Post 合并
      TRUE ~ NA_character_
    )
  ) %>%
  # 3. 过滤掉无法定义的行
  filter(!is.na(response_group), !is.na(stage_group))

# --- 1. 全局设置 (颜色和主题) ---
my_colors <- c(
  "Post=0"    = "#0073C2FF",
  "Pre<=Post" = "#EFC000FF",
  "Pre>Post"  = "#868686FF",
  "Pre=0"     = "#CD534CFF"
)

# --- 2. 定义分析核心函数 ---
plot_clonal_dynamics <- function(current_ct, data_source) {
  
  message(paste("Processing:", current_ct))
  
  # A. 提取数据
  df_subset <- data_source %>% filter(minor_celltype == current_ct)
  
  # 如果该亚群总体细胞数太少（比如总共不到50个），统计也没意义，可以直接跳过
  # (这一步是可选的，如果你想看所有亚群，可以注释掉)
  if (nrow(df_subset) < 50) return(NULL)
  
  #### MPR point plot
  df_summarized <- df_subset %>%
    filter(minor_celltype %in% cd8_clts) %>%
    mutate(stage_group = case_when(
      treatment_stage == 
        "pre" ~ "Pre."
      ,
      treatment_stage %in% 
        c("on", "post") ~ "On./Post."
      ,
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    group_by(patient_number, stage_group) %>%
    summarise(total_cells_in_stage = n(), .groups = 
                "drop"
    )
  plot_data <- df_subset %>%
    # 仅分析 MPR 患者
    filter(response_mpr==1) %>%
    # 统一阶段分类
    mutate(stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    
    group_by(patient_number, stage_group, clone.id) %>%
    summarise(clone_size = n(), .groups = "drop") %>%
    
    ##去掉前后克隆细胞数均小于3者
    group_by(patient_number, clone.id) %>%
    filter(any(clone_size >= 3)) %>%
    ungroup() %>%
    
    
    # 3. 关联分母：将 df2 的总计数合并过来
    left_join(df_summarized, by = c("patient_number", "stage_group")) %>%
    
    # 4. 计算对数占比
    mutate(proportion_log10 = log10(clone_size / total_cells_in_stage)) %>%
    
    # 5. 转换为宽表格式
    select(patient_number, clone.id, stage_group, clone_size, proportion_log10) %>%
    pivot_wider(
      names_from = stage_group, 
      values_from = c(clone_size, proportion_log10),
      names_glue = "{stage_group}_{.value}"
    ) %>%
    
    # 6. 四分类逻辑判断
    mutate(category = case_when(
      is.na(`On./Post._proportion_log10`) & !is.na(`Pre._proportion_log10`) ~ "Post=0",
      !is.na(`On./Post._proportion_log10`) & is.na(`Pre._proportion_log10`) ~ "Pre=0",
      `Pre._proportion_log10` > `On./Post._proportion_log10`              ~ "Pre>Post",
      `Pre._proportion_log10` <= `On./Post._proportion_log10`             ~ "Pre<=Post",
      TRUE                                                                ~ "Unknown"
    ))
  plot_data <- plot_data %>%
    # 将 NA 替换为 -4
    mutate(
      `Pre._proportion_log10` = replace_na(`Pre._proportion_log10`, -4),
      `On./Post._proportion_log10` = replace_na(`On./Post._proportion_log10`, -4),
      `On./Post._clone_size` = replace_na(`On./Post._clone_size`,0),
      Pre._clone_size =replace_na(Pre._clone_size,0)
    )
  my_colors <- my_colors
  p1 <- ggplot(plot_data, aes(
    x = `Pre._proportion_log10`,        # 横轴：Pre 阶段的对数占比
    y = `On./Post._proportion_log10`,   # 纵轴：On/Post 阶段的对数占比
    size = `Pre._clone_size` + `On./Post._clone_size`, # 点的大小：克隆的总大小
    color = category                    # 点的颜色：分类
  )) +
    geom_point(alpha = 0.6) + # alpha 设置透明度，防止点重叠太多
    scale_x_continuous(limits = c(-4, max(plot_data$`Pre._proportion_log10`, na.rm = TRUE) + 0.5)) + # 调整 x 轴范围
    scale_y_continuous(limits = c(-4, max(plot_data$`On./Post._proportion_log10`, na.rm = TRUE) + 0.5)) + # 调整 y 轴范围
    
    # 添加对角线 y=x，方便判断克隆是否扩张或收缩
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    
    # 添加坐标轴和标题
    labs(
      title = paste(current_ct,"Clonal Dynamics in MPR Patients",sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.CD8+T))"),
      y = expression(Log[10] * "(Proportion(% On./Post CD8+T))"),
      size = "Clone Size", # 图例标题
      color = "Clone Category"  # 图例标题
    ) +
    theme_pubr() + # 简洁主题
    scale_color_manual(values = my_colors)+
    theme(
      plot.title = element_text(hjust = 0.5), # 标题居中
      legend.position = "none", # 图例位置
      title = element_text(size=12),
      axis.title = element_text(size = 12),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
    )
  
  #### MPR  barplot
  # 1. 聚合数据
  # 计算克隆维度的分布
  df_clone <- plot_data %>%
    group_by(category) %>%
    summarise(value = n()) %>%
    mutate(method = "Clone")
  
  # 计算细胞维度的分布 (加权 clone_size)
  df_cell <- plot_data %>%
    group_by(category) %>%
    summarise(value = sum(`On./Post._clone_size`+`Pre._clone_size`)) %>%
    mutate(method = "Cell")
  
  # 2. 合并并设置因子顺序 (确保 Clone 在左边)
  plot_df <- bind_rows(df_clone, df_cell) %>%
    mutate(method = factor(method, levels = c("Clone", "Cell"))) %>%
    mutate(category_ft=factor(category, levels = c("Post=0", "Pre>Post","Pre<=Post","Pre=0")))
  
  # 3. 绘图
  p2 <- ggplot(plot_df, aes(x = method, y = value, fill = category_ft)) +
    geom_bar(stat = "identity", position = "fill", width = 0.7) +
    # 设置 Y 轴为百分比格式
    scale_y_continuous(labels = percent_format()) +
    labs(x = NULL, y = "Percentage", fill = "Category") +
    theme_pubr() + # 简洁主题
    scale_fill_manual(values = my_colors)+
    theme(
      legend.position = "right", # 图例位置
      title = element_text(size=15),
      axis.title = element_text(size = 15),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
    )
  #### Non-MPR point plot
  df_summarized <- df_subset %>%
    filter(minor_celltype %in% cd8_clts) %>%
    mutate(stage_group = case_when(
      treatment_stage == 
        "pre" ~ "Pre."
      ,
      treatment_stage %in% 
        c("on", "post") ~ "On./Post."
      ,
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    group_by(patient_number, stage_group) %>%
    summarise(total_cells_in_stage = n(), .groups = 
                "drop"
    )
  plot_data <- df_subset %>%
    # 仅分析 Non-MPR 患者
    filter(response_mpr==0) %>%
    # 统一阶段分类
    mutate(stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    
    group_by(patient_number, stage_group, clone.id) %>%
    summarise(clone_size = n(), .groups = "drop") %>%
    
    ##去掉前后克隆细胞数均小于3者
    group_by(patient_number, clone.id) %>%
    filter(any(clone_size >= 3)) %>%
    ungroup() %>%
    
    
    # 3. 关联分母：将 df2 的总计数合并过来
    left_join(df_summarized, by = c("patient_number", "stage_group")) %>%
    
    # 4. 计算对数占比
    mutate(proportion_log10 = log10(clone_size / total_cells_in_stage)) %>%
    
    # 5. 转换为宽表格式
    select(patient_number, clone.id, stage_group, clone_size, proportion_log10) %>%
    pivot_wider(
      names_from = stage_group, 
      values_from = c(clone_size, proportion_log10),
      names_glue = "{stage_group}_{.value}"
    ) %>%
    
    # 6. 四分类逻辑判断
    mutate(category = case_when(
      is.na(`On./Post._proportion_log10`) & !is.na(`Pre._proportion_log10`) ~ "Post=0",
      !is.na(`On./Post._proportion_log10`) & is.na(`Pre._proportion_log10`) ~ "Pre=0",
      `Pre._proportion_log10` > `On./Post._proportion_log10`              ~ "Pre>Post",
      `Pre._proportion_log10` <= `On./Post._proportion_log10`             ~ "Pre<=Post",
      TRUE                                                                ~ "Unknown"
    ))
  plot_data <- plot_data %>%
    # 将 NA 替换为 -4
    mutate(
      `Pre._proportion_log10` = replace_na(`Pre._proportion_log10`, -4),
      `On./Post._proportion_log10` = replace_na(`On./Post._proportion_log10`, -4),
      `On./Post._clone_size` = replace_na(`On./Post._clone_size`,0),
      Pre._clone_size =replace_na(Pre._clone_size,0)
    )
  my_colors <- my_colors
  p3 <- ggplot(plot_data, aes(
    x = `Pre._proportion_log10`,        # 横轴：Pre 阶段的对数占比
    y = `On./Post._proportion_log10`,   # 纵轴：On/Post 阶段的对数占比
    size = `Pre._clone_size` + `On./Post._clone_size`, # 点的大小：克隆的总大小
    color = category                    # 点的颜色：分类
  )) +
    geom_point(alpha = 0.6) + # alpha 设置透明度，防止点重叠太多
    scale_x_continuous(limits = c(-4, max(plot_data$`Pre._proportion_log10`, na.rm = TRUE) + 0.5)) + # 调整 x 轴范围
    scale_y_continuous(limits = c(-4, max(plot_data$`On./Post._proportion_log10`, na.rm = TRUE) + 0.5)) + # 调整 y 轴范围
    
    # 添加对角线 y=x，方便判断克隆是否扩张或收缩
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    
    # 添加坐标轴和标题
    labs(
      title = paste(current_ct,"Clonal Dynamics in Non-MPR Patients",sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.CD8+T))"),
      y = expression(Log[10] * "(Proportion(% On./Post CD8+T))"),
      size = "Clone Size", # 图例标题
      color = "Clone Category"  # 图例标题
    ) +
    theme_pubr() + # 简洁主题
    scale_color_manual(values = my_colors)+
    theme(
      plot.title = element_text(hjust = 0.5), # 标题居中
      legend.position = "none", # 图例位置
      title = element_text(size=12),
      axis.title = element_text(size = 12),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
    )
  
  #### Non-MPR  barplot
  # 1. 聚合数据
  # 计算克隆维度的分布
  df_clone <- plot_data %>%
    group_by(category) %>%
    summarise(value = n()) %>%
    mutate(method = "Clone")
  
  # 计算细胞维度的分布 (加权 clone_size)
  df_cell <- plot_data %>%
    group_by(category) %>%
    summarise(value = sum(`On./Post._clone_size`+`Pre._clone_size`)) %>%
    mutate(method = "Cell")
  
  # 2. 合并并设置因子顺序 (确保 Clone 在左边)
  plot_df <- bind_rows(df_clone, df_cell) %>%
    mutate(method = factor(method, levels = c("Clone", "Cell"))) %>%
    mutate(category_ft=factor(category, levels = c("Post=0", "Pre>Post","Pre<=Post","Pre=0")))
  
  # 3. 绘图
  p4 <- ggplot(plot_df, aes(x = method, y = value, fill = category_ft)) +
    geom_bar(stat = "identity", position = "fill", width = 0.7) +
    # 设置 Y 轴为百分比格式
    scale_y_continuous(labels = percent_format()) +
    labs(x = NULL, y = "Percentage", fill = "Category") +
    theme_pubr() + # 简洁主题
    scale_fill_manual(values = my_colors)+
    theme(
      legend.position = "right", # 图例位置
      title = element_text(size=15),
      axis.title = element_text(size = 15),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
    )
  final_design <- p1 + p2 + p3 + p4 + plot_layout(ncol=2,guides = "collect")
}

# --- 3. 执行循环并输出 PDF ---
# 打开 PDF 设备
pdf("output/Clonal_Dynamics_Report.pdf", width = 12, height = 10)


for (ct in cd8_clts) {
  # 容错处理：防止某个细胞类型报错中断整个循环
  tryCatch({
    p <- plot_clonal_dynamics(ct, in.data)
    if (!is.null(p)) print(p)
  }, error = function(e) {
    message(paste("Error plotting", ct, ":", e$message))
  })
}

dev.off()
message("PDF 文件已生成！")

#===============================================================================
##11 c01的增长来源
#===============================================================================
df <- read.delim("input/gex_tcr_combined_1216.tsv")
cd8_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG",
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )

data <- df %>%
  filter(!is.na(clone.id),!is.na(response_mpr),minor_celltype %in% cd8_clts,anatomic_site=="tumor")
#' Trace Tpex Clone and Cell Origins between Two Treatment Stages

#' Trace Tpex Clone Origins between Two Treatment Stages
#'
#' @param data Your single-cell data frame
#' @param source_stage The baseline stage (e.g., "pre" or "on")
#' @param target_stage The follow-up stage (e.g., "on" or "post")
#' @return A ggplot object
track_tpex_origin <- function(data, source_stage, target_stage) {
  
  tpex_name <- "CD8_c01_Tem/Teff_CXCR4"
  tex_group <- c("CD8_c03_Tex_CXCL13", "CD8_c04_Tex_GNLY", "CD8_c05_Tex_IFNG")
  
  clone_info <- data %>% select(clone.id, response_mpr) %>% distinct()
  
  # --- 寻找 Target 阶段 Tpex 克隆，并记录其细胞总数 ---
  target_clones <- data %>%
    filter(treatment_stage == target_stage) %>%
    group_by(clone.id) %>%
    summarise(
      total_cells_target = n(), # 记录该克隆在目标阶段的总细胞数
      c01_n_target = sum(minor_celltype == tpex_name),
      max_prop_target = max(table(minor_celltype) / n()), 
      c01_prop_target = c01_n_target / n(),
      .groups = 'drop'
    ) %>%
    filter(c01_prop_target == max_prop_target & c01_n_target >= 3)
  
  source_clones <- data %>%
    filter(treatment_stage == source_stage) %>%
    filter(clone.id %in% target_clones$clone.id) %>% 
    group_by(clone.id) %>%
    summarise(
      c01_n_source = sum(minor_celltype == tpex_name),
      dominant_type_source = names(which.max(table(minor_celltype))),
      .groups = 'drop'
    )
  
  tpex_origins <- target_clones %>%
    left_join(source_clones, by = "clone.id") %>%
    left_join(clone_info, by = "clone.id") %>%
    mutate(
      origin = case_when(
        is.na(c01_n_source) ~ "Migrated from other sites",
        c01_n_source > 0 & c01_n_target > c01_n_source ~ "In situ expansion",
        c01_n_source > 0 & c01_n_target <= c01_n_source ~ "Persistence",
        c01_n_source == 0 & dominant_type_source %in% tex_group ~ "Converted from Tex",
        c01_n_source == 0 & !(dominant_type_source %in% tex_group) ~ paste0("Converted from ", dominant_type_source),
        TRUE ~ "Unknown"
      )
    )
  
  # --- 核心修改：同时计算克隆数和细胞数，并转换为长格式作图 ---
  plot_data <- tpex_origins %>%
    group_by(response_mpr, origin) %>%
    summarise(
      clone_count = n(), 
      cell_count = sum(total_cells_target), # 累加细胞数
      .groups = 'drop'
    ) %>%
    group_by(response_mpr) %>%
    mutate(
      total_clones = sum(clone_count),
      total_cells = sum(cell_count),
      `Clone Proportion` = clone_count / total_clones * 100,
      `Cell Proportion`  = cell_count / total_cells * 100,
      Response = ifelse(response_mpr == 1, "R (Responder)", "NR (Non-Responder)") 
    ) %>%
    # 将两种占比和数量融合为画图用的长格式
    pivot_longer(
      cols = c(`Clone Proportion`, `Cell Proportion`),
      names_to = "Metric",
      values_to = "Percent"
    ) %>%
    mutate(
      # 动态设定图上的文字标签是显示克隆数还是细胞数
      label_count = ifelse(Metric == "Clone Proportion", clone_count, cell_count) 
    )
  
  # 调整因子的顺序，使出图的左右顺序固定
  plot_data$Metric <- factor(plot_data$Metric, levels = c("Clone Proportion", "Cell Proportion"))
  
  title_text <- paste0("Origins of ", toupper(target_stage), "-stage Tpex")
  
  p <- ggplot(plot_data, aes(x = Response, y = Percent, fill = origin)) +
    geom_bar(stat = "identity", position = "stack", width = 0.6, color = "white") +
    geom_text(aes(label = sprintf("%d\n(%.1f%%)", label_count, Percent)), 
              position = position_stack(vjust = 0.5), 
              color = "black", size = 3) +
    scale_fill_brewer(palette = "Set3", name = "Origin") + 
    # 使用分面，把 Clone 和 Cell 比例分开展示
    facet_wrap(~ Metric) +
    labs(
      title = title_text,
      subtitle = paste0("Traced back to ", toupper(source_stage), " stage"),
      x = "Clinical Response", y = "Percentage (%)"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
      strip.text = element_text(face = "bold", size = 12), # 分面标题加粗
      panel.grid.major.x = element_blank()
    )
  
  return(p)
}
# 1. 绘制 Pre -> Post 的图（即你最开始的需求）
p_pre_post <- track_tpex_origin(data, source_stage = "pre", target_stage = "post")
print(p_pre_post)

# 2. 绘制 Pre -> On 的图（追溯 On 阶段 Tpex 克隆的来源）
p_pre_on   <- track_tpex_origin(data, source_stage = "pre", target_stage = "on")
print(p_pre_on)

# 3. 绘制 On -> Post 的图（追溯 Post 阶段 Tpex 克隆在 On 阶段的来源）
p_on_post  <- track_tpex_origin(data, source_stage = "on",  target_stage = "post")
print(p_on_post)

### 
data1 <- df %>%
  filter(!is.na(clone.id),!is.na(response_mpr),minor_celltype %in% cd8_clts)

tpex_name <- "CD8_c01_Tem/Teff_CXCR4"

clone_info <- data1 %>% select(clone.id, response_mpr) %>% distinct()
tumor_data <- data1 %>% filter(anatomic_site != "blood") 
blood_clones_post <- data1 %>%
  filter(treatment_stage == "post" & anatomic_site == "blood") %>%
  pull(clone.id) %>% unique()

# 修改函数：保留 total_cells 列
get_migrated_clones <- function(tumor_df, source_stage, target_stage) {
  target_clones <- tumor_df %>%
    filter(treatment_stage == target_stage) %>%
    group_by(clone.id) %>%
    summarise(
      total_cells = n(), # <--- 这里有该克隆在目标阶段的总细胞数
      c01_n = sum(minor_celltype == tpex_name),
      max_prop = max(table(minor_celltype) / n()), 
      c01_prop = c01_n / n(),
      .groups = 'drop'
    ) %>%
    filter(c01_prop == max_prop & c01_n >= 3)
  
  source_clones <- tumor_df %>%
    filter(treatment_stage == source_stage) %>%
    filter(clone.id %in% target_clones$clone.id) %>% 
    group_by(clone.id) %>%
    summarise(c01_n_source = sum(minor_celltype == tpex_name), .groups = 'drop')
  
  migrated_df <- target_clones %>%
    left_join(source_clones, by = "clone.id") %>%
    filter(is.na(c01_n_source)) %>%
    mutate(transition = paste0(toupper(source_stage), " -> ", toupper(target_stage))) %>%
    select(clone.id, transition, total_cells) # <--- 把 total_cells 选出来传递下去
  
  return(migrated_df)
}

migrated_pre_on   <- get_migrated_clones(tumor_data, "pre", "on")
migrated_pre_post <- get_migrated_clones(tumor_data, "pre", "post")
migrated_on_post  <- get_migrated_clones(tumor_data, "on", "post")

all_migrated <- bind_rows(migrated_pre_on, migrated_pre_post, migrated_on_post) %>%
  left_join(clone_info, by = "clone.id") %>%
  mutate(
    blood_detection = ifelse(clone.id %in% blood_clones_post, "Found in blood", "Not in blood"),
    Response = ifelse(response_mpr == 1, "R (Responder)", "NR (Non-Responder)")
  )

# --- 核心修改：同时计算克隆与细胞的统计量，并转为长格式 ---
plot_data <- all_migrated %>%
  group_by(Response, transition, blood_detection) %>%
  summarise(
    clone_count = n(),
    cell_count = sum(total_cells), # 累加细胞总数
    .groups = 'drop'
  ) %>%
  group_by(Response, transition) %>%
  mutate(
    total_clones = sum(clone_count),
    total_cells = sum(cell_count),
    `Clone Proportion` = clone_count / total_clones * 100,
    `Cell Proportion`  = cell_count / total_cells * 100
  ) %>%
  pivot_longer(
    cols = c(`Clone Proportion`, `Cell Proportion`),
    names_to = "Metric",
    values_to = "Percent"
  ) %>%
  mutate(
    label_count = ifelse(Metric == "Clone Proportion", clone_count, cell_count)
  )

plot_data$transition <- factor(plot_data$transition, levels = c("PRE -> ON", "ON -> POST", "PRE -> POST"))
plot_data$blood_detection <- factor(plot_data$blood_detection, levels = c("Found in blood", "Not in blood"))
plot_data$Metric <- factor(plot_data$Metric, levels = c("Clone Proportion", "Cell Proportion"))

# --- 绘图：使用 facet_grid 实现二位矩阵式的分面结构 ---
p_blood_check <- ggplot(plot_data, aes(x = transition, y = Percent, fill = blood_detection)) +
  geom_bar(stat = "identity", width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%d\n(%.1f%%)", label_count, Percent)), 
            position = position_stack(vjust = 0.5), 
            color = "white", fontface = "bold", size = 3) +
  # 使用 facet_grid(Response ~ Metric) 创建行列交叉分面
  facet_grid(Response ~ Metric) +
  scale_fill_manual(values = c("Found in blood" = "#E41A1C", "Not in blood" = "#377EB8")) +
  labs(
    title = "Peripheral blood Origin of Migrated Tpex",
    subtitle = "Comparing Clone Counts vs Cellular Expansion",
    x = "Treatment Transition", y = "Percentage (%)", fill = "Post-stage Blood Detection"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1) # 旋转X轴标签防止拥挤
  )

print(p_blood_check)

#===============================================================================
##12 CD4及CD8的GSEA分析
#===============================================================================
##先整理数据集
##1 Miller 小鼠肿瘤 Miller, B. C. et al. Subsets of exhausted CD8+ T cells differentially mediate tumor control and respond to checkpoint blockade. Nat. Immunol. 20, 326–336 (2019).
degs_Miller <- read.csv("input/DEGs_Miller_TexpvstTex.csv")

####这是个老鼠基因集，先转成人的
mouse_genes <- degs_Miller$Gene

# ------------------------------------------------------------------
# 步骤 1：利用 org.Mm.eg.db 将旧别名（Alias）统一转换为当前官方标准 Symbol
# 这一步能捞回很多像 Rik 这样被更新了名字的基因
# ------------------------------------------------------------------
gene_mapping <- bitr(mouse_genes, 
                     fromType = "ALIAS", 
                     toType = "SYMBOL", 
                     OrgDb = org.Mm.eg.db, 
                     drop = FALSE)

# 提取标准化后的小鼠官方 Symbol
standard_mouse_genes <- unique(na.omit(gene_mapping$SYMBOL))

# ------------------------------------------------------------------
# 步骤 2：使用 babelgene 将小鼠标准 Symbol 映射为人类同源基因
# ------------------------------------------------------------------
ortho_res <- orthologs(genes = standard_mouse_genes, 
                       species = "mouse", 
                       human = FALSE)

degs_Miller_human <- degs_Miller %>%
  # 1. 先用左连接，把 bitr 的标准 Symbol 拼接到原始数据框
  # 注意：你的原始列名是 "Gene"，对应 gene_mapping 里的 "ALIAS"
  left_join(gene_mapping, by = c("Gene" = "ALIAS")) %>%
  
  # 2. 关键一步：使用 inner_join 连接人类同源基因结果
  # 只有在 ortho_res 中存在对应人类基因的小鼠 Symbol 才会保留，其余的行会自动被删掉
  inner_join(ortho_res, by = c("SYMBOL" = "symbol")) %>%
  
  # 3. 重命名新加的列，让数据框更整洁（同时保留了原始 degs_Miller 的所有分析数据）
  rename(
    Current_Mouse_Symbol = SYMBOL,
    Human_Symbol = human_symbol,
    Relationship_Type = support
  ) %>%
  dplyr::select(Human_Symbol,log2FoldChange,pvalue,padj)

custom_gene_sets <- bind_rows(
  # 提取 Texp 高表达基因
  degs_Miller_human %>% 
    filter(padj < 0.05, log2FoldChange > 1) %>% 
    mutate(term = "Miller_mouseTumor_Texp_Signature") %>% 
    select(term, gene = Human_Symbol),
  
  # 提取 tTex 高表达基因
  degs_Miller_human %>% 
    filter(padj < 0.05, log2FoldChange < -1) %>% 
    mutate(term = "Miller_mouseTumor_tTex_Signature") %>% 
    select(term, gene = Human_Symbol)
)
Miller_final <- custom_gene_sets %>% rename(Human_Symbol=gene)

##2 Beltra mouseLCMV Beltra, J.-C. et al. Developmental relationships of four exhausted CD8+ T cell subsets reveals underlying transcriptional and epigenetic landscape control mechanisms. Immunity 52, 825–841 (2020).
degs_beltra_Texprog1 <- read.csv("input/DEGs_Beltra_Texprog1.csv")
colnames(degs_beltra_Texprog1)[1] <- "Gene"
degs_beltra_Texprog1$term <- "Beltra_LCMV_Texprog1_Signature"

degs_beltra_Texprog2 <- read.csv("input/DEGs_Beltra_Texprog2.csv")
colnames(degs_beltra_Texprog2)[1] <- "Gene"
degs_beltra_Texprog2$term <- "Beltra_LCMV_Texprog2_Signature"

degs_beltra_Texint <- read.csv("input/DEGs_Beltra_Texint.csv")
colnames(degs_beltra_Texint)[1] <- "Gene"
degs_beltra_Texint$term <- "Beltra_LCMV_Texint_Signature"

degs_beltra_Texterm <- read.csv("input/DEGs_Beltra_Texterm.csv")
colnames(degs_beltra_Texterm)[1] <- "Gene"
degs_beltra_Texterm$term <- "Beltra_LCMV_Texterm_Signature"

filter_and_extract <- function(df) {
  df %>%
    # 第一步：筛选。跳过 Gene 和 term 列，只要其它列里有 1 就保留
    filter(if_any(-c(Gene, term), ~ . == 1)) %>%
    # 第二步：提取。抛弃那些名字各不相同的冗余列，只保留我们需要的两列
    select(Gene, term)
}

# 2. 对四个数据框分别调用函数，并直接纵向合并
final_merged_degs <- bind_rows(
  filter_and_extract(degs_beltra_Texprog1),
  filter_and_extract(degs_beltra_Texprog2),
  filter_and_extract(degs_beltra_Texint),
  filter_and_extract(degs_beltra_Texterm)
)

###把小鼠基因转成人类基因
unique_mouse_genes <- unique(final_merged_degs$Gene)
gene_mapping <- bitr(unique_mouse_genes, 
                     fromType = "ALIAS", 
                     toType = "SYMBOL", 
                     OrgDb = org.Mm.eg.db, 
                     drop = FALSE) # 就算没找到也保留，方便排查
standard_mouse_symbols <- unique(na.omit(gene_mapping$SYMBOL))
ortho_res <- orthologs(genes = standard_mouse_symbols, 
                       species = "mouse", 
                       human = FALSE)
final_human_degs <- final_merged_degs %>%
  # 1. 挂载小鼠标准 Symbol
  left_join(gene_mapping, by = c("Gene" = "ALIAS")) %>%
  
  # 2. 内连接人类同源结果（自动过滤掉转换失败的基因）
  inner_join(ortho_res, by = c("SYMBOL" = "symbol")) %>%
  
  # 3. 只保留我们需要的列，并重命名让后续 GSEA 更方便
  select(
    term,                          # 保留亚群标签列
    Human_Symbol = human_symbol
  ) %>%
  
  # 4. 去重：防止 1 个小鼠基因对应多个同源人类基因导致同一亚群里出现重复项
  distinct()
Beltra_final <- final_human_degs

### Hudson mouseLCMV Hudson, W. H. et al. Proliferating transitory T Cells with an effector-like transcriptional signature emerge from PD-1+ stem-like CD8+ T cells during chronic infection. Immunity 51, 1043–1058 (2019).
degs_Hudson_Tstemlike <- read.csv("input/Cd101-Tim3-vsCD101-Tim3+.csv")
degs_Hudson_Texterm <- read.csv("input/CD101+Tim3+vsCD101-Tim3+.csv")

# ------------------------------------------------------------------
# 步骤 1：定义差异基因筛选阈值（可根据你的实际数据量进行微调）
# ------------------------------------------------------------------
p_cutoff <- 0.05
lfc_cutoff <- 0  # 如果基因太多，可以改为 0.5 或 1 来提高标准

# 2. 提取 Tstemlike 的上调基因 (第一个数据集 > 0)
genes_Tstemlike <- degs_Hudson_Tstemlike %>%
  filter(padj < p_cutoff, log2FoldChange > lfc_cutoff) %>%
  pull(external_gene_name)

# 3. 提取 Texterm 的上调基因 (第二个数据集 > 0)
genes_Texterm <- degs_Hudson_Texterm %>%
  filter(padj < p_cutoff, log2FoldChange > lfc_cutoff) %>%
  pull(external_gene_name)

# 4. 提取 Textran 的基因：寻找两个数据集都下调的“交集基因”
genes_Textran_ds1 <- degs_Hudson_Tstemlike %>%
  filter(padj < p_cutoff, log2FoldChange < -lfc_cutoff) %>%
  pull(external_gene_name)

genes_Textran_ds2 <- degs_Hudson_Texterm %>%
  filter(padj < p_cutoff, log2FoldChange < -lfc_cutoff) %>%
  pull(external_gene_name)

genes_Textran <- intersect(genes_Textran_ds1, genes_Textran_ds2) # 取交集

# ------------------------------------------------------------------
# 步骤 2：合并成初步的 Gene 和 term 对照表
# ------------------------------------------------------------------
hudson_merged_degs <- bind_rows(
  tibble(Gene = genes_Tstemlike, term = "Hudson_LCMV_Tstemlike"),
  tibble(Gene = genes_Texterm, term = "Hudson_LCMV_Texterm"),
  tibble(Gene = genes_Textran, term = "Hudson_LCMV_Textran")
) %>% 
  # 过滤掉可能存在的空字符串或 NA 基因名
  filter(Gene != "" & !is.na(Gene))

# ------------------------------------------------------------------
# 步骤 3：从小鼠基因转换为人类基因
# ------------------------------------------------------------------
unique_mouse_genes <- unique(hudson_merged_degs$Gene)

# 1) 用 bitr 捞回可能存在的 Alias 并统一为标准小鼠 Symbol
gene_mapping <- bitr(unique_mouse_genes, 
                     fromType = "ALIAS", 
                     toType = "SYMBOL", 
                     OrgDb = org.Mm.eg.db, 
                     drop = FALSE)

# 2) 用 babelgene 映射人类同源基因
standard_mouse_symbols <- unique(na.omit(gene_mapping$SYMBOL))
ortho_res <- orthologs(genes = standard_mouse_symbols, 
                       species = "mouse", 
                       human = FALSE)

# 3) 最终合并与去重，得到纯净的 GSEA 输入格式
final_hudson_human_degs <- hudson_merged_degs %>%
  left_join(gene_mapping, by = c("Gene" = "ALIAS")) %>%
  inner_join(ortho_res, by = c("SYMBOL" = "symbol")) %>%
  select(term, Human_Symbol = human_symbol) %>%
  distinct()

Hudson_final <- final_hudson_human_degs

### Utzschneider Utzschneider D, Charmoy M, Chennupati V T Cell Factor 1-Expressing Memory-like CD8+ T Cells Sustain the Immune Response to Chronic Viral Infections Immunity, 45, 415-427
Utzschneider_Tpex <- read.csv("input/UtzschneiderTCF+Tpex.csv")
Utzschneider_Tpex$term <- "UtzschneiderTCF_mouseLCMV_TCF7+Tpex"
Utzschneider_Tex <- read.csv("input/UtzschneiderTCF-Tex.csv")
Utzschneider_Tex$term <- "UtzschneiderTCF_mouseLCMV_TCF7-Tex"

# 1. 读入数据并直接合并，只提取小鼠基因列（Gene_Symbol）和亚群标签列（term）
utz_merged <- bind_rows(Utzschneider_Tpex, Utzschneider_Tex) %>%
  select(Gene = Gene_Symbol, term) %>%
  filter(Gene != "" & !is.na(Gene)) # 安全过滤空值

# 2. 提取所有唯一的小鼠基因
unique_mouse_genes <- unique(utz_merged$Gene)

# 3. 使用 bitr 统一转化为小鼠官方标准 Symbol（捞回可能存在的旧别名和 Rik 基因）
gene_mapping <- bitr(unique_mouse_genes, 
                     fromType = "ALIAS", 
                     toType = "SYMBOL", 
                     OrgDb = org.Mm.eg.db, 
                     drop = FALSE)

# 4. 使用 babelgene 映射人类同源基因 (确保 human = FALSE)
standard_mouse_symbols <- unique(na.omit(gene_mapping$SYMBOL))
ortho_res <- orthologs(genes = standard_mouse_symbols, 
                       species = "mouse", 
                       human = FALSE)

# 5. 最终拼接与去重，得到纯净的 GSEA 格式（term 和 Human_Symbol）
final_utz_human_degs <- utz_merged %>%
  left_join(gene_mapping, by = c("Gene" = "ALIAS")) %>%
  inner_join(ortho_res, by = c("SYMBOL" = "symbol")) %>%
  select(term, Human_Symbol = human_symbol) %>%
  distinct()
Utzschneider_final <- final_utz_human_degs

all_custom_signatures <- bind_rows(Miller_final,Beltra_final,Hudson_final,Utzschneider_final)
save(all_custom_signatures,file="RData/GSEA_Gene_Datasets.rda")

##导入seurat对象做分析
CD8T_seurat <- readRDS("RData/CD8T_reanno.rds")
CD8T_seurat <- UpdateSeuratObject(CD8T_seurat) 
CD8T_seurat <- NormalizeData(object = CD8T_seurat, normalization.method = "LogNormalize", scale.factor = 10000)


# ------------------------------------------------------------------
# 步骤 1：设置 Seurat 对象的聚类标签并获取亚群列表
# ------------------------------------------------------------------
Idents(CD8T_seurat) <- "minor_celltype"
cluster_names <- levels(CD8T_seurat) # 获取所有CD8亚群的名称

# 创建一个空的列表，用来存放每个亚群的 GSEA 结果
gsea_results_list <- list()

# ------------------------------------------------------------------
# 步骤 2：使用 for 循环对每个亚群执行 GSEA
# ------------------------------------------------------------------
for (cluster in cluster_names) {
  
  message(paste0("正在处理亚群: ", cluster, " ..."))
  
  # 1. 计算该亚群相比于其他所有细胞的差异基因（必须包含所有背景基因）
  # 注意：必须把阈值降到0，才能获得全基因列表用于 GSEA 排序
  cluster_markers <- FindMarkers(CD8T_seurat, 
                                 ident.1 = cluster, 
                                 logfc.threshold = 0, 
                                 min.pct = 0)
  
  # ------------------------------------------------------------------
  # 步骤 2：提取并生成降序排列的 named vector (修正版)
  # ------------------------------------------------------------------
  
  # a. 计算当前亚群有限的 FC 最大值和最小值，用于平替 Inf 和 -Inf
  max_fc <- max(cluster_markers$avg_log2FC[is.finite(cluster_markers$avg_log2FC)], na.rm = TRUE)
  min_fc <- min(cluster_markers$avg_log2FC[is.finite(cluster_markers$avg_log2FC)], na.rm = TRUE)
  
  # b. 安全的提取流程
  ranked_df <- cluster_markers %>%
    tibble::rownames_to_column("gene") %>%  # 关键修复1：显式提取行名作为一列，防止排序后名称错乱
    filter(!is.na(avg_log2FC)) %>%
    mutate(avg_log2FC = case_when(          # 关键修复2：处理 Inf 和 -Inf，使其变成有限值
      avg_log2FC == Inf ~ max_fc + 0.1,     # 赋予一个略大于最大有限值的值
      avg_log2FC == -Inf ~ min_fc - 0.1,    # 赋予一个略小于最小有限值的值
      TRUE ~ avg_log2FC
    )) %>%
    arrange(desc(avg_log2FC))               # 根据修复后的 FC 值进行降序排列
  
  # c. 生成最终的 named vector
  ranked_gene_list <- ranked_df$avg_log2FC
  names(ranked_gene_list) <- ranked_df$gene # 名字和数值绝对一一对应
  
  # 3. 运行 GSEA
  set.seed(123) # 设置随机种子保证结果可重复
  gsea_res <- GSEA(geneList = ranked_gene_list,
                   TERM2GENE = all_custom_signatures,
                   pvalueCutoff = 1,  # 设为1，强制保留所有 term 的结果，方便后续看整体热图
                   minGSSize = 5,     # 如果你的 signature 较小，这里可以设低一点
                   maxGSSize = 3000,
                   nPermSimple = 100000,)
  
  # 4. 如果该亚群有计算结果，则加上亚群标签并存入列表
  if (nrow(as.data.frame(gsea_res)) > 0) {
    res_df <- as.data.frame(gsea_res) %>%
      mutate(Seurat_Cluster = cluster) # 添加一列记录这是哪个单细胞亚群的结果
    
    gsea_results_list[[cluster]] <- res_df
  }
}

# ------------------------------------------------------------------
# 步骤 3：合并所有结果为一个总数据框
# ------------------------------------------------------------------
final_gsea_summary <- bind_rows(gsea_results_list)

# 查看最终结果
head(final_gsea_summary %>% select(Seurat_Cluster, ID, NES, pvalue, p.adjust))

##画图
# ------------------------------------------------------------------
# 步骤 1：数据清洗与转换
# ------------------------------------------------------------------
plot_data <- final_gsea_summary %>%
  # 1. 计算 -log10(pvalue) 用于控制点的大小
  # 加 1e-10 是为了防止 pvalue 绝对等于 0 时导致 -log10(0) 报错变成 Inf
  mutate(log_p = -log10(pvalue + 1e-10)) %>%
  
  # 2. 【可选填】规范化别人的亚群名字（去掉前缀），让纵轴更美观
  # 比如把 "Hudson_LCMV_Tstemlike" 变成 "Tstemlike (Hudson)"
  mutate(ID = gsub("Beltra_LCMV_", "", ID),
         ID = gsub("Hudson_LCMV_", "", ID),
         ID = gsub("UtzschneiderTCF_mouseLCMV_", "", ID))

# 💡 避坑提示：如果你想严格控制横轴（你的亚群）和纵轴（别人的亚群）的显示顺序，
# 请取消下面两行代码的注释，并把你的亚群名字按顺序写进 levels 里：
# plot_data$Seurat_Cluster <- factor(plot_data$Seurat_Cluster, levels = c("亚群A", "亚群B", "亚群C"))
# plot_data$ID <- factor(plot_data$ID, levels = c("Tstemlike", "Texprog1", "Texterm"))

# ------------------------------------------------------------------
# 步骤 2：使用 ggplot2 绘图
# ------------------------------------------------------------------
p <- ggplot(plot_data, aes(x = Seurat_Cluster, y = ID)) +
  # 核心：大小映射给 p值，颜色映射给 NES
  geom_point(aes(size = log_p, color = NES)) +  
  
  # 颜色分支：还原原图的经典“蓝-白-红”渐变色，中心点（Midpoint）严格设为 0
  scale_color_gradient2(
    low = "#2166ac",      # 负相关（深蓝）
    mid = "#f7f7f7",      # 不显著/无相关（趋近于白）
    high = "#b2182b",     # 正相关（深红）
    midpoint = 0, 
    name = "NES"
  ) +
  
  # 大小分支：调整圆圈的物理大小范围（range），让视觉对比更强烈
  scale_size_continuous(
    range = c(2, 8), 
    name = expression(-log[10](P~value))
  ) +
  
  # 皮肤定制：强力还原原图的四周黑边框、无网格线风格
  theme_bw() + 
  theme(
    panel.grid = element_blank(),                                      # 擦除背景网格线
    panel.border = element_rect(color = "black", linewidth = 0.8),     # 还原四周的矩形黑框
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,       # 横轴标签旋转 45 度，防止重叠
                               color = "black", size = 10, face = "plain"),
    axis.text.y = element_text(color = "black", size = 10),
    axis.title = element_blank(),                                      # 擦除 X 轴和 Y 轴的大标题
    axis.ticks = element_line(color = "black"),                        # 显式保留刻度线
    legend.position = "right",                                         # 图例放右边（想放底部可以改成 "bottom"）
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9)
  )

# ------------------------------------------------------------------
# 步骤 3：预览并导出
# ------------------------------------------------------------------
print(p)

# 建议导出为 PDF 矢量图，方便后期放进 Figure 里面
ggsave("GSEA_similarity_bubble_plot.pdf", plot = p, width = 7, height = 6)

# -------------------------------------------------------------------------
# 2. 对基因集进行归类并强制排序 (Tpex -> Textran -> Texterm)
# -------------------------------------------------------------------------
# 根据你提供的 10 个 ID，我们精细定义它们的归属和先后顺序
tpex_levels    <- c("UtzschneiderTCF_mouseLCMV_TCF7+Tpex", "Miller_mouseTumor_Texp", 
                    "Beltra_LCMV_Texprog1", "Beltra_LCMV_Texprog2") # 共 4 个

textran_levels <- c("Hudson_LCMV_Textran", 
                    "Beltra_LCMV_Texint") # 共 3 个

texterm_levels <- c("Hudson_LCMV_Texterm", "UtzschneiderTCF_mouseLCMV_TCF7-Tex", 
                    "Beltra_LCMV_Texterm","Miller_mouseTumor_tTex") # 共 3 个

# 合并为最终的横轴 Factor Level 顺序
target_order <- c(tpex_levels, textran_levels, texterm_levels)

# 将 Clean_ID 转换为因子，锁死横轴顺序
plot_df$Clean_ID <- factor(plot_df$Clean_ID, levels = target_order)

# -------------------------------------------------------------------------
# 3. 计算分类虚线的位置
# -------------------------------------------------------------------------
# Tpex 有 4 个，所以第一条线在第 4 和第 5 个元素之间，即 4.5
# Textran 有 3 个，第二条线在 4 + 3 = 7 之后，即 7.5
vline_positions <- c(4.5, 7.5)

#===============================================================================
##13 CD8T各亚群被调控的情况
#===============================================================================
##loading pkgs
library(CellChat) #v 2.1.2
library(qs)
library(pheatmap)
library(dplyr)
library(tidyr)
library(ggplot2)


## minor_celltype all
##loading files
load("RData/df_minorcelltype_All_net.Rdata")
cellchat <- qread("RData/cellchat_minorcelltype_All.qs")
cellchat <- aggregateNet(cellchat)
### 只看T,NK,Macro,Mono
# 找出需要剔除的细胞名
cells_to_keep <- c( 
  'c01_CD4_Tn_TCF7',
  'c02_CD4_Tcm_S1PR1',
  'c03_CD4_Tcm_ANXA1',
  'c04_CD4_Tem_NR4A1',
  'c05_CD4_Treg_FOXP3',
  'c06_CD4_TOX',
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG",
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2",
  'c23_Mono_CD14',
  'c24_Mono_HDAC9',
  'c25_Mono_FCGR3A',
  'c26_Mono_CCL5',
  'c27_Macro_C1QC',
  'c28_Macro_G0S2',
  'c29_cDC1_CADM1',
  'c30_cDC2_OTUD1',
  'c31_cDC2_CD1A',
  'c32_cDC2_CD1D',
  'c33_cDC3_LAMP3',
  'c34_pDC_MZB1',
  'c35_DC_ECE1'
)

## 2. 定义各大类细胞字典
cell_groups <- list(
  CD4T = c('c01_CD4_Tn_TCF7', 'c02_CD4_Tcm_S1PR1', 'c03_CD4_Tcm_ANXA1', 
           'c04_CD4_Tem_NR4A1', 'c05_CD4_Treg_FOXP3', 'c06_CD4_TOX'),
  
  CD8T = c("CD8_c01_Tem/Teff_CXCR4", "CD8_c02_Tem/Teff_CCL5", "CD8_c03_Tex_CXCL13", 
           "CD8_c04_Tex_GNLY", "CD8_c05_Tex_IFNG", "CD8_c06_T_IL7R", "CD8_c07_Temra_FGFBP2"),
  
  Mono_Macro = c('c23_Mono_CD14', 'c24_Mono_HDAC9', 'c25_Mono_FCGR3A', 'c26_Mono_CCL5','c27_Macro_C1QC', 'c28_Macro_G0S2'),
  
  DC = c('c29_cDC1_CADM1', 'c30_cDC2_OTUD1', 'c31_cDC2_CD1A', 
         'c32_cDC2_CD1D', 'c33_cDC3_LAMP3', 'c34_pDC_MZB1', 'c35_DC_ECE1')
)

cells_to_keep <- unname(unlist(cell_groups))

## 3. 提取子集数据
cellchat_sub <- subsetCellChat(cellchat, idents.use = cells_to_keep)
cellchat_sub <- aggregateNet(cellchat_sub)

# 获取通讯数量矩阵
mat <- cellchat_sub@net$count

# 获取每个亚群的细胞数，用于节点大小
groupSize_all <- as.numeric(table(cellchat_sub@idents))
names(groupSize_all) <- levels(cellchat_sub@idents)

## 4. 创建输出文件夹
out_dir <- "output/CellChat_Circle_Clean"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## 5. 循环绘图：只保留相关的 Source 和 Target 节点
for (target_cell in cells_to_keep) {
  
  safe_target_name <- gsub("/", "_", target_cell)
  pdf_file <- file.path(out_dir, paste0("Interaction_to_", safe_target_name, ".pdf"))
  
  pdf(pdf_file, width = 6, height = 6) # 节点少了，画布可以稍微小一点
  
  for (group_name in names(cell_groups)) {
    source_cells <- cell_groups[[group_name]]
    
    # 确保 source 和 target 都在矩阵中
    valid_sources <- intersect(source_cells, rownames(mat))
    if (length(valid_sources) == 0 || !(target_cell %in% colnames(mat))) next
    
    # 【核心优化】：定义当前图只需要显示的节点（Source大类 + Target亚群）
    # 使用 unique 是为了防止 target_cell 本身就属于 source_cells（自交互）时出现重复节点
    nodes_to_plot <- unique(c(valid_sources, target_cell))
    
    # 从原始大矩阵中，切出一个只包含 nodes_to_plot 的小矩阵
    mat_small <- mat[nodes_to_plot, nodes_to_plot, drop = FALSE]
    
    # 在这个小矩阵中，我们只保留 Source -> Target 的连线，其他连线全部清零
    mat_clean <- matrix(0, nrow = nrow(mat_small), ncol = ncol(mat_small), dimnames = dimnames(mat_small))
    
    # 如果 target_cell 包含在 source 组内（比如 CD8T内部调控），也要正常画
    mat_clean[valid_sources, target_cell] <- mat_small[valid_sources, target_cell]
    
    # 检查是否有实质性的通讯连线
    if (sum(mat_clean) > 0) {
      
      # 提取当前图中节点对应的大小
      current_groupSize <- groupSize_all[nodes_to_plot]
      
      # 绘制圈图：此时图上只有 source 亚群和 1 个 target 亚群
      netVisual_circle(
        mat_clean, 
        vertex.weight = current_groupSize, 
        weight.scale = TRUE, 
        label.edge = TRUE,
        title.name = paste0(group_name, " -> ", target_cell)
      )
    }
  }
  
  dev.off()
  message("Finished clean plotting for: ", target_cell)
}

message("所有精简版图片已保存至: ", out_dir)

library(ComplexHeatmap)
library(circlize)

# 假设数据准备：
# mat_reg: 行为 Ligand，列为 Target Gene 的矩阵 (regulatory potential)
# vec_act: 行为 Ligand，值为 Ligand Activity 的向量

# 颜色设置
col_fun_act <- colorRamp2(c(0.1, 0.15), c("white", "orange")) # 配体活性配色
col_fun_reg <- colorRamp2(c(0, 0.006), c("white", "purple")) # 调控潜力配色

# 1. 绘制左侧 Ligand Activity 条状热图
hm_act <- Heatmap(as.matrix(vec_act), 
                  name = "Ligand activity",
                  col = col_fun_act,
                  width = unit(1, "cm"),
                  cluster_rows = FALSE,
                  show_row_names = TRUE,
                  show_column_names = FALSE,
                  heatmap_legend_param = list(direction = "horizontal"))

# 2. 绘制右侧 Regulatory Potential 矩阵热图
hm_reg <- Heatmap(mat_reg, 
                  name = "Regulatory potential",
                  col = col_fun_reg,
                  cluster_rows = FALSE,
                  cluster_columns = FALSE,
                  show_row_names = FALSE, # 右侧矩阵不需要再显示Ligand名
                  show_column_names = TRUE,
                  column_names_rot = 90,
                  heatmap_legend_param = list(direction = "horizontal"))

# 3. 组合并添加标题
ht_list <- hm_act + hm_reg

draw(ht_list, 
     column_title = "Predicted target genes in CD8+ Tex-SPRY1 cells",
     column_title_side = "top",
     heatmap_legend_side = "bottom")





























#-------------------------------------------------------------------------------
##15 CD8T各亚群趋化因子受体的表达情况
#-------------------------------------------------------------------------------
### 0. 加载包
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(scales)
library(grid)

### 1. 导入Seurat并标准化
Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds")

Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj)

Tcell_seurat_obj <- NormalizeData(
  object = Tcell_seurat_obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000
)
head(Tcell_seurat_obj@meta.data)

### 2. 导入临床信息并加入metadata
df_gex <- read.delim("input/df_CD8T_225.tsv")


meta <- Tcell_seurat_obj@meta.data %>%
  rownames_to_column("cell_id")

meta <- meta %>%
  left_join(
    df_gex %>% 
      select(
        cell_id,
        Stage,
        patient,
        patient_id,
        patient_number,
        response_mpr
      ),
    by="cell_id"
  )


rownames(meta) <- meta$cell_id


Tcell_seurat_obj@meta.data <- meta
head(Tcell_seurat_obj@meta.data)

###3. 定义三个CD8对象
Tcell_seurat_obj$CD8_group <- NA


Tcell_seurat_obj$CD8_group[
  Tcell_seurat_obj$minor_celltype ==
    "CD8_c01_Tem/Teff_CXCR4"
] <- "c01_CXCR4"


Tcell_seurat_obj$CD8_group[
  Tcell_seurat_obj$minor_celltype ==
    "CD8_c02_Tem/Teff_CCL5"
] <- "c02_CCL5"


Tcell_seurat_obj$CD8_group[
  Tcell_seurat_obj$minor_celltype %in%
    c(
      "CD8_c03_Tex_CXCL13",
      "CD8_c04_Tex_GNLY",
      "CD8_c05_Tex_IFNG"
    )
] <- "c03_c05_Tex"


Tcell_seurat_obj <- subset(
  Tcell_seurat_obj,
  subset=!is.na(CD8_group)
)

### 4. response和group label
Tcell_seurat_obj$response <- ifelse(
  Tcell_seurat_obj$response_mpr==1,
  "R",
  ifelse(
    Tcell_seurat_obj$response_mpr==0,
    "NR",
    NA
  )
)


Tcell_seurat_obj <- subset(
  Tcell_seurat_obj,
  subset=!is.na(response)
)


Tcell_seurat_obj$group_label <- paste0(
  Tcell_seurat_obj$response,
  ".",
  Tcell_seurat_obj$Stage
)


target_order <- c(
  "NR.Pre",
  "NR.On",
  "NR.Post",
  "R.Pre",
  "R.On",
  "R.Post"
)

### 5. 定义panel
receptor_panel <- c(
  
  "CCR1","CCR2","CCR3","CCR4","CCR5",
  "CCR6","CCR7","CCR8","CCR9","CCR10",
  
  "CXCR1","CXCR2","CXCR3","CXCR4",
  "CXCR5","CXCR6",
  
  "XCR1",
  "CX3CR1",
  
  "ACKR1",
  "ACKR2",
  "ACKR3",
  "ACKR4",
  "CCRL2"
  
)
ligand_panel <- c(
  
  "CCL1","CCL2","CCL3","CCL4",
  "CCL5","CCL7","CCL8",
  "CCL11","CCL13","CCL14",
  "CCL15","CCL16","CCL17",
  "CCL18","CCL19","CCL20",
  "CCL21","CCL22","CCL23",
  "CCL24","CCL25","CCL26",
  "CCL27","CCL28",
  
  "CXCL1","CXCL2","CXCL3",
  "CXCL5","CXCL6","CXCL8",
  "CXCL9","CXCL10",
  "CXCL11","CXCL12",
  "CXCL13","CXCL14",
  "CXCL16","CXCL17",
  
  "CX3CL1",
  
  "XCL1",
  "XCL2"
  
)

### 6. 提取表达矩阵
expr <- GetAssayData(
  Tcell_seurat_obj,
  assay = "RNA",
  layer = "data"
)

### 7. 计算sample平均表达
calculate_sample_expression <- function(
    genes
){
  
  genes_exist <- intersect(
    genes,
    rownames(expr)
  )
  
  
  expr_use <- expr[
    genes_exist,
  ]
  
  
  expr_df <- as.data.frame(
    t(as.matrix(expr_use))
  )
  
  
  expr_df$cell_id <- rownames(expr_df)
  
  
  meta_small <- Tcell_seurat_obj@meta.data %>%
    select(
      cell_id,
      sample,
      patient,
      CD8_group,
      group_label
    )
  
  
  expr_df <- expr_df %>%
    left_join(
      meta_small,
      by="cell_id"
    )
  
  
  result <- expr_df %>%
    pivot_longer(
      cols=all_of(genes_exist),
      names_to="gene",
      values_to="expression"
    ) %>%
    group_by(
      sample,
      patient,
      CD8_group,
      group_label,
      gene
    ) %>%
    summarise(
      expression=mean(expression),
      .groups="drop"
    )
  
  
  # 补0 gene
  missing_genes <- setdiff(
    genes,
    unique(result$gene)
  )
  
  
  if(length(missing_genes)>0){
    
    zero_add <- expand_grid(
      sample=unique(result$sample),
      patient=unique(result$patient),
      CD8_group=unique(result$CD8_group),
      group_label=unique(result$group_label),
      gene=missing_genes
    )%>%
      mutate(expression=0)
    
    
    result <- bind_rows(
      result,
      zero_add
    )
    
  }
  
  
  result$group_label <- factor(
    result$group_label,
    levels=target_order
  )
  
  
  return(result)
  
}
receptor_data <- calculate_sample_expression(
  receptor_panel
)


ligand_data <- calculate_sample_expression(
  ligand_panel
)

### 8. 统计检验
my_comparisons <- list(
  c("NR.Pre","R.Pre"),
  c("NR.On","R.On"),
  c("NR.Post","R.Post"),
  
  c("R.Pre","R.On"),
  c("R.Pre","R.Post"),
  c("R.On","R.Post"),
  
  c("NR.Pre","NR.On"),
  c("NR.On","NR.Post"),
  c("NR.Pre","NR.Post")
)
stat_test <- function(data){
  
  data %>%
    group_by(
      CD8_group,
      gene
    )%>%
    wilcox_test(
      expression ~ group_label,
      comparisons=my_comparisons
    )%>%
    add_significance("p") 
  
}

### 9. 绘图函数（boxplot+patient线）
plot_gene_cluster <- function(
    data,
    gene_name,
    cluster_name
){
  
  plot_data <- data %>%
    filter(
      gene == gene_name,
      CD8_group == cluster_name
    )
  
  
  # 如果没有数据直接返回空图
  if(nrow(plot_data)==0){
    
    return(
      ggplot()+
        theme_void()+
        ggtitle(gene_name)
    )
  }
  
  
  # 统计
  stat_data <- plot_data %>%
    group_by(gene) %>%
    wilcox_test(
      expression ~ group_label,
      comparisons = my_comparisons
    )
  
  
  current_comparisons <-
    stat_data %>%
    filter(p < 0.05) %>%
    select(group1,group2) %>%
    purrr::transpose() %>%
    lapply(unlist)
  
  
  
  p <- ggplot(
    plot_data,
    aes(
      x=group_label,
      y=expression
    )
  )
  
  
  # 配对线
  
  p <- p +
    geom_line(
      aes(
        group=patient
      ),
      color="grey70",
      linewidth=0.4,
      alpha=0.5
    )
  
  
  # boxplot
  
  p <- p +
    geom_boxplot(
      aes(color=group_label),
      fill=NA,
      outlier.shape=NA,
      linewidth=0.8,
      width=0.5
    )
  
  
  # sample点
  
  p <- p +
    geom_point(
      aes(color=group_label),
      size=1.5,
      position=position_jitter(width=0.05)
    )
  
  
  p <- p+
    scale_color_manual(
      values=c(
        "NR.Pre"="#7AA6DCFF",
        "NR.On"="#0073C2FF",
        "NR.Post"="#003C67FF",
        "R.Pre"="#CD534CFF",
        "R.On"="#A73030FF",
        "R.Post"="#810D14FF"
      )
    )
  
  
  if(length(current_comparisons)>0){
    
    p <- p+
      stat_compare_means(
        comparisons=current_comparisons,
        method="wilcox.test",
        label="p.signif",
        step.increase=0.15
      )
    
  }
  
  
  p+
    theme_pubr()+
    labs(
      title=gene_name,
      x="",
      y="Mean normalized expression"
    )+
    theme(
      legend.position="none",
      axis.text.x=
        element_text(
          angle=45,
          hjust=1
        ),
      plot.title=
        element_text(
          hjust=0.5,
          size=14
        )
    )
  
}

### 10. 输出panel图
clusters <- c(
  "c01_CXCR4",
  "c02_CCL5",
  "c03_c05_Tex"
)
plots_c01 <- lapply(
  unique(receptor_data$gene),
  function(gene){
    
    plot_gene_cluster(
      receptor_data,
      gene,
      "c01_CXCR4"
    )
    
  }
)


pdf(
  "output/Receptor_panel_c01_CXCR4.pdf",
  width=18,
  height=length(plots_c01)*1.5
)

wrap_plots(
  plots_c01,
  ncol=5
)

dev.off()

plots_c02 <- lapply(
  unique(receptor_data$gene),
  function(gene){
    
    plot_gene_cluster(
      receptor_data,
      gene,
      "c02_CCL5"
    )
    
  }
)


pdf(
  "output/Receptor_panel_c02_CCL5.pdf",
  width=18,
  height=length(plots_c02)*1.5
)

wrap_plots(
  plots_c02,
  ncol=5
)

dev.off()

plots_c035 <- lapply(
  unique(receptor_data$gene),
  function(gene){
    
    plot_gene_cluster(
      receptor_data,
      gene,
      "c03_c05_Tex"
    )
    
  }
)


pdf(
  "output/Receptor_panel_c03_c05_Tex.pdf",
  width=18,
  height=length(plots_c035)*1.5
)

wrap_plots(
  plots_c035,
  ncol=5
)

dev.off()
