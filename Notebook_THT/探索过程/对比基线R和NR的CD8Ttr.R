### 此脚本主要是对比基线R和NR的CD8T中肿瘤反应性T的差异
### 4/5/2026 THT

##目录
### 1-0 定义肿瘤反应性CD8 T细胞(Ttr)-还是严格模仿张泽民办法(这样Pre阶段的Expa才是有差异的)
### 2-1 基线两组Ttr浸润比例
### 3-1 基线两组的转录组差异-打分箱线图
### 3-2 基线两组的转录组差异-PCA分析
### 4-1 两组TCR组库的差异-克隆扩增程度 (Clonal Expansion) 与多样性
### 5-1 PDCD1的表达

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

### loading pkgs
library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(patchwork)
library(readr)
library(UCell)
library(stringr)
library(Startrac) 
library("tictoc")
library(data.table)
library(tibble)

### loading files
load("RData/subtype_col.rda")

######################### 1-0 定义肿瘤反应性CD8 T细胞 ##########################
#有三种定义Ttr的办法，看一下差异大不大-最终用的是法一

##法一，严格模仿张泽民办法。
"
(1) Extract potential Tex lineage clones based on the TCR sequence of Tex (c23) cells in the tumor tissue.
(2) Exclude clones with size<=3 or a mean CXCL13 expression level below 0.1.
(3) Retrieve all cells with the remained high-quality clonotypes from (2) across the tumor, adjacent normal tissue and periph-
  eral blood.
"
df_CXCL13 <- read.delim("input/CXCL13_expression_t_clusters.csv")
df_CXCL13$minor_celltype <- NULL
df_gex <- read.delim("input/df_CD8T_225.tsv")
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )

#### 按傅师兄的建议，看一下CD8+T CXCL13的表达分布-双峰的拐点是0.33
CXCL13_expr <- read.delim("input/CXCL13_expression_t_clusters.csv")
CXCL13_expr <- CXCL13_expr %>% 
  filter(str_detect(minor_celltype, "CD8")) %>%
  left_join(gex_tcr_combined[,c("cell_id","clone.id")])
expr_data <-CXCL13_expr$CXCL13_expression

# 1. 提取密度曲线的底层数据（使用 base R 的 density 函数，算法与 ggplot 相同）
dens <- density(expr_data)

# 2. 寻找第一个“谷底”（局部极小值）
# 数学原理：一阶导数（斜率）从负数（下降）变成正数（上升）的点就是谷底
# diff() 计算差值，sign() 提取符号（1 或 -1）
# 当 sign 从 -1 变成 1 时，差值为 2，说明找到了谷底
valleys <- which(diff(sign(diff(dens$y))) == 2) + 1

# 获取第一个谷底的 X 坐标
if (length(valleys) > 0) {
  cutoff_x <- dens$x[valleys[1]]
} else {
  # 防止你的数据是个完美的单峰（没有谷底），给一个后备方案
  cutoff_x <- mean(expr_data) 
  warning("没有找到明显的谷底，已使用均值作为替代。")
}

# 3. 绘制带有拐点标记的密度曲线
pdf("output/DensityPlot_CD8T_CXCL13expr.pdf",width = 4/2.54,height = 4/2.54)
ggplot(CXCL13_expr, aes(x = CXCL13_expression)) +
  geom_density(fill = "#56B4E9", alpha = 0.5, color = "black",linewidth = 0.2) +
  
  # --- 新增：添加垂直红色虚线标记拐点 ---
  geom_vline(xintercept = cutoff_x, color = "red", linetype = "dashed", size = 0.3) +
  
  # --- 新增：在图上添加文字标注这个数值 ---
  annotate("text", 
           x = cutoff_x + 0.2,               # 文字放在红线右侧一点点
           y = max(dens$y) * 0.8,            # 文字放在图的偏上方
           label = paste0("Cutoff: ", round(cutoff_x, 2)), 
           color = "red", fontface = "bold", hjust = 0,size=2) +
  
  theme_pubr() +
  theme(
    axis.text = element_text(size = 6, color = "black"),
    axis.title = element_text(size = 8),
    plot.title = element_text(size = 10, hjust = 0.5)
  ) +
  labs(
    title =  expression(underline("All CD8+T Cells")),
    x = "log1p(CXCL13 counts)",
    y = "Density"
  )
dev.off()

### get all Tex lineage cells
target_celltype <- c("CD8_c03_Tex_CXCL13","CD8_c04_Tex_GNLY","CD8_c05_Tex_IFNG")
tex_clone.ids <- df %>%
  filter(
    minor_celltype == target_celltype,
    !is.na(clone.id)
  ) %>%
  distinct(clone.id) %>%  
  pull(clone.id)    

# 验证：打印提取的克隆ID
cat("Tex关联的克隆数：", length(tex_clone.ids), "\n") #2958个clone,25592个细胞
tex_clone_all_cells <- df %>%
  filter(clone.id %in% tex_clone.ids) 

### filter clone_size and CXCL13 expression and anatomic_site
# 核心筛选逻辑：克隆大小>3 且 CXCL13均值>0.1 且位于肿瘤及其
tex_clone_final_cells_tumor <- tex_clone_all_cells %>%
  left_join(df_CXCL13, by = c("cell_id")) %>%
  group_by(clone.id) %>%
  mutate(
    CXCL13_clone_mean_expr_tumor =
          mean(CXCL13_expression[anatomic_site == "tumor"], na.rm = TRUE),
    
    tumor_clone_size = sum(anatomic_site == "tumor", na.rm = TRUE) 
  ) %>%
  ungroup() %>%
  # 将原来的 clone_size > 3 替换为 tumor_clone_size >= 3
  filter(tumor_clone_size > 3,CXCL13_clone_mean_expr_tumor > 0.33, anatomic_site == "tumor",minor_celltype!="c14_Tprf_MKI67")
#cat(length(unique(tex_clone_final_cells_tumor$clone.id)), "\n") #453个clone,8882个细胞

write.csv(tex_clone_final_cells_tumor,"output/Ttr_cells.csv")
df_tTtr <- tex_clone_final_cells_tumor %>%
  mutate(Ttr=TRUE) %>%
  dplyr::select(cell_id,Ttr)
write.csv(df_tTtr,"output/Ttr_cellids.csv")

filtered_data <- tex_clone_final_cells_tumor %>%
  # 1. 按克隆和治疗阶段分组，计算每个组合的细胞总数 (n)
  group_by(clone.id, treatment_stage) %>%
  mutate(cell_count = n()) %>%
  
  # 2. 改变分组层级，仅按克隆分组
  group_by(clone.id) %>%
  
  # 3. 筛选条件：该克隆下，只要有任意一个治疗阶段的细胞数 >= 3，就保留该克隆的所有行
  filter(any(cell_count >= 3)) %>%
  
  # 4. 解除分组并移除辅助计算的列，保持数据框原样
  ungroup() %>%
  select(-cell_count)
### 这里面绝大多数克隆(10225)也是满足存在任一stage n>=3的
df_method1 <- tex_clone_final_cells_tumor


## 法二，张泽民办法但不需要是Tex相关的clone
df_CXCL13 <- read.delim("input/CXCL13_expression_t_clusters.csv")
df_CXCL13$minor_celltype <- NULL
df_gex <- read.delim("input/df_CD8T_225.tsv")
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )
CXCL13_Ttr <- df %>%
  filter(!is.na(clone.id)) %>%
  group_by(clone.id) %>%
  mutate(
    clone_size_tumor = sum(anatomic_site == "tumor"),
    clone_size_blood = sum(anatomic_site == "blood")
  ) %>%
  ungroup() %>%
  left_join(df_CXCL13, by = "cell_id") %>%
  group_by(clone.id) %>%
  mutate(
    CXCL13_clone_mean_expr_tumor =
      mean(CXCL13_expression[anatomic_site == "tumor"], na.rm = TRUE),
    CXCL13_clone_mean_expr_blood =
      mean(CXCL13_expression[anatomic_site == "blood"], na.rm = TRUE)
  ) %>%
  ungroup() %>%
  filter(
    clone_size_tumor > 3,
    CXCL13_clone_mean_expr_tumor > 0.1,
    anatomic_site == "tumor"
  )
cat(length(unique(CXCL13_Ttr$clone.id)), "\n") #683个克隆,11286个细胞
df_method2 <- CXCL13_Ttr
setdiff(df_method1$cell_id,df_method2$cell_id)

## 法三，仅限定扩增
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df_gex <- read.delim("input/df_CD8T_225.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )
# Method 3 (Simplified): 仅根据肿瘤内各阶段克隆大小进行筛选
df_method3_simple <- df %>%
  # 1. 剔除没有克隆信息的细胞
  filter(!is.na(clone.id)) %>%
  
  # 2. 计算每个克隆在每个治疗阶段于肿瘤内的细胞数
  group_by(clone.id, treatment_stage) %>%
  mutate(stage_tumor_size = sum(anatomic_site == "tumor", na.rm = TRUE)) %>%
  
  # 3. 回到克隆层面，标记“任一阶段肿瘤细胞数 > 3”的克隆
  group_by(clone.id) %>%
  mutate(is_expanded_in_tumor = any(stage_tumor_size > 3)) %>% 
  ungroup() %>%
  
  # 4. 最终过滤：只保留达标克隆中的肿瘤细胞
  filter(
    is_expanded_in_tumor == TRUE, 
    anatomic_site == "tumor"
  )

# 统计筛选结果
cat("筛选后的克隆总数：", length(unique(df_method3_simple$clone.id)), "\n") #1436
cat("筛选后的细胞总数：", nrow(df_method3_simple), "\n") #19276

#### 定义的UMAP图
df_gex <- read.delim("input/df_CD8T_225.tsv")
df_gex <- df_gex %>%
  dplyr::select(-minor_umap1,-minor_umap2) %>%
  mutate(minor_umap1=umap1,minor_umap2=umap2)
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype,minor_umap1,minor_umap2), # 只取这两列参与更新
    by = "cell_id"
  )
df_tTtr <- read.csv("output/Ttr_cells.csv")
df_tTtr <- df_tTtr %>%
  mutate(Ttr=TRUE) %>%
  dplyr::select(cell_id,Ttr)
##1 all tumor clonal CD8T cells
cd8_clts <- c(
  'CD8_c01_Tem/Teff_CXCR4',
  'CD8_c02_Tem/Teff_CCL5',
  'CD8_c03_Tex_CXCL13',
  'CD8_c04_Tex_GNLY',
  'CD8_c05_Tex_IFNG',
  'CD8_c06_T_IL7R',
  'CD8_c07_Temra_FGFBP2')
plot_data <- df %>%
  filter(anatomic_site=="tumor",minor_celltype %in% cd8_clts,!is.na(clone.id)) %>%
  left_join(df_tTtr,by=c("cell_id")) %>%
  mutate(Ttr_like=ifelse(!is.na(Ttr),TRUE,FALSE))
pdf("output/UMAP_Clonal_CD8T_intumor.pdf",width = 2/2.54,height = 2/2.54)
ggplot(plot_data, aes(x=minor_umap1, y=minor_umap2, colour = minor_celltype)) + 
  geom_point(size=0.1, shape=16, stroke=0) + 
  # theme_dr() + # 注释掉或删除这行，因为它会强制添加坐标轴箭头
  scale_color_manual(values = subtype_col, name='') + 
  labs(x=NULL, y=NULL, title=NULL) + # 将 x 和 y 设为 NULL
  theme_void() + # 使用 theme_void() 作为一个干净的底板，它会默认清除所有坐标轴和背景
  theme(
    plot.title = element_text(size = 6, hjust = 0.5),
    # theme_void 已经去掉了 axis.* 和 panel.grid，这里不需要再重复写 element_blank()
    legend.key.size = unit(1.4,'line'),
    legend.text = element_text(size = 13),
    legend.title = element_text(size = 15, face = 'bold'),
    legend.position = 'none'
  ) +
  guides(colour = guide_legend(override.aes = list(size=5, alpha = 1), nrow = 2))
dev.off()

pdf("output/UMAP_Ttr_intumor.pdf", width = 2/2.54, height = 2/2.54)

plot_data %>%
  # 关键步骤：按照 Ttr_like 排序。
  # 逻辑值排序时 FALSE < TRUE，所以 TRUE 会被排在最后，后画出来的点在最上层
  arrange(Ttr_like) %>% 
  ggplot(aes(x = minor_umap1, y = minor_umap2, colour = Ttr_like)) + 
  geom_point(size = 0.1, shape = 16, stroke = 0) + 
  scale_color_manual(values = c("TRUE" = "#0073C2FF", "FALSE" = "#C8C9C5"), name = '') + 
  labs(x = NULL, y = NULL, title = NULL) + 
  theme_void() + 
  theme(
    plot.title = element_text(size = 18, hjust = 0.5),
    legend.key.size = unit(1.4, 'line'),
    legend.text = element_text(size = 13),
    legend.title = element_text(size = 15, face = 'bold'),
    legend.position = 'none'
  ) +
  guides(colour = guide_legend(override.aes = list(size = 5, alpha = 1), nrow = 2))

dev.off()

pdf("output/UMAP_NonTtr_intumor.pdf",width = 2/2.54,height = 2/2.54)
plot_data %>%
  arrange(desc(Ttr_like)) %>% 
  ggplot(aes(x=minor_umap1, y=minor_umap2, colour = Ttr_like)) + 
  geom_point(size=0.1, shape=16, stroke=0) + 
  scale_color_manual(values = c("TRUE"="#C8C9C5","FALSE"="#EFC000FF"), name='') + 
  labs(x=NULL, y=NULL, title=NULL) + # 将 x 和 y 设为 NULL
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

### 定义的DEG图
df_gex <- read.delim("input/df_CD8T_225.tsv")
df_gex <- df_gex %>%
  dplyr::select(-minor_umap1,-minor_umap2) %>%
  mutate(minor_umap1=umap1,minor_umap2=umap2)
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype,minor_umap1,minor_umap2), # 只取这两列参与更新
    by = "cell_id"
  )

Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds")
print(Tcell_seurat_obj)

##先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

tTtr_cellids=read.csv("output/Ttr_cellids.csv") #tTtr的细胞id
df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
wlh_long <- wlh_db %>%
  pivot_longer(everything(), names_to = "WLH__CD8T_anno", values_to = "gene") %>%
  filter(!is.na(gene)) %>%  # 去除空值
  distinct(gene, .keep_all = TRUE)
cd8_clts <- c(
  'CD8_c01_Tem/Teff_CXCR4',
  'CD8_c02_Tem/Teff_CCL5',
  'CD8_c03_Tex_CXCL13',
  'CD8_c04_Tex_GNLY',
  'CD8_c05_Tex_IFNG',
  'CD8_c06_T_IL7R',
  'CD8_c07_Temra_FGFBP2')

meta_data <- Tcell_seurat_obj@meta.data

cond <- (!is.na(df$clone.id)) & (df$minor_celltype %in% cd8_clts) & (df$anatomic_site=="tumor")

target_cells <- as.character(df$cell_id[cond])
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  cells = target_cells,
)

sub_seurat$Compare_Group <- ifelse(colnames(sub_seurat) %in% tTtr_cellids$cell_id, "tTtr", "Non-tTtr")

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
  ident.1 = "tTtr",  
  ident.2 = "Non-tTtr",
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
  mutate(Group = ifelse(avg_log2FC > 0, "tTtr clonal cells", "Non-tTtr clonal cells")) %>%
  
  # 4. 锁定 X 轴顺序
  # 这一步非常关键，否则 ggplot 会按字母顺序瞎排
  mutate(rowname = factor(rowname, levels = rowname))
x_axis_colors <- ifelse(
  !is.na(plot_data$WLH__CD8T_anno) , 
  "red",    # 满足条件（有 label）的颜色
  "black"   # 不满足条件的颜色
)
plot_data$Group <- factor(plot_data$Group,levels = c("tTtr clonal cells","Non-tTtr clonal cells"))
pdf("output/DEGbarplot_TtrvsNonTtr.pdf",width = 8/2.54,height = 4/2.54)
ggplot(plot_data, aes(x = rowname, y = avg_log2FC, fill = Group)) +
  # 绘制柱子，width 控制柱子宽度
  geom_col(width = 0.8) +
  
  # 自定义颜色 (参考图中的蓝/黄配色)
  scale_fill_manual(values = c("tTtr clonal cells" = "#0073C2FF", "Non-tTtr clonal cells" = "#EFC000FF")) +
  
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
      size = 5, 
      color = x_axis_colors
    ),
    axis.text.y = element_text(size = 5, color = "black"),
    axis.title.y = element_text(size = 6, color = "black"),
    # 标题居中
    plot.title = element_text(hjust = 0.5, size = 8),
    
    # 图例设置
    legend.title = element_blank(), # 去掉图例标题
    legend.position = c(0.8, 0.8),  # 图例放图内部右上角 (根据需要调整坐标 0-1)
    legend.text = element_text(size = 5),
    legend.key.size = unit(0.3, "cm"),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
    
  ) +
  
  # 确保 Y 轴 0 线对齐
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5)
dev.off()

######################## 2-1 基线两组Ttr浸润比例 ###############################
m1_cells <- df_method1 %>% 
  select(cell_id, patient, treatment_stage) %>% 
  mutate(method = "Method_1")

# --- 2. 整合响应信息 (R/NR) ---
df_gex <- read.delim("input/df_CD8T_225.tsv")
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), 
    by = "cell_id"
  )

patient_meta <- df %>%
  filter(!is.na(response_mpr)) %>%
  distinct(patient, response_mpr) %>%
  mutate(response_status = ifelse(response_mpr == 1, "R", "NR"))

# --- 3. 计算动态分母 (按病人 + 阶段计算 CD45+ 总数) ---
# 分母定义：肿瘤内 B, Myeloid, T&ILC 细胞的总和
total_immune_denom <- df %>%
  filter(major_celltype %in% c("B cell","Myeloid cell","T&ILC cell"),
         anatomic_site == "tumor",
         !is.na(response_mpr),
         treatment_stage %in% c("pre", "on", "post")) %>%
  group_by(patient, treatment_stage) %>%
  summarise(total_n = n(), .groups = "drop")

# --- 4. 汇总数据并创建 6 个组合分组 ---
plot_input <- m1_cells %>%
  left_join(patient_meta, by = "patient") %>%
  filter(!is.na(response_status), 
         treatment_stage %in% c("pre", "on", "post")) %>%
  # 统计每个病人每个阶段的 Method1 细胞数
  group_by(patient, response_status, treatment_stage) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  # 合并对应阶段的 CD45+ 分母
  left_join(total_immune_denom, by = c("patient", "treatment_stage")) %>%
  # 排除分母缺失的样本
  filter(!is.na(total_n)) %>%
  # 计算频率 (%)
  mutate(freq = (n1 / total_n) * 100) %>%
  # 创建组合标签：R.Pre, R.On, R.Post, NR.Pre, NR.On, NR.Post
  mutate(group_combined = paste(response_status, tools::toTitleCase(treatment_stage), sep = "."),
         group_combined = factor(group_combined, 
                                 levels = c("NR.Pre", "NR.On", "NR.Post",
                                   "R.Pre", "R.On", "R.Post"
                                            )))

my_comparisons <- list(
  c("NR.Pre", "R.Pre"), c("NR.On", "R.On"), c("NR.Post", "R.Post"),
  c("R.Pre","R.On"), c("R.Pre","R.Post"), c("R.On","R.Post"),
  c("NR.Pre","NR.On"), c("NR.On","NR.Post"), c("NR.Pre","NR.Post")
)
stat_result <- plot_input %>%
  wilcox_test(freq ~ group_combined, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj")
current_comparisons <- stat_result %>%
  filter(p < 0.2) %>%
  select(group1, group2) %>%
  purrr::transpose() %>%
  lapply(unlist)



# --- 6. 绘图 ---
pdf("output/Boxplot_tTtr_freq.pdf",width = 6/2.54,height = 4/2.54)
p <- ggplot(plot_input, aes(x = group_combined, y = freq, color = group_combined)) +
  geom_boxplot(outlier.color = NA, alpha = 0.3, lwd = .3, width = 0.5) +
  geom_point(aes(color = group_combined), size=.5, 
             position = position_jitter(width = 0.2), alpha = 0.8) +
  # 颜色方案
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  ))+
  theme_pubr() +
  labs(
    x = NULL,
    y = "Frequency (% of CD45+)",
    title = expression(underline("In-tumor Ttr Cells"))
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 5),
    axis.text.y = element_text(size = 5),
    axis.title.y = element_text(size = 5),
    plot.title = element_text(hjust = 0.5, size = 8),
    legend.position = "none"
  )
if (length(current_comparisons) > 0) {
  p <- p + stat_compare_means(
    comparisons = current_comparisons,
    method = "wilcox.test",
    label = "p.format",
    step.increase = 0.15,
    size=1.5
  )+scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))}
print(p)
dev.off()

### 看下CXCL13+ Cell占expanded t比例
df_CXCL13 <- read.delim("input/CXCL13_expression_t_clusters.csv")
df_CXCL13$minor_celltype <- NULL
df_gex <- read.delim("input/df_CD8T_225.tsv")
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df <- df %>%
  rows_update(
    df_gex %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )

CXCL13_expr_cells <- df %>%
  left_join(df_CXCL13,by="cell_id") %>%
  filter(CXCL13_expression>0.33,str_detect(minor_celltype,"CD8"),!is.na(clone.id),anatomic_site=="tumor")
expanded_t <- df %>%
  # 1. 剔除没有克隆信息的细胞
  filter(!is.na(clone.id)) %>%
  
  # 2. 计算每个克隆在每个治疗阶段于肿瘤内的细胞数
  group_by(clone.id, treatment_stage) %>%
  mutate(stage_tumor_size = sum(anatomic_site == "tumor", na.rm = TRUE)) %>%
  
  # 3. 回到克隆层面，标记“任一阶段肿瘤细胞数 > 3”的克隆
  group_by(clone.id) %>%
  mutate(is_expanded_in_tumor = any(stage_tumor_size > 3)) %>% 
  ungroup() %>%
  
  # 4. 最终过滤：只保留达标克隆中的肿瘤细胞
  filter(
    is_expanded_in_tumor == TRUE, 
    anatomic_site == "tumor"
  )
##R
Number_R_Pre_CXCL13_POS <- nrow(CXCL13_expr_cells[CXCL13_expr_cells$response_mpr==1 & CXCL13_expr_cells$treatment_stage=="pre",])
Number_R_On_CXCL13_POS <- nrow(CXCL13_expr_cells[CXCL13_expr_cells$response_mpr==1 & CXCL13_expr_cells$treatment_stage=="on",])
Number_R_Post_CXCL13_POS <- nrow(CXCL13_expr_cells[CXCL13_expr_cells$response_mpr==1 & CXCL13_expr_cells$treatment_stage=="post",])
Number_R_Pre_expandedT <- nrow(expanded_t[expanded_t$treatment_stage=="pre",]) 
Number_R_On_expandedT <- nrow(expanded_t[expanded_t$treatment_stage=="on",]) 
Number_R_Post_expandedT <- nrow(expanded_t[expanded_t$treatment_stage=="post",]) 
##Pre R CXCL13占扩增T的比例
Number_R_Pre_CXCL13_POS/Number_R_Pre_expandedT #0.25
##On R CXCL13占扩增T的比例
Number_R_On_CXCL13_POS/Number_R_On_expandedT #0.17
##Post R CXCL13占扩增T的比例
Number_R_Post_CXCL13_POS/Number_R_Post_expandedT #0.08

##NR
Number_NR_Pre_CXCL13_POS <- nrow(CXCL13_expr_cells[CXCL13_expr_cells$response_mpr==0 & CXCL13_expr_cells$treatment_stage=="pre",])
Number_NR_On_CXCL13_POS <- nrow(CXCL13_expr_cells[CXCL13_expr_cells$response_mpr==0 & CXCL13_expr_cells$treatment_stage=="on",])
Number_NR_Post_CXCL13_POS <- nrow(CXCL13_expr_cells[CXCL13_expr_cells$response_mpr==0 & CXCL13_expr_cells$treatment_stage=="post",])
Number_NR_Pre_expandedT <- nrow(expanded_t[expanded_t$treatment_stage=="pre",]) 
Number_NR_On_expandedT <- nrow(expanded_t[expanded_t$treatment_stage=="on",]) 
Number_NR_Post_expandedT <- nrow(expanded_t[expanded_t$treatment_stage=="post",]) 
##Pre NR CXCL13占扩增T的比例
Number_NR_Pre_CXCL13_POS/Number_NR_Pre_expandedT #0.22
##On NR CXCL13占扩增T的比例
Number_NR_On_CXCL13_POS/Number_NR_On_expandedT #0.19
##Post NR CXCL13占扩增T的比例
Number_NR_Post_CXCL13_POS/Number_NR_Post_expandedT #0.28


#################### 3-1 基线两组的转录组差异-打分箱线图 #######################
## 从第一步得到定义的T细胞集合
m1_cells <- df_method1 %>% 
  select(cell_id, patient) %>% 
  mutate(method = "Method_1")


##loading data 
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
geneset_df <- wlh_db %>%
  pivot_longer(everything(), names_to = "geneset", values_to = "gene") %>%
  filter(!is.na(gene))
gene_list <- split(geneset_df[[2]], geneset_df[[1]])

Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds") #实际上是CD8T
#先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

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
                   "TCR Signaling_UCell")

Tcell_seurat_obj$patient_id <- sub(".*_", "",Tcell_seurat_obj$sample)
## 有几个patient_id不对，要修正下
replacements <- c(
  '2284071' = '2284017',
  '2306458' = '2306548',
  '2282682' = '2286282'
)
Tcell_seurat_obj$patient_id<- ifelse(Tcell_seurat_obj$patient_id %in% names(replacements), replacements[Tcell_seurat_obj$patient_id], Tcell_seurat_obj$patient_id)
df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
# A. 添加 MPR 信息
Tcell_seurat_obj$MPR <- df_clin$MPR[match(Tcell_seurat_obj$patient_id, df_clin$patient_id)]

data1 <- Tcell_seurat_obj@meta.data %>%
  # --- 核心修改：将行名转为列，并筛选存在于 method1 中的细胞 ---
  mutate(cell_id_attr = rownames(.)) %>% 
  filter(cell_id_attr %in% m1_cells$cell_id) %>% 
  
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
  filter(!is.na(MPR)) %>%
  mutate(Response = ifelse(MPR == 1, "R", "NR")) %>%
  mutate(group = paste(Response, Stage, sep = ".")) %>%
  filter(Tissue == "Tumor") %>%
  
  # --- 后续逻辑保持不变 ---
  dplyr::select(sample,group,Stage,Response, all_of(score_columns)) %>%
  pivot_longer(
    cols = all_of(score_columns), 
    names_to = "Score_Type", 
    values_to = "Score_Value"
  ) %>%
  mutate(Score_Type = str_remove(Score_Type, "_UCell")) 

## 看一下所有的基因集
### 气泡图
stats_df <- data1 %>%
  group_by(Score_Type, Stage) %>%
  summarise(
    p_val = wilcox.test(Score_Value ~ Response)$p.value,
    mean_R = mean(Score_Value[Response == "R"], na.rm = TRUE),
    mean_NR = mean(Score_Value[Response == "NR"], na.rm = TRUE),
    log2FC = log2((mean_R + 1e-6) / (mean_NR + 1e-6)),
    .groups = 'drop'
  ) %>%
  mutate(
    # 建立二分类方向变量
    Direction = ifelse(log2FC > 0, "Up", "Down"),
    abs_log2FC = abs(log2FC)
  ) %>%
  # 筛选：显著性 < 0.05 且 排除特定通路
  filter(Score_Type != "Stess response", p_val < 0.05)

stats_df <- stats_df %>%
  mutate(Score_Type = gsub("Activation:Effector function", "Activation/Effector function", Score_Type))

# --- 2. 设置 Stage 因子顺序 ---
stats_df$Stage <- factor(stats_df$Stage, levels = c("Pre", "On", "Post"))
stats_df$Direction <- factor(stats_df$Direction, levels = c("Up", "Down"))

# --- 3. 设置 Score_Type 因子顺序（注意这里已经改为斜杠） ---
stats_df$Score_Type <- factor(stats_df$Score_Type, levels = 
                                rev(c("Naive", "Activation/Effector function", "Exhaustion", # 修改点
                                      "TCR Signaling", "Cytotoxicity", "Cytokine/Cytokine receptor",
                                      "Chemokine/Chemokine receptor", "Senescence", "Anergy",
                                      "NFKB Signaling", "MAPK Signaling", "Adhesion", 
                                      "IFN Response", 
                                      "Oxidative phosphorylation", "Glycolysis", "Fatty acid metabolism", 
                                      "Anti-apoptosis", "Pro-apoptosis"
                                )))

# --- 4. 绘图 ---
pdf("output/bubbleplot_tTtr基因集.pdf", width = 6/2.54, height = 8/2.54)

ggplot(stats_df, aes(x = Stage, y = Score_Type)) +
  geom_point(aes(size = abs_log2FC, color = Direction)) +
  
  scale_size_continuous(range = c(1, 3), name = "abs(log2FC)") +
  scale_color_manual(
    values = c("Up" = "#CD534CFF", "Down" = "#003C67FF"), 
    name = "Change\n(R vs NR)"
  ) +
  
  theme_bw() +
  labs(title = "", x = "", y = "") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
    axis.text.y = element_text(size = 5, face = "bold"),
    panel.grid.major = element_line(color = "gray90", linetype = "dashed"),
    
    legend.position   = "right",
    legend.box        = "vertical",
    legend.margin     = margin(l = -4),
    legend.box.margin = margin(0, 0, 0, -4),
    legend.spacing.y  = unit(0.1, 'cm'),
    
    legend.key.size   = unit(0.4, 'lines'),
    legend.text       = element_text(size = 5),
    legend.title      = element_text(size = 6, hjust = 0.5)
  ) +
  guides(
    color = guide_legend(ncol = 1, title.hjust = 0.5),
    size = guide_legend(ncol = 1, title.hjust = 0.5)
  )

dev.off()



### 3-2 基线两组的转录组差异-PCA分析
data <- read.csv("output/Ttr_Pre_Baseline_PCA_results.csv")

### by response
filename="output/PCA_Ttr_Baseline_byResponse.pdf"
pdf(file = filename,width = 6/2.54,height = 6/2.54,onefile = F)
# 确保 response 是因子 (CR 在前，NCR 在后)
data$Response <- factor(data$response, levels = c("R", "NR","Unknown"))
# 绘图
pc1_var <- sprintf("%.1f%%", data$PC1_var_ratio[1] * 100)
pc2_var <- sprintf("%.1f%%", data$PC2_var_ratio[1] * 100)

# 2. 绘图代码
p <- ggplot(data, aes(x = PC1, y = PC2, fill = Response)) +
  
  # 画点
  geom_point(size = 3, shape=21, color="black") +
  
  theme_pubr() +
  
  # B. 细节修饰 (保持不变)
  theme(
    axis.text.x      = element_text(size = 8),
    axis.text.y      = element_text(size = 8),
    axis.title       = element_text(size = 8),
    plot.title       = element_text(hjust = 0.5, size = 10),
    legend.key.size  = unit(0.7, 'line'),
    legend.text      = element_text(size = 6),
    legend.title     = element_text(size = 8),
    legend.position  = c(0.8, 0.8)
  ) +
  
  # C. 【关键】使用 ggsci 自动配色
  scale_fill_jco() +
  scale_color_jco() +
  
  # 6. 标题和轴标签 (使用 paste0 动态拼接方差贡献率)
  labs(
    title = "Transcriptional Programs \n(Baseline tTtr Cells)",
    x = paste0("PC1 (", pc1_var, ")"), 
    y = paste0("PC2 (", pc2_var, ")"),
    fill = "Response",  # 这里最好写 fill，因为你的 geom_point 映射的是 fill
    color = "Response"
  ) +
  
  guides(fill = guide_legend(override.aes = list(size = 1.5)))
print(p)
dev.off()


### 4-1 两组TCR组库的差异-克隆扩增程度 (Clonal Expansion) 与多样性
m1_cells <- df_method1 %>% 
  filter(treatment_stage == "pre") %>%
  select(cell_id, patient) %>% 
  mutate(method = "Method_1")

##loading files
gex_tcr_combined <- read.delim("input/gex_tcr_combined_1216.tsv")

## 克隆扩增程度+proliferation
############################Pre R#################################
## 克隆扩增程度
##Expansion Index = 发生扩增的细胞总数/样本中所有获得TCR序列的细胞总数
in.dat <- gex_tcr_combined %>%
  filter(!is.na(response_mpr),cell_id %in% m1_cells$cell_id) %>%
  filter(anatomic_site=="tumor",treatment_stage=="pre") %>%
  mutate(group=ifelse(response_mpr==1,"R.Pre","NR.Pre")) %>%
  filter(!is.na(clone.id)) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=group) %>%
  dplyr::select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
PreR <- out@cluster.data[-c(1,2),] %>%
  mutate(patient=aid) %>%
  mutate(group=majorCluster) %>%
  select(group,patient,expa,gini,NCells)
pdf(file = "output/Boxplot_Ttr_Baseline_Expa.pdf",width = 4/2.54,height = 4/2.54)
my_comparisons <- list(c("NR.Pre","R.Pre"))
PreR %>% ggplot(aes(x = group, y = expa)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = .5, width=.5, fill=NA) +
  geom_point(aes(color=group), size=.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr()+
  
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", 
                     label = "p.format",
                     size=2,
                     vjust = -0.5,
                     label.y = 0.6,
  ) + # 显示数值，如 p = 0.032
  
  # 5. 美化主题
  theme_pubr() + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35)))+
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) + # 自定义颜色
  labs(x = NULL, y = "STARTRAC-Expa", title = expression(underline("In-tumor Ttr"))) +
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=6), 
        axis.text.y = element_text(size=6),
        axis.title = element_text(size = 6),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 8),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        plot.margin = margin(t=30, l=10)
  )
dev.off()

## proliferation
## proliferation=Frequency of proliferative cells
## 增殖细胞的定义参考的是Zhang et al,Nature,2018,https://doi.org/10.1038/s41586-018-0694-x
# 1. 定义文献中提供的增殖基因集 
prolif_genes <- c("ZWINT", "E2F1", "FEN1", "FOXM1", "H2AFZ", "HMGB2", 
                  "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MKI67", 
                  "MYBL2", "PCNA", "PLK1", "CCND1", "AURKA", "BUB1", 
                  "TOP2A", "TYMS", "DEK", "CCNB1", "CCNE1")

# 2. 检查哪些基因存在于你的 Seurat 对象中，防止报错
Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds") #实际上是CD8T
#先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

genes_in_data <- intersect(prolif_genes, rownames(Tcell_seurat_obj))
cat("Found", length(genes_in_data), "out of", length(prolif_genes), "proliferation genes in your dataset.\n")

# 3. 提取这些基因的表达矩阵 (使用 normalized 的 data 层)
# 注意：Seurat v5 使用 layer="data"，v4 使用 slot="data"
expr_mat <- GetAssayData(Tcell_seurat_obj, assay = "RNA", layer = "data")[genes_in_data, ]

# 4. 计算平均表达量作为 Proliferation Score
prolif_score <- colMeans(expr_mat)

# 5. 将得分加入到 Seurat 对象的 metadata 中
Tcell_seurat_obj$Proliferation_Score <- prolif_score

# 6. 使用 extremevalues 包的 getOutliersI 函数进行异常值检测
# FLim = c(0.1, 0.9) 完美对应文献中 "using cells with proliferation scores between 10% and 90% quantiles"
outlier_res <- getOutliersI(Tcell_seurat_obj$Proliferation_Score, 
                            distribution = "normal", 
                            FLim = c(0.1, 0.9))

# 获取算出的右侧（上限）阈值
prolif_threshold <- outlier_res$limit[2]
cat("Calculated Proliferation Threshold is:", prolif_threshold, "\n")

# 7. 根据阈值进行分类：大于阈值的为增殖细胞，否则为非增殖细胞
Tcell_seurat_obj$is_proliferative <- ifelse(Tcell_seurat_obj$Proliferation_Score > prolif_threshold, 
                                            "Proliferating", 
                                            "Non-proliferating")

meta_to_add <- Tcell_seurat_obj@meta.data %>%
  tibble::rownames_to_column("cell_id") %>%
  dplyr::select(cell_id, Proliferation_Score, is_proliferative)
gex_tcr_combined <- gex_tcr_combined %>%
  left_join(meta_to_add, by = "cell_id")
sample_level_data <- gex_tcr_combined %>%
  filter(cell_id %in% m1_cells$cell_id,
         !is.na(response_mpr)) %>%
  # 按照样本 ID 分组，同时保留 response_mpr 信息
  group_by(sample, response_mpr) %>% 
  summarise(
    mean_prolif = mean(Proliferation_Score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  # 创建绘图的分组标签
  mutate(group = ifelse(response_mpr == 1, "R.Pre", "NR.Pre"))

# 2. 定义比较组
my_comparisons <- list(c("NR.Pre", "R.Pre"))
pdf(file = "output/Boxplot_Ttr_Baseline_Proliferation.pdf",width = 4/2.54,height = 4/2.54)
sample_level_data %>%
  ggplot(aes(x = group, y = mean_prolif)) +
  # 箱线图
  geom_boxplot(aes(color = group), outlier.color = NA, lwd = .6, width = .4, fill = NA) +
  # 散点：现在的每个点代表一个病人（样本）
  geom_point(aes(color = group), size = .5,stroke=1,
             position = position_jitter(width = .1)) +
  # 统计检验
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", 
                     label = "p.format",
                     size=2,
                     vjust = -0.5,
                     label.y = max(sample_level_data$mean_prolif) * 1.1) + # 动态设置高度
  theme_pubr() + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  scale_color_manual(values = c("NR.Pre" = "#7AA6DCFF", "R.Pre" = "#CD534CFF")) + 
  labs(x = NULL, 
       y = "Average Proliferation Score", 
       title = expression(underline("In-tumor Ttr"))) +
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=6), 
        axis.text.y = element_text(size=6),
        axis.title = element_text(size = 6),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 8),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        plot.margin = margin(t=30, l=10)
  )
dev.off()

## Gini系数
##基尼系数就是贫富差距那个概念，越接近1越不均衡
in.dat <- gex_tcr_combined %>%
  filter(!is.na(response_mpr),cell_id %in% m1_cells$cell_id) %>%
  mutate(group=ifelse(response_mpr==1,"R.Pre","NR.Pre")) %>%
  filter(anatomic_site=="tumor",treatment_stage=="pre") %>%
  filter(!is.na(clone.id)) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=group) %>%
  dplyr::select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
PreR <- out@cluster.data[-c(1,2),] %>%
  mutate(patient=aid) %>%
  mutate(group=majorCluster) %>%
  select(group,patient,expa,gini,NCells)
pdf(file = "output/Boxplot_Ttr_Baseline_Gini.pdf",width = 4/2.54,height = 4/2.54)
PreR %>% ggplot(aes(x = group, y = gini)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = .5, width=.5, fill=NA) +
  geom_point(aes(color=group), size=.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr()+
  
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", 
                     label = "p.format",
                     size=2,
                     vjust = -0.5,
                     label.y = 0.7,
  ) + # 显示数值，如 p = 0.032
  
  # 5. 美化主题
  theme_pubr() + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35)))+
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) + # 自定义颜色
  labs(x = NULL, y = "STARTRAC-Gini", title = expression(underline("In-tumor Ttr"))) +
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=6), 
        axis.text.y = element_text(size=6),
        axis.title = element_text(size = 6),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 8),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        plot.margin = margin(t=30, l=10)
  )
dev.off()





