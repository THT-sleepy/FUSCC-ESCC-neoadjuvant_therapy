####
##这个脚本就是用于计算各亚群的Ro/Re的值
## 2026/2/5 THT
####

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

## loading pkgs
library(dplyr)
library(tidyr)
library(pheatmap)

## loading data
df_gex <- read.delim("input/df_1216.tsv")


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
  Re <- colSums(counts_matrix) / sum(counts_matrix)
  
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
                            tissue_col = "anatomic_site") # 改成你的组织列名

# 查看结果
print(ro_re_mat)

## 绘制CD8热图
data_toplot <- ro_re_mat[grep("CD8", rownames(ro_re_mat)), ]
desired_order <- c("blood", "tumor") 
existing_cols <- intersect(desired_order, colnames(data_toplot))
data_toplot_sorted <-data_toplot[, existing_cols]

pdf(file = "output/CD8T_tissuedistri.pdf",height = 6,width = 6)
pheatmap(data_toplot_sorted,
         cluster_rows = FALSE, 
         cluster_cols = FALSE, # 既然手动排序了，就不要自动聚类列
         display_numbers = FALSE, # 论文图通常不显示数字，太乱
         # 定义颜色范围：0(蓝) - 1(白) - 2+(红)
         color = colorRampPalette(c("white", "#D73027"))(100),
         breaks = seq(0, 3, length.out = 101), # 将颜色映射限制在 0 到 3 之间，超过 3 的都显示最红
         border_color = "black",
         cellwidth = 30, 
         cellheight = 15,
         main = "Tissue Distribution (Ro/Re)"
)
dev.off()


