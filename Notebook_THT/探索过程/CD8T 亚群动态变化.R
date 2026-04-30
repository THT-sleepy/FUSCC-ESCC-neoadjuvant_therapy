###目录
##1 动态变化的面积图
##2 动态变化的UMAP图和密度图



# loading pkgs
library(dplyr)
library(ggplot2)
library(ggpubr)
library(patchwork)

#load data
df_gex = read.delim('input/df_1216.tsv',header = T) #gex+clin data
df_gex$minor_celltype <- ifelse(df_gex$minor_celltype=="c10_CD8_Teff_GZMK","c10_CD8_Tem/Teff_GZMK",df_gex$minor_celltype)
cd8_clts <- c(
  "c13_CD8_IL7R",
  "c12_CD8_Temra_FGFBP2",
  "c08_CD8_Tem/Teff_HSPA1B",
  "c09_CD8_Tem/Teff_GNLY",
  "c10_CD8_Tem/Teff_GZMK",      
  "c07_CD8_Tem/Teff_TNFSF9",
  "c11_CD8_Tex_CXCL13"
)


##############################1 动态变化的面积图################################
plot_data <- df_gex %>%
  filter(minor_celltype %in% cd8_clts) %>%
  mutate(
    Stage = str_to_title(treatment_stage),
    Stage = factor(Stage, levels = c("Pre", "On", "Post"))) %>%
  mutate(Tissue=anatomic_site) %>%
  filter(Tissue=="tumor") %>%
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
  scale_fill_manual(values = subtype_col) + 
  labs(x = "", y = "Proportion", 
       title = "Tumor",
       fill = "Cell Type") +
  
  theme(
    # 去掉X轴原本的刻度线，因为有白色虚线了
    axis.ticks.x = element_blank(),
    axis.text.x = element_text(size=15, vjust = -1), 
    axis.text.y = element_text(size=15),
    axis.title = element_text(size = 15),
    axis.line = element_line(size = .5),
    plot.title = element_text(hjust = 0.5,size = 18),
    legend.position = 'none',
    # 调整边距
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  )
plot_data2 <- df_gex %>%
  filter(minor_celltype %in% cd8_clts) %>%
  mutate(Tissue="Blood") %>%
  filter(anatomic_site == "blood") %>%  # 筛选血液样本
  group_by(Tissue,minor_celltype) %>%
  summarise(n = n(), .groups = "drop_last") %>%
  mutate(freq = n / sum(n))

# 2. 绘图：单根柱状图
p2 <- ggplot(plot_data2, aes(x = Tissue, y = freq, fill = minor_celltype)) +
  geom_bar(stat = "identity", position = "stack") + # width=0.5 让柱子细一点
  theme_pubr() +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0.02, 0.05))) +
  scale_fill_manual(values = subtype_col) +
  
  labs(x = "", y = "", 
       title = "Blood",
       fill = "Cell Type") +
  
  theme(
    # 去掉X轴原本的刻度线，因为有白色虚线了
    axis.ticks.x = element_blank(),
    axis.text.x = element_text(size=15, vjust = -1), 
    axis.text.y = element_text(size=15),
    axis.title = element_text(size = 15),
    axis.line = element_line(size = .5),
    plot.title = element_text(hjust = 0.5,size = 18),
    legend.position = 'none',
  )

combined_plot <- p1 + p2 + plot_layout(widths = c(3, 1)) 
pdf("output/CD8subcluster_pror.pdf",width = 8,height = 6)
print(combined_plot)
dev.off()
