####loading pkgs
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggsci)

#### loading files
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df$minor_celltype <- ifelse(df$minor_celltype=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",df$minor_celltype)
df_scores <- read.csv("input/cd8t_scores.csv")
names(df_scores)[1] <- "cell_id"


#### 合并绘制
#### 绘制1 治疗前后(Pre. vs On./Post.+Pre. vs Post.)的耗竭+杀伤打分的变化的箱线图(带p值,配对检验?)
#### 绘制2 每个亚群的Pre. vs On. vs Post.的动态变化的线图(带p值,配对检验？)
#### 绘制3 每个亚群的Pre. Post. change与疗效的关系的箱线图(可以改为张媛媛那个横轴坐标为pre，post的散点图R和NR各画一张)
#### 绘制4 每个亚群的扩增指数(by sample)在Pre./On./Post.的动态变化的线图(带p值,配对检验)
#### 绘制5 每个亚群在Pre. On. Post. On./Post.的扩增指数与疗效的关系
#### 绘制6 每个亚群的四分类散点+柱状图
#### 绘制7 重新对瘤内CD8T聚类后的疗效分组前中后UMAP图+密度图

###########################################plot1##################################
target_clts= c(
  'c07_CD8_Tem/Teff_TNFSF9',
  'c08_CD8_Tem/Teff_HSPA1B',
  'c09_CD8_Tem/Teff_GNLY',
  'c10_CD8_Tem/Teff_GZMK',
  'c11_CD8_Tex_CXCL13')
plot_data <- df %>%
  left_join(df_scores,by=c("cell_id")) %>%
  filter(minor_celltype %in% target_clts,anatomic_site=="tumor") %>%
  mutate(Response = ifelse(response_mpr == 1, "MPR",
                             ifelse(response_mpr == 0, "Non-MPR", NA))) %>%
  filter(!is.na(Response))

# 建议将 treatment_stage 设为因子并排序，确保横轴按 Pre -> Mid -> Post 顺序排列
plot_data$treatment_stage <- factor(plot_data$treatment_stage, levels = c("pre", "on", "post"))

# 以 Exhaustion Score 为例绘图
p1 <- ggplot(plot_data, aes(x = treatment_stage, y = exhaustion_score, fill = Response)) +
  geom_boxplot(outlier.shape = NA) + # 隐藏离群点让画面更整洁
  geom_point(position = position_jitterdodge(jitter.width = 0.1), size = 0.5, alpha = 0.2) + 
  facet_wrap(~minor_celltype, scales = "free_y") + # 按细胞亚型分面
  theme_bw() +
  scale_fill_manual(values = c("MPR" = "#377eb8", "Non-MPR" = "#e41a1c")) +
  labs(title = "Exhaustion Score across Stages", x = "Treatment Stage", y = "Score")

# 使用 ggpubr 添加统计差异（比较 Responder vs Non-Responder）
p1 + stat_compare_means(aes(group = Response), label = "p.signif")

stage_comparisons <- list( c("pre", "on"), c("on", "post"), c("pre", "post") )
ggplot(plot_data, aes(x = treatment_stage, y = exhaustion_score, fill = treatment_stage)) +
  # 绘制箱线图
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  
  # 关键步骤：使用 facet_grid
  # 纵向(rows)按细胞类型分面，横向(cols)按 Response 分面
  # 这样统计检验就会限定在某个 Response 分组内进行 stage 间的对比
  facet_grid(minor_celltype ~ Response, scales = "free_y") +
  
  # 添加阶段间比较的 p 值
  stat_compare_means(
    comparisons = stage_comparisons, 
    label = "p.signif",    # 只显示星号
    hide.ns = FALSE,        # 只显示显著的 (p < 0.05)
    method = "wilcox.test" # 常用非参数检验
  ) +
  
  # 视觉美化
  theme_bw() +
  scale_fill_brewer(palette = "Set2") + # 为不同阶段设置颜色
  labs(
    title = "Exhaustion Score: Stage Comparison within Response Groups",
    x = "Treatment Stage",
    y = "Score"
  ) +
  theme(
    strip.text = element_text(face = "bold"), # 让分面标题加粗
    legend.position = "none"                  # 既然 x 轴已有标签，可省去图例
  )


# 以 cytoxity score 为例绘图
p1 <- ggplot(plot_data, aes(x = treatment_stage, y = cytotoxity_score, fill = Response)) +
  geom_boxplot(outlier.shape = NA) + # 隐藏离群点让画面更整洁
  geom_point(position = position_jitterdodge(jitter.width = 0.1), size = 0.5, alpha = 0.2) + 
  facet_wrap(~minor_celltype, scales = "free_y") + # 按细胞亚型分面
  theme_bw() +
  scale_fill_manual(values = c("MPR" = "#377eb8", "Non-MPR" = "#e41a1c")) +
  labs(title = "Cytotoxity Score across Stages", x = "Treatment Stage", y = "Score")

# 使用 ggpubr 添加统计差异（比较 Responder vs Non-Responder）
p1 + stat_compare_means(aes(group = Response), label = "p.signif")

stage_comparisons <- list( c("pre", "on"), c("on", "post"), c("pre", "post") )
ggplot(plot_data, aes(x = treatment_stage, y = cytotoxity_score, fill = treatment_stage)) +
  # 绘制箱线图
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  
  # 关键步骤：使用 facet_grid
  # 纵向(rows)按细胞类型分面，横向(cols)按 Response 分面
  # 这样统计检验就会限定在某个 Response 分组内进行 stage 间的对比
  facet_grid(minor_celltype ~ Response, scales = "free_y") +
  
  # 添加阶段间比较的 p 值
  stat_compare_means(
    comparisons = stage_comparisons, 
    label = "p.signif",    # 只显示星号
    hide.ns = FALSE,        # 只显示显著的 (p < 0.05)
    method = "wilcox.test" # 常用非参数检验
  ) +
  
  # 视觉美化
  theme_bw() +
  scale_fill_brewer(palette = "Set2") + # 为不同阶段设置颜色
  labs(
    title = "Cytotoxity Score: Stage Comparison within Response Groups",
    x = "Treatment Stage",
    y = "Score"
  ) +
  theme(
    strip.text = element_text(face = "bold"), # 让分面标题加粗
    legend.position = "none"                  # 既然 x 轴已有标签，可省去图例
  )

##### 不分组,就比较Tex在治疗前后的耗竭和杀伤变化
target_clts= c(
  'c11_CD8_Tex_CXCL13')
plot_data <- df %>%
  left_join(df_scores,by=c("cell_id")) %>%
  filter(minor_celltype %in% target_clts,anatomic_site=="tumor") %>%
  mutate(Stage=ifelse(treatment_stage=="pre","Pre.","On./Post."))
df_long <- plot_data %>%
  pivot_longer(
    cols = c("exhaustion_score", "cytotoxity_score"), 
    names_to = "Score_Type", 
    values_to = "Score_Value"
  ) %>%
  mutate(
    # 格式化显示名称，让图表更好看
    Score_Type = case_when(
      Score_Type == "exhaustion_score" ~ "Exhaustion",
      Score_Type == "cytotoxity_score" ~ "Cytotoxicity"
    ),
    Score_Type=factor(Score_Type,levels = c("Exhaustion","Cytotoxicity")),
    Stage = factor(Stage,levels = c("Pre.","On./Post."))
  )
#my_colors <- pal_jco()(10)
#print(my_colors)

ggplot(df_long, aes(x = Stage, y = Score_Value, fill = Stage)) +
  geom_violin(alpha = 0.8, outlier.shape = NA, width = 0.6) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1) +
  facet_wrap(Score_Type ~ ., ncol = 2, scales = "free_y")+
  stat_compare_means(
    comparisons = list(c("Pre.", "On./Post.")),
    label = "p.signif",
    hide.ns = FALSE,
    method = "wilcox.test",
    step.increase = 0.12
  ) +
  theme_pubr() +
  scale_fill_jco() +
  #scale_fill_manual(values = c("Pre." = "#E69F00", "On./Post." = "#56B4E9")) +
  labs(x = "", y = "Score",title = "In Tumor c11_CD8_Tex_CXCL13")+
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

target_clts= c(
  'c11_CD8_Tex_CXCL13')
plot_data <- df %>%
  left_join(df_scores,by=c("cell_id")) %>%
  filter(minor_celltype %in% target_clts,anatomic_site=="tumor") %>%
  mutate(Response = ifelse(response_mpr == 1, "MPR",
                           ifelse(response_mpr == 0, "Non-MPR", NA))) %>%
  filter(!is.na(Response))

# 建议将 treatment_stage 设为因子并排序，确保横轴按 Pre -> Mid -> Post 顺序排列


plot_data$Stage=ifelse(plot_data$treatment_stage=="pre","Pre.",
                ifelse(plot_data$treatment_stage=="on","On.",
                ifelse(plot_data$treatment_stage=="post","Post.",NA)))
plot_data$Stage <- factor(plot_data$Stage, levels = c("Pre.", "On.", "Post."))
# 以 Exhaustion Score 为例绘图
p1 <- ggplot(plot_data, aes(x = Stage, y = exhaustion_score, fill = Response)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.6) +
  theme_pubr() +
  scale_fill_jco() +
  #scale_fill_manual(values = c("Pre." = "#E69F00", "On./Post." = "#56B4E9")) +
  labs(x = "", y = "Exhaustion Score",title = "In Tumor c11_CD8_Tex_CXCL13")+
  theme(strip.text.x = element_text(size = 18),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=13),
        axis.text.y = element_text(size=13),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 18),
        legend.position = c(0.8,1),
        plot.margin = margin(t=30, l=10)
  )
  #labs(title = "Exhaustion Score across Stages", x = "Treatment Stage", y = "Score")
p1
###计算p值
groups <- c("MPR_On.", "MPR_Post.", "MPR_Pre.", "Non-MPR_On.", "Non-MPR_Post.", "Non-MPR_Pre.")
comparison_pairs <- combn(groups, 2, simplify = FALSE)

# 创建结果列表
results <- list()
for (pair in comparison_pairs) {
  group1_data <- plot_data %>%
    filter(paste(Response, Stage, sep = "_") == pair[1]) %>%
    pull(exhaustion_score)
  
  group2_data <- plot_data %>%
    filter(paste(Response, Stage, sep = "_") == pair[2]) %>%
    pull(exhaustion_score)
  
  if (length(group1_data) >= 2 && length(group2_data) >= 2) {
    test_res <- wilcox.test(group1_data, group2_data, exact = FALSE)
    p_val <- test_res$p.value
  } else {
    p_val <- NA
  }
  
  results[[paste(pair[1], "vs", pair[2])]] <- data.frame(
    group1 = pair[1],
    group2 = pair[2],
    p_value = p_val
  )
}
p_values_simple <- do.call(rbind, results)
rownames(p_values_simple) <- NULL

print(p_values_simple)



#############################################plot2#######################################






