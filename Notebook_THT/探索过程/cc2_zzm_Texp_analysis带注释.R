### Texp analysis
### ref:Liu et al.2021 Nature Cancer;
### Chen et al 2024 Cancer Cell;Guo et al 2025 Cancer Cell

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

# ==============================================================================
# #### PART 1: 环境配置与数据加载 (Setup & Data Loading) ####
# ==============================================================================
### loading packages
library(tidyr)
library(dplyr)
library(ggplot2)
library(tidydr)
library(ggpubr)
library(patchwork)
library(scales) # 用于百分比格式化

### loding files
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df_CXCL13 <- read.delim("input/CXCL13_expression_t_clusters.csv")
df_CXCL13$minor_celltype <- NULL

# ==============================================================================
# #### PART 2: 定义肿瘤反应性T细胞 (Define Ttr Cells) ####
# ==============================================================================
### get all Tex lineage cells
target_celltype <- "c11_CD8_Tex_CXCL13"
tex_clone.ids <- df %>%
  filter(
    minor_celltype == target_celltype,
    !is.na(clone.id)
  ) %>%
  distinct(clone.id) %>%  
  pull(clone.id)    

# 验证：打印提取的克隆ID
#cat("c11_CD8_Tex_CXCL13关联的克隆数：", length(tex_clone.ids), "\n")
tex_clone_all_cells <- df %>%
  filter(clone.id %in% tex_clone.ids) 

### filter clone_size and CXCL13 expression and anatomic_site
# 核心筛选逻辑：克隆大小>3 且 CXCL13均值>0.1 且位于肿瘤及其
tex_clone_final_cells_tumor <- tex_clone_all_cells %>%
  left_join(df_CXCL13,by=c("cell_id")) %>%
  group_by(clone.id) %>%
  mutate(
    CXCL13_clone_mean_expr = mean(CXCL13_expression, na.rm = TRUE))%>%
  ungroup() %>%
  filter(clone_size>3,CXCL13_clone_mean_expr>0.1,anatomic_site=="tumor")

### save intratumoral-Ttrcell_ids
df_tTtr <- tex_clone_final_cells_tumor %>%
  mutate(Ttr=TRUE) %>%
  select(cell_id,Ttr)
write.csv(df_tTtr,row.names = F,quote = F,file="output/tumorTtr_cellids.csv")

df_tex_clone_nofilter <- tex_clone_all_cells %>%
  filter(anatomic_site=="tumor") %>%
  mutate(Ttr=TRUE) %>%
  dplyr::select(cell_id,Ttr)
write.csv(df_tex_clone_nofilter,row.names = F,quote = F,file="output/tumorTtr_nofilter_cellids.csv")


# ==============================================================================
# #### PART 3: 基础可视化 (Basic Visualization) ####
# ==============================================================================
### visulization
#UMAP
#### Ttr-like T in CD8T
cd8_clts <- c(
  'c07_CD8_Tem/Teff_TNFSF9',
  'c08_CD8_Tem/Teff_HSPA1B',
  'c09_CD8_Tem/Teff_GNLY',
  'c10_CD8_Teff_GZMK',
  'c11_CD8_Tex_CXCL13',
  'c12_CD8_Temra_FGFBP2',
  'c13_CD8_IL7R')

df %>% 
  filter(minor_celltype%in%cd8_clts,anatomic_site=="tumor") %>%
  left_join(df_tTtr,by=c("cell_id")) %>%
  mutate(tttr=ifelse(is.na(Ttr),"Others","Tumor-reactive-like")) %>%
  ggplot(aes(x=minor_umap1, y=minor_umap2, color=tttr)) + 
  geom_point(size=.7, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  scale_color_manual(values=c('grey', '#BD4739'),name='') + 
  labs(x="UMAP1",y="UMAP2",title = "Intratumoral CD8+T cells")+
  theme( title = element_text(size=20),
         panel.grid = element_blank(),
         axis.line = element_blank(),        # 去掉坐标轴线条
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 15, face = 'bold'),
         legend.key.size = unit(1.4,'line'),
         legend.text = element_text(size = 13),
         legend.title = element_text(size = 15, face = 'bold'),
         legend.position = c(0.8,0.2))+
  guides(colour = guide_legend(override.aes = list(size=5, alpha = 1)))

# barplot
#### Ttr clone in each patient
plot_data <- tex_clone_final_cells_tumor%>%
  group_by(patient_number) %>%
  summarise(unique_clones = n_distinct(clone.id))
ggplot(plot_data, aes(x = patient_number, y = unique_clones)) +
  geom_bar(stat = "identity",fill = "#8A281E") +  # 使用 stat="identity" 因为 y 轴已经是计算好的数值
  theme_pubr() +
  labs(
    title = "Tumor-reactive-like CD8+ T clone counts",
    x = "",
    y = "Clone/Cell counts"
  )+
  theme(legend.position = "none",
        title = element_text(size=20),
        axis.title = element_text(size = 20),
        axis.text.x = element_text(angle=45,hjust = 1))
#### Ttr cell in each patient
plot_data <- tex_clone_final_cells_tumor%>%
  group_by(patient_number) %>%
  summarise(unique_cells = n_distinct(cell_id))
ggplot(plot_data, aes(x = patient_number, y = unique_cells)) +
  geom_bar(stat = "identity",fill = "#5778A2") +  # 使用 stat="identity" 因为 y 轴已经是计算好的数值
  theme_pubr() +
  labs(
    title = "Tumor-reactive-like CD8+ T cell counts",
    x = "",
    y = ""
  )+
  theme(legend.position = "none",
        title = element_text(size=20),
        axis.title = element_text(size = 20),
        axis.text.x = element_text(angle=45,hjust = 1))

# ==============================================================================
# #### PART 4: 克隆动态分析 (Clonal Dynamics) ####
# ==============================================================================
#point plot+barplot

#### MPR point plot
cd8_summarized <- df %>%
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
plot_data <- tex_clone_final_cells_tumor %>%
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
  
  # 3. 关联分母：将 df2 的总计数合并过来
  left_join(cd8_summarized, by = c("patient_number", "stage_group")) %>%
  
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
my_colors <- c(
  "Post=0"    = "#76303F",
  "Pre<=Post" = "#C8C9C5",
  "Pre>Post"  = "#6D8347",
  "Pre=0"     = "#6A85AC"
)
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
    title = "Clonal Dynamics in MPR Patients",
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
    title = element_text(size=18),
    axis.title = element_text(size = 15),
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
    legend.position = "none", # 图例位置
    title = element_text(size=15),
    axis.title = element_text(size = 15),
    axis.text.x = element_text(size=12),
    axis.text.y = element_text(size=12),
  )

#### Non-MPR 
cd8_summarized <- df %>%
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
plot_data <- tex_clone_final_cells_tumor %>%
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
  
  # 3. 关联分母：将 df2 的总计数合并过来
  left_join(cd8_summarized, by = c("patient_number", "stage_group")) %>%
  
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
my_colors <- c(
  "Post=0"    = "#76303F",
  "Pre<=Post" = "#C8C9C5",
  "Pre>Post"  = "#6D8347",
  "Pre=0"     = "#6A85AC"
)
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
    title = "Clonal Dynamics in Non-MPR Patients",
    x = expression(Log[10] * "(Proportion(% Pre.CD8+T))"),
    y = expression(Log[10] * "(Proportion(% On./Post CD8+T))"),
    size = "Clone Size", # 图例标题
    color = "Clone Category"  # 图例标题
  ) +
  theme_pubr() + # 简洁主题
  scale_color_manual(values = my_colors)+
  theme(
    plot.title = element_text(hjust = 0.5), # 标题居中
    legend.position = "right", # 图例位置
    title = element_text(size=18),
    axis.title = element_text(size = 15),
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
    legend.position = "none", # 图例位置
    title = element_text(size=15),
    axis.title = element_text(size = 15),
    axis.text.x = element_text(size=12),
    axis.text.y = element_text(size=12),
  )
p1 + p2 + p3 + p4 + plot_layout(ncol=2,guides = "collect")


# ==============================================================================
# #### PART 5: 纵向丰度趋势分析 (Longitudinal Abundance) ####
# ==============================================================================
#line chart
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

# 1. 在原始数据中标记 Ttr 细胞
df_labeled <- df %>%
  filter(anatomic_site == "tumor", middle_celltype %in% c("CD8+T","CD4T","Tprf")) %>%
  mutate(
    # 如果 cell_id 在向量中则命名为 Ttr，否则为 Other
    target_group = ifelse(cell_id %in% tex_clone_final_cells_tumor$cell_id, "Ttr", "Other_T"),
    Patient = patient_id, 
    Stage = treatment_stage
  )

# 2. 计算分母：每个病人、每个阶段在肿瘤里的T 总数
global_df <- df_labeled %>%
  group_by(Patient, Stage,response_mpr) %>% 
  summarise(n1 = n(), .groups = 'drop') 

# 3. 计算分子：每个病人、每个阶段 Ttr 的数量
sub_df <- df_labeled %>%
  filter(target_group == "Ttr") %>%
  group_by(Patient, Stage) %>% 
  summarise(n = n(), .groups = 'drop')

# 4. 合并并计算频率
sub_freq_df <- global_df %>%
  # 确保所有 Patient 和 Stage 的组合都存在
  left_join(sub_df, by = c('Patient', 'Stage')) %>%
  # 如果某阶段没有 Ttr，数量记为 0
  replace_na(list(n = 0)) %>%
  mutate(freq = n / n1) %>%
  mutate(patient_id = Patient) %>%
  # 关联临床信息
  mutate(Response = ifelse(response_mpr == 0, "Non-MPR", 
                           ifelse(response_mpr == 1, "MPR", NA)))

# 设置阶段顺序
sub_freq_df$Stage <- factor(sub_freq_df$Stage, levels = c('pre', 'on', 'post'))

# 5. 绘图
input <- sub_freq_df %>% filter(!is.na(Response))

ggplot(input, aes(x = Stage, y = freq, color = Response, group = Patient)) + 
  geom_point(size = 2, stroke = 2) +
  geom_line(alpha = 0.5) + 
  scale_color_manual(values = get_palette('nejm', 3)[c(1, 2)], name = 'Response') +
  xlab('Sampling stage') + 
  ylab('Frequency(% T cells)') + 
  labs(title = "Cellular abundance of\n tumor-reactive-like T cells") +
  facet_wrap(~Response) +
  theme_pubr() +
  theme(strip.text.x = element_text(size = 18),
        strip.background =element_rect(fill=NA, color = NA, size = 1), 
        axis.text.x = element_text(size=15, angle = 0, hjust = .5),
        axis.text.y = element_text(size=15),
        axis.title = element_text(size = 18),
        axis.line = element_line(size = .8),
        legend.position = 'none',
        legend.key.size = unit(1.4,'line'),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 15, face = 'bold'),
        plot.margin = margin(b = 10, t=10, l=10, r=10),
        plot.title = element_text(size = 20,hjust=0.5))

###计算p值
groups <- c("MPR_on", "MPR_post", "MPR_pre", "Non-MPR_on", "Non-MPR_post", "Non-MPR_pre")
comparison_pairs <- combn(groups, 2, simplify = FALSE)

# 创建结果列表
results <- list()

for (pair in comparison_pairs) {
  group1_data <- input %>%
    filter(paste(Response, Stage, sep = "_") == pair[1]) %>%
    pull(freq)
  
  group2_data <- input %>%
    filter(paste(Response, Stage, sep = "_") == pair[2]) %>%
    pull(freq)
  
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

# ==============================================================================
# #### PART 6: Ttr亚群深度分析 (Sub-cluster Analysis) ####
# ==============================================================================
#Ttr-subcluster proportion
####UMAP
df_Ttr_cluster <- read.csv("input/Ttr_cluster_ids.csv") 
plot_data <- df %>%
  mutate(Response=ifelse(response_mpr==1,"MPR",
                         ifelse(response_mpr==0,"Non-MPR",NA))) %>%
  left_join(df_Ttr_cluster,by="cell_id") %>%
  filter(!is.na(Ttr_cluster),!is.na(Response))
plot_data %>%
  mutate(UMAP1=Ttr_UMAP1,UMAP2=Ttr_UMAP2) %>%
  ggplot(aes(x=UMAP1, y=UMAP2)) + 
  facet_grid(cols=vars(factor(treatment_stage, levels=c('pre','on','post'))),
             rows=vars(Response)) +
  geom_point(aes(x=UMAP1, y=UMAP2, color=Ttr_cluster), size=.01, alpha=1) + 
  #scale_color_manual(values = subtype_col)+
  theme_pubr() +
  theme(plot.title = element_text(size=22),
        strip.text = element_text(size = 18),
        strip.background =element_rect(fill=NA, color = NA, size = .1), 
        axis.text = element_blank(),
        axis.title = element_text(size = 18),
        axis.line = element_line(size = .8),
        legend.position = 'none',
        legend.key.size = unit(1.4,'line'),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15, face = 'bold'),
        plot.margin = margin(b=0, l=10, t=10, r=10))

#### boxplot
target_t_cells <- c("CD4+T", "CD8+T", "Tprf")
# --- 基础数据清洗 ---
df_t <- df %>%
  filter(anatomic_site == 'tumor') %>%
  filter(middle_celltype %in% target_t_cells) %>%
  filter(treatment_stage %in% c("pre", "post")) %>% 
  left_join(df_Ttr_cluster %>% select(cell_id, Ttr_cluster), by = "cell_id") %>%
  mutate(Response = ifelse(response_mpr == 1, "MPR",
                           ifelse(response_mpr == 0, "Non-MPR", NA))) %>%
  filter(!is.na(Response))
# --- 计算分母 ---
denom_all_T <- df_t %>%
  group_by(patient, treatment_stage, Response) %>%
  summarise(n_total_T = n(), .groups = 'drop')
denom_all_Ttr <- df_t %>%
  filter(!is.na(Ttr_cluster)) %>%
  group_by(patient, treatment_stage, Response) %>%
  summarise(n_total_Ttr = n(), .groups = 'drop')
# --- 计算分子 ---
cluster_counts <- df_t %>%
  filter(!is.na(Ttr_cluster)) %>% 
  group_by(patient, treatment_stage, Ttr_cluster, Response) %>%
  summarise(n_cluster = n(), .groups = 'drop') %>%
  complete(nesting(patient, treatment_stage, Response), Ttr_cluster, fill = list(n_cluster = 0))
# --- 计算 Pre/Post 频率 (包含两种分母) ---
plot_data_freq <- cluster_counts %>%
  left_join(denom_all_T, by = c("patient", "treatment_stage", "Response")) %>%
  left_join(denom_all_Ttr, by = c("patient", "treatment_stage", "Response")) %>%
  replace_na(list(n_total_T = 0, n_total_Ttr = 0)) %>%
  mutate(
    # 分母1: 占所有T细胞比例
    freq_in_All_T = n_cluster / n_total_T * 100,
    # 分母2: 占所有Ttr细胞比例 (注意防除零错误)
    freq_in_All_Ttr = ifelse(n_total_Ttr > 0, n_cluster / n_total_Ttr * 100, 0)
  )
# --- 计算 Change (Post - Pre) ---
# 需要分别为两种频率计算差值
plot_data_change <- plot_data_freq %>%
  select(patient, Response, Ttr_cluster, treatment_stage, freq_in_All_T, freq_in_All_Ttr) %>%
  pivot_wider(
    names_from = treatment_stage, 
    values_from = c(freq_in_All_T, freq_in_All_Ttr)
  ) %>%
  filter(!is.na(freq_in_All_T_pre) & !is.na(freq_in_All_T_post)) %>% # 筛选配对样本
  mutate(
    Change_in_All_T = freq_in_All_T_post - freq_in_All_T_pre,
    Change_in_All_Ttr = freq_in_All_Ttr_post - freq_in_All_Ttr_pre
  )


# 2.1 处理 Pre/Post 数据
df_long_freq <- plot_data_freq %>%
  select(patient, Response, Ttr_cluster, Stage = treatment_stage, 
         `Total T cells` = freq_in_All_T, 
         `Total Ttr cells` = freq_in_All_Ttr) %>%
  pivot_longer(cols = c(`Total T cells`, `Total Ttr cells`), 
               names_to = "Denominator", values_to = "Value")

# 2.2 处理 Change 数据
df_long_change <- plot_data_change %>%
  select(patient, Response, Ttr_cluster, 
         `Total T cells` = Change_in_All_T, 
         `Total Ttr cells` = Change_in_All_Ttr) %>%
  pivot_longer(cols = c(`Total T cells`, `Total Ttr cells`), 
               names_to = "Denominator", values_to = "Value") %>%
  mutate(Stage = "Change")

# 2.3 合并
plot_data_final <- bind_rows(df_long_freq, df_long_change)

# 设置因子顺序
plot_data_final$Stage <- factor(plot_data_final$Stage, levels = c("pre", "post", "Change"))

p_Ttr <- plot_data_final %>%
  filter(Denominator == "Total Ttr cells") %>% # <--- 筛选 Ttr 分母
  ggplot(aes(x = Response, y = Value)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_boxplot(aes(color = Response), outlier.shape = NA, fill = NA) +
  geom_jitter(aes(color = Response), size = 1, width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test", label = "p.format", label.x = 1.3, vjust = -0.5) +
  theme_pubr() + 
  facet_grid(Ttr_cluster ~ Stage, scales = "free_y") +
  scale_color_manual(values = c("Non-MPR" = '#5778A2', "MPR" = '#8A281E')) +
  scale_y_continuous(expand = expansion(mult = 
                                          c(0.05, 0.2
                                          ))) + 
  labs(y = "Freq (%) or Change in % (Denominator: Total Ttr)", title = "Dynamics in Ttr Composition") +
  theme(strip.background = element_rect(fill = "grey95"), legend.position = "bottom")

print(p_Ttr)

p_TotalT <- plot_data_final %>%
  filter(Denominator == "Total T cells") %>% # <--- 筛选 Total T 分母
  ggplot(aes(x = Response, y = Value)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_boxplot(aes(color = Response), outlier.shape = NA, fill = NA) +
  geom_jitter(aes(color = Response), size = 1, width = 0.2, alpha = 0.6) +
  stat_compare_means(method = "wilcox.test", label = "p.format", label.x = 1.3, vjust = -0.5) +
  theme_pubr() + 
  facet_grid(Ttr_cluster ~ Stage, scales = "free_y") +
  scale_color_manual(values = c("Non-MPR" = '#5778A2', "MPR" = '#8A281E')) +
  scale_y_continuous(expand = expansion(mult = 
                                          c(0.05, 0.2
                                          ))) +
  labs(y = "Freq (%) or Change in % (Denominator: Total T)", title = "Dynamics in Total T Abundance") +
  theme(strip.background = element_rect(fill = "grey95"), legend.position = "bottom")

print(p_TotalT)

# ==============================================================================
# #### PART 7: 动态变化统计 (Pre/On/Post Dynamics) ####
# ==============================================================================
#### 动态变化
target_t_cells <- 
  c("CD4+T", "CD8+T", "Tprf"
  )

# 1.1 筛选数据 (保留 pre, on, post)
df_t <- df %>%
  filter(anatomic_site == 
           'tumor'
  ) %>%
  filter(middle_celltype %in% target_t_cells) %>%
  filter(treatment_stage %in% 
           c("pre", "on", "post"
           )) %>% 
  left_join(df_Ttr_cluster %>% select(cell_id, Ttr_cluster), by = 
              "cell_id"
  ) %>%
  mutate(Response = ifelse(response_mpr == 
                             1, "MPR"
                           ,
                           ifelse(response_mpr == 
                                    0, "Non-MPR", NA
                           ))) %>%
  filter(!
           is.na
         (Response))

# 1.2 计算分母 A: 所有 T 细胞
denom_all_T <- df_t %>%
  group_by(patient, treatment_stage, Response) %>%
  summarise(n_total_T = n(), .groups = 
              'drop'
  )

# 1.3 计算分母 B: 所有 Ttr 细胞 (作为组分分析的分母)
denom_all_Ttr <- df_t %>%
  filter(!
           is.na
         (Ttr_cluster)) %>%
  group_by(patient, treatment_stage, Response) %>%
  summarise(n_total_Ttr = n(), .groups = 
              'drop'
  )

# 1.4 计算分子
cluster_counts <- df_t %>%
  filter(!
           is.na
         (Ttr_cluster)) %>% 
  group_by(patient, treatment_stage, Ttr_cluster, Response) %>%
  summarise(n_cluster = n(), .groups = 
              'drop'
  ) %>%
  complete(nesting(patient, treatment_stage, Response), Ttr_cluster, fill = 
             list(n_cluster = 0
             ))

# 1.5 合并并计算两种频率
plot_data <- cluster_counts %>%
  left_join(denom_all_T, by = 
              c("patient", "treatment_stage", "Response"
              )) %>%
  left_join(denom_all_Ttr, by = 
              c("patient", "treatment_stage", "Response"
              )) %>%
  replace_na(
    list(n_total_T = 0, n_total_Ttr = 0
    )) %>%
  mutate(
    # 频率 A: 占所有 T 细胞 (Abundance)
    freq_in_All_T = n_cluster / n_total_T * 100
    ,
    # 频率 B: 占 Ttr 亚群 (Composition) - 注意分母为0的情况
    freq_in_All_Ttr = ifelse(n_total_Ttr > 
                               0, n_cluster / n_total_Ttr * 100, 0
    )
  )

# 设置因子顺序
plot_data$treatment_stage <- factor(plot_data$treatment_stage, levels = 
                                      c("pre", "on", "post"
                                      ))

# 定义两两比较组
my_comparisons <- 
  list(c("pre", "on"), c("pre", "post"), c("on", "post"
  ))

p_TotalT <- plot_data %>%
  ggplot(aes(x = treatment_stage, y = freq_in_All_T)) + # <--- 使用 Total T 频率
  
  geom_boxplot(aes(color = treatment_stage), outlier.shape = NA, lwd = 0.8, width = 0.6, fill = NA) +
  geom_jitter(aes(color = treatment_stage), size = 1.2, width = 0.2, alpha = 0.7) +
  geom_line(aes(group = patient), color = "grey80", alpha = 0.5, size = 0.3) + # 连接配对样本
  
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label = "p.signif", tip.length = 0.01, size = 3) +
  
  # 分面：行=Cluster, 列=Response
  facet_grid(Ttr_cluster ~ Response, scales = "free_y") +
  
  theme_pubr() + 
  scale_color_manual(values = c("pre" = "#6BAED6", "on" = "#FD8D3C", "post" = "#74C476")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) + # 预留空间给P值
  
  labs(y = "Frequency (% of Total T)", x = "", title = "Dynamics of Ttr Abundance (Denominator: Total T)") +
  
  theme(
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(size = 11, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5),
    legend.position = "none"
  )

print(p_TotalT)

p_Ttr <- plot_data %>%
  # 【重要】只保留检测到 Ttr 细胞的样本，避免分母为0的干扰
  filter(n_total_Ttr > 0) %>% 
  
  ggplot(aes(x = treatment_stage, y = freq_in_All_Ttr)) + # <--- 使用 Ttr 频率
  
  geom_boxplot(aes(color = treatment_stage), outlier.shape = NA, lwd = 0.8, width = 0.6, fill = NA) +
  geom_jitter(aes(color = treatment_stage), size = 1.2, width = 0.2, alpha = 0.7) +
  geom_line(aes(group = patient), color = "grey80", alpha = 0.5, size = 0.3) + 
  
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label = "p.signif", tip.length = 0.01, size = 3) +
  
  # 分面：行=Cluster, 列=Response
  facet_grid(Ttr_cluster ~ Response, scales = "free_y") +
  
  theme_pubr() + 
  scale_color_manual(values = c("pre" = "#6BAED6", "on" = "#FD8D3C", "post" = "#74C476")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) + 
  
  labs(y = "Frequency (% of Total Ttr)", x = "", title = "Dynamics of Ttr Composition (Denominator: Total Ttr)") +
  
  theme(
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(size = 11, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5),
    legend.position = "none"
  )

print(p_Ttr)

# ==============================================================================
# #### PART 8: 验证分析与成分分析 (Validation & Composition) ####
# ==============================================================================
#### 各Ttr_cluster的minor_celltype占比
# 1. 数据准备
# 合并 Ttr_cluster 信息，并筛选出属于 Ttr 的细胞
df_composition <- df %>%
  # 如果你只想看肿瘤部位，取消下面这行的注释
  filter(anatomic_site == 'tumor') %>%
  left_join(df_Ttr_cluster %>% select(cell_id, Ttr_cluster), by = "cell_id") %>%
  filter(!is.na(Ttr_cluster)) # 只保留有 Cluster 编号的细胞

# 2. 统计分布
# 计算每个 Cluster 中各 minor_celltype 的数量和百分比
plot_data_comp <- df_composition %>%
  group_by(Ttr_cluster, minor_celltype) %>%
  summarise(n = n(), .groups = 'drop') %>%
  group_by(Ttr_cluster) %>%
  mutate(freq = n / sum(n) * 100)

# 3. 绘图 (堆叠柱状图)
p_comp <- ggplot(plot_data_comp, aes(x = Ttr_cluster, y = freq, fill = minor_celltype)) +
  geom_bar(stat = "identity", position = "fill", width = 0.8) + # position="fill" 会填满 100%
  theme_pubr() +
  
  # 颜色设置：如果 celltype 很多，可以用自定义调色板，或者默认
  # scale_fill_manual(values = my_colors) + 
  
  labs(y = "Fraction of cells", x = "Ttr Cluster", 
       fill = "Minor Celltype", 
       title = "Cell Type Composition of Ttr Clusters") +
  
  scale_y_continuous(labels = scales::percent) + # Y轴显示为百分比
  
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

print(p_comp)

# 4. (可选) 输出具体的统计表格
print(head(plot_data_comp %>% arrange(Ttr_cluster, desc(freq))))

#### 在pCR者中验证结论
target_t_cells <- c("CD4+T", "CD8+T", "Tprf")

# 1.1 筛选数据 (只看 Post)
df_post <- df %>%
  filter(anatomic_site == 'tumor') %>%
  filter(middle_celltype %in% target_t_cells) %>%
  filter(treatment_stage == "post") %>%  # <--- 只关注术后
  left_join(df_Ttr_cluster %>% select(cell_id, Ttr_cluster), by = "cell_id") %>%
  
  # 【核心步骤】定义细分疗效组 (Response_Grade)
  mutate(Response_Grade = case_when(
    response_pcr == 1 ~ "pCR",                            # 完全消退
    response_mpr == 1 & response_pcr == 0 ~ "MPR non-pCR", # MPR但有残留
    response_mpr == 0 ~ "Non-MPR"                        # 未达MPR
  )) %>%
  
  # 过滤掉无法定义的患者 (比如CR信息缺失)
  filter(!is.na(Response_Grade))

# 1.2 计算分母 (Post阶段每个病人的总T细胞数)
denom_post <- df_post %>%
  group_by(patient, Response_Grade) %>%
  summarise(n_total_T = n(), .groups = 'drop')

# 1.3 计算分子 (每个Cluster的细胞数)
cluster_counts <- df_post %>%
  filter(!is.na(Ttr_cluster)) %>% 
  group_by(patient, Response_Grade, Ttr_cluster) %>%
  summarise(n_cluster = n(), .groups = 'drop') %>%
  # 补全0：确保 pCR 患者（可能完全没有Ttr）也被统计为 0
  complete(nesting(patient, Response_Grade), Ttr_cluster, fill = list(n_cluster = 0))

# 1.4 合并计算频率
plot_data_grade <- cluster_counts %>%
  left_join(denom_post, by = c("patient", "Response_Grade")) %>%
  replace_na(list(n_total_T = 0)) %>%
  mutate(freq_in_All_T = n_cluster / n_total_T * 100)

# 设置因子顺序：Non-MPR -> MPR non-pCR -> pCR (按残留肿瘤从多到少排列)
plot_data_grade$Response_Grade <- factor(plot_data_grade$Response_Grade, 
                                         levels = c("Non-MPR", "MPR non-pCR", "pCR"))

# 定义两两比较的组合
my_comparisons <- list(
  c("Non-MPR", "MPR non-pCR"),
  c("MPR non-pCR", "pCR"),
  c("Non-MPR", "pCR")
)

p_grade <- plot_data_grade %>%
  ggplot(aes(x = Response_Grade, y = freq_in_All_T)) +
  
  # 箱线图 + 散点
  geom_boxplot(aes(color = Response_Grade), outlier.shape = NA, lwd = 0.8, width = 0.6, fill = NA) +
  geom_jitter(aes(color = Response_Grade), size = 1.5, width = 0.2, alpha = 0.7) +
  
  # 统计检验：添加两两比较的 P 值
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", 
                     label = "p.signif", # 显示星号 (*, **, ns)
                     tip.length = 0.01,
                     step.increase = 0.1, # 避免星号重叠
                     size = 3) +
  
  # 添加全局趋势检验 (Kruskal-Wallis) P 值
  stat_compare_means(label.y.npc = "top", vjust = 1, size = 3) +
  
  # 分面：展示不同的 Cluster
  facet_wrap(~ Ttr_cluster, scales = "free_y", ncol = 4) +
  
  theme_pubr() + 
  
  # 颜色设置 (深蓝 -> 浅红 -> 深红) 或 (蓝 -> 橙 -> 红)
  scale_color_manual(values = c("Non-MPR" = "#5778A2", 
                                "MPR non-pCR" = "#FD8D3C", 
                                "pCR" = "#A50F15")) +
  
  # 调整 Y 轴空间，给上面的星号留位置
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  
  labs(y = "Frequency in Post-treatment Total T (%)", 
       x = "", 
       title = "Ttr Abundance vs Tumor Regression Grade (Post-treatment)") +
  
  theme(
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(size = 11, face = "bold"),
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1) # X轴文字倾斜，防止重叠
  )

print(p_grade)

#### 来源分布分析
# 1.1 合并数据并定义 MPR/Non-MPR
df_source <- df %>%
  filter(anatomic_site == 
           'tumor'
  ) %>%
  # 合并 Cluster 信息
  left_join(df_Ttr_cluster %>% select(cell_id, Ttr_cluster), by = 
              "cell_id"
  ) %>%
  # 筛选出属于 Ttr 的细胞
  filter(!
           is.na
         (Ttr_cluster)) %>%
  # 定义疗效分组
  mutate(Response = ifelse(response_mpr == 
                             1, "MPR"
                           ,
                           ifelse(response_mpr == 
                                    0, "Non-MPR", NA
                           ))) %>%
  filter(!
           is.na
         (Response))

# 1.2 统计每个 Cluster 中各组的细胞数量
plot_data_source <- df_source %>%
  group_by(Ttr_cluster, Response) %>%
  summarise(n = n(), .groups = 
              'drop'
  ) %>%
  group_by(Ttr_cluster) %>%
  mutate(
    freq = n / 
      sum(n) * 100,  # 计算该 Cluster 内部的百分比
    label_pos = 
      cumsum(freq) - 0.5 * freq # 用于添加文字标签的位置
  )

# =======================================================
# 2. 绘图 (堆叠柱状图)
# =======================================================

p_source <- ggplot(plot_data_source, aes(x = Ttr_cluster, y = freq, fill = Response)) +
  
  # 绘制堆叠柱状图 (position = "fill" 会自动归一化到100%，或者直接用算好的 freq)
  geom_bar(stat = 
             "identity", position = "stack", width = 0.8
  ) + 
  
  # 颜色设置 (MPR红，Non-MPR蓝)
  scale_fill_manual(values = 
                      c("Non-MPR" = "#5778A2", "MPR" = "#8A281E"
                      )) +
  
  # 添加一条虚线：表示整体数据集的平均比例 (Baseline)
  # 这有助于判断某个 Cluster 是否"富集"了 MPR 或 Non-MPR
  # geom_hline(yintercept = sum(df_source$Response == "MPR") / nrow(df_source) * 100, 
  #            linetype = "dashed", color = "black", size = 0.5) +
  
  theme_pubr() + 
  
  labs(y = 
         "Proportion of Cells (%)", x = "Ttr Cluster"
       , 
       fill = 
         "Patient Response"
       ,
       title = 
         "Patient Source Composition of Each Cluster"
  ) +
  
  theme(
    axis.text.x = element_text(size = 
                                 12, face = "bold"
    ),
    legend.position = 
      "right"
    ,
    plot.title = element_text(hjust = 
                                0.5
    )
  )

print(p_source)

# =======================================================
# 3. 输出统计表
# =======================================================
print(
  "各 Cluster 的细胞来源分布："
)
print(plot_data_source %>% select(Ttr_cluster, Response, n, freq) %>% arrange(Ttr_cluster, Response))