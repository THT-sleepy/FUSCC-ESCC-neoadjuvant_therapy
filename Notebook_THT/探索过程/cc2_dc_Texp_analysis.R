### Texp analysis
### ref:Liu et al.2021 Nature Cancer;
### Chen et al 2024 Cancer Cell;Guo et al 2025 Cancer Cell

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

### loading packages
library(tidyr)
library(dplyr)
library(ggplot2)
library(tidydr)
library(ggpubr)
library(patchwork)

### loding files
df <- read.delim("input/gex_tcr_combined_1216.tsv")
df$minor_celltype <- ifelse(df$minor_celltype=="c10_CD8_Teff_GZMK","c10_CD8_Tem/Teff_GZMK",df$minor_celltype)
load("RData/subtype_col.rda")
names(subtype_col[10]) <- "c10_CD8_Tem/Teff_GZMK"
df_CXCL13 <- read.delim("input/CXCL13_expression_t_clusters.csv")
df_CXCL13$minor_celltype <- NULL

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

### filter clone_size,cxcl13 expression minorcelltype and anatomic_site
target_clts <- c(
  'c07_CD8_Tem/Teff_TNFSF9',
'c08_CD8_Tem/Teff_HSPA1B',
'c09_CD8_Tem/Teff_GNLY',
'c10_CD8_Tem/Teff_GZMK',
'c11_CD8_Tex_CXCL13')
tex_clone_final_cells_tumor <- tex_clone_all_cells %>%
  left_join(df_CXCL13,by=c("cell_id")) %>%
  group_by(clone.id) %>%
  mutate(
    CXCL13_clone_mean_expr = mean(CXCL13_expression, na.rm = TRUE))%>%
  ungroup() %>%
  filter(anatomic_site=="tumor",minor_celltype %in% target_clts)
### save intratumoral-Ttrcell_ids
df_tTtr <- tex_clone_final_cells_tumor %>%
  mutate(Ttr=TRUE) %>%
  select(cell_id,Ttr)
write.csv(df_tTtr,row.names = F,quote = F,file="output/dongchen_tumorTtr_cellids.csv")

### save TCR cell_ieds
df_TCR <- df %>%
  filter(!is.na(clone.id))



### 可视化
target_t_cells <- c("CD8+T")

### 比较MPR和Non-MPR的Texp
df_Texp <- tex_clone_final_cells_tumor %>%
  filter(!minor_celltype=="c11_CD8_Tex_CXCL13") %>%
  mutate(Texp=TRUE) %>%
  select(cell_id,Texp)
df_t <- df %>%
  filter(anatomic_site == 'tumor') %>%
  filter(middle_celltype %in% target_t_cells) %>%
  filter(treatment_stage %in% c("pre", "post")) %>% 
  left_join(df_Texp %>% select(cell_id, Texp), by = "cell_id") %>%
  mutate(Response = ifelse(response_mpr == 1, "MPR",
                           ifelse(response_mpr == 0, "Non-MPR", NA))) %>%
  filter(!is.na(Response))
# --- 计算分母 ---
denom_all_T <- df_t %>%
  group_by(patient, treatment_stage, Response) %>%
  summarise(n_total_T = n(), .groups = 'drop')
denom_all_TCR <- df_t %>%
  filter(!is.na(clone.id)) %>%
  group_by(patient, treatment_stage, Response) %>%
  summarise(n_total_Ttr = n(), .groups = 'drop')
# --- 计算分子 ---
cluster_counts <- df_t %>%
  filter(!is.na(Texp)) %>% 
  group_by(patient, treatment_stage, Texp, Response) %>%
  summarise(n_cluster = n(), .groups = 'drop') %>%
  complete(nesting(patient, treatment_stage, Response), Texp, fill = list(n_cluster = 0))
# --- 计算 Pre/Post 频率 (包含两种分母) ---
plot_data_freq <- cluster_counts %>%
  left_join(denom_all_T, by = c("patient", "treatment_stage", "Response")) %>%
  left_join(denom_all_TCR, by = c("patient", "treatment_stage", "Response")) %>%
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
  select(patient, Response, Texp, treatment_stage, freq_in_All_T, freq_in_All_Ttr) %>%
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
  select(patient, Response, Texp, Stage = treatment_stage, 
         `Total T cells` = freq_in_All_T, 
         `Total Ttr cells` = freq_in_All_Ttr) %>%
  pivot_longer(cols = c(`Total T cells`, `Total Ttr cells`), 
               names_to = "Denominator", values_to = "Value")

# 2.2 处理 Change 数据
df_long_change <- plot_data_change %>%
  select(patient, Response, Texp, 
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
  facet_grid(Texp ~ Stage, scales = "free_y") +
  scale_color_manual(values = c("Non-MPR" = '#5778A2', "MPR" = '#8A281E')) +
  scale_y_continuous(expand = expansion(mult = 
                                          c(0.05, 0.2
                                          ))) + 
  labs(y = "Freq (%) or Change in % (Denominator: Total Ttr)", title = "Dynamics in Twithtcr Composition") +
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
  facet_grid(Texp ~ Stage, scales = "free_y") +
  scale_color_manual(values = c("Non-MPR" = '#5778A2', "MPR" = '#8A281E')) +
  scale_y_continuous(expand = expansion(mult = 
                                          c(0.05, 0.2
                                          ))) +
  labs(y = "Freq (%) or Change in % (Denominator: Total T)", title = "Dynamics in CD8+ T Abundance") +
  theme(strip.background = element_rect(fill = "grey95"), legend.position = "bottom")

print(p_TotalT)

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
  left_join(df_Texp %>% select(cell_id, Texp), by = 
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
         (Texp)) %>%
  group_by(patient, treatment_stage, Response) %>%
  summarise(n_total_Ttr = n(), .groups = 
              'drop'
  )

# 1.4 计算分子
cluster_counts <- df_t %>%
  filter(!
           is.na
         (Texp)) %>% 
  group_by(patient, treatment_stage, Texp, Response) %>%
  summarise(n_cluster = n(), .groups = 
              'drop'
  ) %>%
  complete(nesting(patient, treatment_stage, Response), Texp, fill = 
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
    freq_in_All_T = n_cluster / n_total_T * 
      100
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
  facet_grid(Texp ~ Response, scales = "free_y") +
  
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
  facet_grid(Texp ~ Response, scales = "free_y") +
  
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





##### 草稿
target_cell <- "c07_CD8_Tem/Teff_TNFSF9"
plot_data <- df %>%
  filter(middle_celltype=="CD8+T",anatomic_site=="tumor",treatment_stage=="pre") %>%
  mutate(Response = ifelse(response_mpr == 1, "MPR",
                           ifelse(response_mpr == 0, "Non-MPR", NA))) %>%
  filter(!is.na(Response)) %>%
  mutate(group=ifelse(response_pcr==1,"pCR",
               ifelse(response_pcr==0 & response_mpr==1,"MPR Non-pCR","Non-MPR"))) %>%
  count(patient, group, minor_celltype) %>%
  
  # 2. 按患者分组，计算每个患者的总细胞数，并计算比例
  group_by(patient) %>%
  mutate(total_cells = sum(n)) %>%
  mutate(proportion = n / total_cells) %>%
  
  # 3. 只保留我们感兴趣的那个细胞亚群
  filter(minor_celltype == target_cell)
p <- ggplot(plot_data, aes(x = group, y = proportion, fill = group)) +
  # 1. 绘制箱线图，去掉离群点(outlier)，因为我们会叠加散点
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  
  # 2. 叠加抖动散点(jitter)，展示每个患者的真实数据点
  geom_jitter(width = 0.2, size = 2, alpha = 0.8) +
  
  # 3. 设置颜色（可选）
  scale_fill_manual(values = c("#6BAED6", "#FD8D3C","#74C476")) + # 如果你有两组，可以自定义颜色
  
  # 4. 添加统计学差异 (Wilcoxon检验)
  stat_compare_means(method = "wilcox.test", 
                     label = "p.signf", # 显示数值，或用 "p.signif" 显示星号
                     comparisons = list(c("pCR", "MPR Non-pCR"),
                                        c("MPR Non-pCR","Non-MPR"))) + # 请替换为你真实的组名
  
  # 5. 美化主题
  theme_pubr() +
  # 6. 添加标签
  labs(x = "", 
       y = "%(CD8+T)",
       title = "In tumor c07 in Pre.")

print(p)









