### 目录
##1 肿瘤+血 各亚群的变化(%CD8T)
##2 肿瘤+血 各亚群的变化(%CD45)
##3 肿瘤中主要亚群的变化(%CD8T)
##4 肿瘤中主要亚群的变化(%CD45)

###loading pkgs
library(dplyr)
library(ggplot2)
library(ggpubr)
library(stringr)
library(tidyr)
library(rstatix)

df_gex = read.delim('input/df_1216.tsv',header = T) #gex+clin data
df_gex$minor_celltype <- ifelse(df_gex$minor_celltype=="c10_CD8_Teff_GZMK","c10_CD8_Tem/Teff_GZMK",df_gex$minor_celltype)



##############################1 肿瘤+血 各亚群的变化(%CD8T)############################
cd8_clts <- c(
  "c13_CD8_IL7R",
  "c12_CD8_Temra_FGFBP2",
  "c08_CD8_Tem/Teff_HSPA1B",
  "c09_CD8_Tem/Teff_GNLY",
  "c10_CD8_Tem/Teff_GZMK",      
  "c07_CD8_Tem/Teff_TNFSF9",
  "c11_CD8_Tex_CXCL13"
)

meta_clean <- df_gex %>% 
  filter(minor_celltype %in% cd8_clts) %>%
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post")),
    response_status = ifelse(response_mpr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

input <- meta_clean %>%
  group_by(patient, treatment_stage, response_status, group_label, minor_celltype) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           minor_celltype = cd8_clts, 
           fill = list(n1 = 0)) %>%
  group_by(patient, treatment_stage, response_status) %>%
  mutate(n = sum(n1)) %>%
  mutate(freq = n1 / n) %>%
  ungroup()
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
input$group_label <- factor(input$group_label, levels = target_order)

#head(input)
#summary(input$freq)

### Plotting
pdf(file = "output/Boxplot_byCD8Min0r_byResponse.pdf",width = 10,height = 6)
input %>%
  ggplot(aes(x=group_label, y=freq)) +
  geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=group_label), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~minor_celltype, ncol=3, scales = 'free_y') +
  labs(x="",y="Frequency",title = expression(underline(""))) +
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  theme(strip.text.x = element_text(size = 15),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=15,angle = 45,hjust = 1, vjust = 1), 
        axis.text.y = element_text(size=15),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 18),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        plot.margin = margin(t=30, l=10)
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
stat_result <- input %>%
  group_by(minor_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.2)
print(tmp)

#####################2 肿瘤+血 各亚群的变化(%CD45)##############################
df <- df_gex %>%
  filter(major_celltype %in% c("B cell","Myeloid cell","T&ILC cell"))
cd8_clts <- c(
  "c13_CD8_IL7R",
  "c12_CD8_Temra_FGFBP2",
  "c08_CD8_Tem/Teff_HSPA1B",
  "c09_CD8_Tem/Teff_GNLY",
  "c10_CD8_Tem/Teff_GZMK",      
  "c07_CD8_Tem/Teff_TNFSF9",
  "c11_CD8_Tex_CXCL13"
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
  filter(minor_celltype %in% cd8_clts) %>%
  mutate(
    response_status = ifelse(response_mpr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

input <- meta_clean %>%
  group_by(patient, treatment_stage, response_status, group_label, minor_celltype) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  # 补全缺失组合为 0
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           minor_celltype = cd8_clts, 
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
pdf(file = "output/Boxplot_byCD8Minor(CD45)_byResponse.pdf",width = 10,height = 6)
input %>%
  ggplot(aes(x=group_label, y=freq)) +
  geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=group_label), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~minor_celltype, ncol=3, scales = 'free_y') +
  labs(x="",y="Frequency(% CD45)",title = expression(underline(""))) +
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  theme(strip.text.x = element_text(size = 15),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=15,angle = 45,hjust = 1, vjust = 1), 
        axis.text.y = element_text(size=15),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 18),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        plot.margin = margin(t=30, l=10)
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
stat_result <- input %>%
  group_by(minor_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.2)
print(tmp)




##############################3 肿瘤 各亚群的变化(%CD8T)############################
clts <- c(
  "c08_CD8_Tem/Teff_HSPA1B",
  "c09_CD8_Tem/Teff_GNLY",
  "c10_CD8_Tem/Teff_GZMK",      
  "c07_CD8_Tem/Teff_TNFSF9",
  "c11_CD8_Tex_CXCL13"
)

meta_clean <- df_gex %>% 
  filter(anatomic_site == 'tumor') %>%
  filter(minor_celltype %in% clts) %>%
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post")),
    response_status = ifelse(response_mpr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

input <- meta_clean %>%
  group_by(patient, treatment_stage, response_status, group_label, minor_celltype) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           minor_celltype = clts, 
           fill = list(n1 = 0)) %>%
  group_by(patient, treatment_stage, response_status) %>%
  mutate(n = sum(n1)) %>%
  mutate(freq = n1 / n) %>%
  ungroup()
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
input$group_label <- factor(input$group_label, levels = target_order)

#head(input)
#summary(input$freq)

### Plotting
pdf(file = "output/Boxplot_inTumor_byCD8Min0r_byResponse.pdf",width = 10,height = 6)
input %>%
  ggplot(aes(x=group_label, y=freq)) +
  geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=group_label), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~minor_celltype, ncol=3, scales = 'free_y') +
  labs(x="",y="Frequency",title = expression(underline("In Tumor"))) +
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  theme(strip.text.x = element_text(size = 15),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=15,angle = 45,hjust = 1, vjust = 1), 
        axis.text.y = element_text(size=15),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 18),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        plot.margin = margin(t=30, l=10)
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
stat_result <- input %>%
  group_by(minor_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.2)
print(tmp)


##############################3 肿瘤 各亚群的变化(%CD45)############################
df <- df_gex %>%
  filter(major_celltype %in% c("B cell","Myeloid cell","T&ILC cell"))
clts <- c(
  "c08_CD8_Tem/Teff_HSPA1B",
  "c09_CD8_Tem/Teff_GNLY",
  "c10_CD8_Tem/Teff_GZMK",      
  "c07_CD8_Tem/Teff_TNFSF9",
  "c11_CD8_Tex_CXCL13"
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
pdf(file = "output/Boxplot_inTumor_byCD8Minor(CD45)_byResponse.pdf",width = 10,height = 6)
input %>%
  ggplot(aes(x=group_label, y=freq)) +
  geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=group_label), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~minor_celltype, ncol=3, scales = 'free_y') +
  labs(x="",y="Frequency(% CD45)",title = expression(underline("In Tumor"))) +
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  theme(strip.text.x = element_text(size = 15),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=15,angle = 45,hjust = 1, vjust = 1), 
        axis.text.y = element_text(size=15),
        axis.title = element_text(size = 15),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 18),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        plot.margin = margin(t=30, l=10)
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
stat_result <- input %>%
  group_by(minor_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.2)
print(tmp)

