###目录
##1 CD8T 的王凌华多基因集打分
##2 CD8T 小提琴箱线图(byR&Stage)
##3 CD8亚群打分+小提琴箱线图

### loading pkgs
library(Seurat)
library(UCell)
library(dplyr)
library(stringr)
library(ggpubr)
library(rstatix)
library(patchwork)

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")
.libPaths(c('~/R/x86_64-pc-linux-gnu-library/4.4',
            '/refdir/Rlib',
            '/usr/local/lib/R/library',
            '~/R/x86_64-pc-linux-gnu-library/4.4'))

############# 1-CD8T 的王凌华多基因集打分###################################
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

##########################2 CD8T 小提琴箱线图(byR&Stage)########################
score_columns <- c("Activation:Effector function_UCell","Adhesion_UCell","Anergy_UCell",                      
                   "Anti-apoptosis_UCell","Chemokine/Chemokine receptor_UCell","Cytokine/Cytokine receptor_UCell",
                   "Cytotoxicity_UCell", "Exhaustion_UCell","Fatty acid metabolism_UCell",       
                   "Glycolysis_UCell","IFN Response_UCell","MAPK Signaling_UCell",              
                   "Naive_UCell","NFKB Signaling_UCell","Oxidative phosphorylation_UCell",   
                   "Pro-apoptosis_UCell","Senescence_UCell","Stress response_UCell",            
                   "TCR Signaling_UCell")
data <- Tcell_seurat_obj@meta.data %>%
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
  filter(Score_Type %in% c("Naive","Exhaustion","Anti-apoptosis"))
pdf(file="output/CD8T_geneset_score_AaExNa.pdf",width = 8,height = 6)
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

#杀伤，细胞因子和氧化磷酸化
data_subset1 <- data %>%
  filter(Score_Type %in% c("Oxidative phosphorylation","Cytokine/Cytokine receptor","Cytotoxicity"))
pdf(file="output/CD8T_geneset_score_OxCyCy.pdf",width = 8,height = 6)
ggplot(data_subset1, aes(x = group, y = Score_Value, fill = group)) +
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
stat_result <- data_subset1 %>%
  group_by(Score_Type) %>%
  wilcox_test(Score_Value ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(Score_Type, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.05)
print(tmp)

####################3 CD8亚群打分+小提琴箱线图##################################
##先运行1部分代码

score_columns <- c("Activation:Effector function_UCell","Adhesion_UCell","Anergy_UCell",                      
                   "Anti-apoptosis_UCell","Chemokine/Chemokine receptor_UCell","Cytokine/Cytokine receptor_UCell",
                   "Cytotoxicity_UCell", "Exhaustion_UCell","Fatty acid metabolism_UCell",       
                   "Glycolysis_UCell","IFN Response_UCell","MAPK Signaling_UCell",              
                   "Naive_UCell","NFKB Signaling_UCell","Oxidative phosphorylation_UCell",   
                   "Pro-apoptosis_UCell","Senescence_UCell","Stress response_UCell",            
                   "TCR Signaling_UCell")
data <- Tcell_seurat_obj@meta.data %>%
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
  select(minor_celltype, all_of(score_columns)) %>%
  # --- 关键步骤：宽变长 ---
  pivot_longer(
    cols = all_of(score_columns), 
    names_to = "Score_Type", 
    values_to = "Score_Value"
  ) %>%
  mutate(Score_Type = str_remove(Score_Type, "_UCell"))

data_subset1 <- data %>%
  filter(Score_Type %in% c("Naive","Exhaustion","Cytotoxicity"))


#pdf(file="output/CD8T_geneset_score_OxCyCy.pdf",width = 8,height = 6)
load("RData/subtype_col.rda")
y_visual_order <- c(
  "c13_CD8_IL7R",
  "c12_CD8_Temra_FGFBP2",
  "c08_CD8_Tem/Teff_HSPA1B",
  "c09_CD8_Tem/Teff_GNLY",
  "c10_CD8_Tem/Teff_GZMK",      
  "c07_CD8_Tem/Teff_TNFSF9",
  "c11_CD8_Tex_CXCL13"
)
facet_order <- c("Naive", "Exhaustion", "Cytotoxicity")
data_subset1$minor_celltype <- factor(data_subset1$minor_celltype, levels = rev(y_visual_order))
data_subset1$Score_Type <- factor(data_subset1$Score_Type, levels = facet_order)

current_levels <- levels(data_subset1$minor_celltype)
y_axis_colors <- subtype_col[current_levels]

pdf(file="output/CD8T_subcluster_geneset_score.pdf",width = 10,height = 6)
ggplot(data_subset1, aes(y = minor_celltype, x = Score_Value, fill = minor_celltype)) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.7, color = "black") +
  facet_wrap(Score_Type ~ ., ncol = 3, scales = "free_x") + 
  theme_pubr() +
  scale_fill_manual(values = subtype_col) +
  labs(x = "Score", y = "") +
  theme(
    strip.text.x = element_text(size = 18),
    strip.background = element_rect(fill = NA, color = 'white', size = 1),
    axis.text.x = element_text(size = 13),
    axis.text.y = element_text(size = 13, color = y_axis_colors, face = "bold"),
    
    axis.title = element_text(size = 15),
    axis.line = element_line(size = .5),
    #plot.title = element_text(hjust = 0.5, size = 18),
    legend.position = 'none',

    plot.margin = margin(t = 30, l = 10, r = 40, b = 10) 
  )
dev.off()




load("RData/subtype_col.rda")
# ==============================================================================
# 1. 数据预处理 (保持你的逻辑，确保 Tissue 列生成)
# ==============================================================================
score_columns <- c("Activation:Effector function_UCell","Adhesion_UCell","Anergy_UCell",                      
                   "Anti-apoptosis_UCell","Chemokine/Chemokine receptor_UCell","Cytokine/Cytokine receptor_UCell",
                   "Cytotoxicity_UCell", "Exhaustion_UCell","Fatty acid metabolism_UCell",       
                   "Glycolysis_UCell","IFN Response_UCell","MAPK Signaling_UCell",               
                   "Naive_UCell","NFKB Signaling_UCell","Oxidative phosphorylation_UCell",    
                   "Pro-apoptosis_UCell","Senescence_UCell","Stress response_UCell",             
                   "TCR Signaling_UCell")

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
  select(minor_celltype, Tissue, all_of(score_columns)) %>% # 确保选中 Tissue
  pivot_longer(
    cols = all_of(score_columns), 
    names_to = "Score_Type", 
    values_to = "Score_Value"
  ) %>%
  mutate(Score_Type = str_remove(Score_Type, "_UCell"))

# 定义需要的三个评分
target_scores <- c("Naive", "Exhaustion", "Cytotoxicity")

# ==============================================================================
# 2. 定义通用绘图函数 (自动排序 + 匹配颜色)
# ==============================================================================
plot_single_score <- function(input_data, score_name, my_colors, title_prefix = "") {
  
  # 1. 筛选特定评分的数据
  plot_df <- input_data %>% 
    filter(Score_Type == score_name)
  
  # 2. 关键步骤：根据中位数重新排列 Y 轴因子水平 (从小到大)
  # 使用 reorder(因子, 数值, 统计函数)
  plot_df$minor_celltype <- reorder(plot_df$minor_celltype, -plot_df$Score_Value, median)
  
  # 3. 获取排序后的 level 顺序，以便从 subtype_col 中提取对应的颜色顺序
  current_levels <- levels(plot_df$minor_celltype)
  current_axis_colors <- my_colors[current_levels]
  
  # 4. 绘图
  p <- ggplot(plot_df, aes(y = minor_celltype, x = Score_Value, fill = minor_celltype)) +
    geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.7, color = "black") +
    theme_pubr() +
    scale_fill_manual(values = my_colors) +
    labs(x = "Score", y = "", title = paste0(title_prefix, score_name)) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16),
      axis.text.x = element_text(size = 12),
      # 动态设置 Y 轴颜色，确保颜色对应正确的细胞类型
      axis.text.y = element_blank(),
      axis.title = element_text(size = 14),
      axis.line = element_line(size = .5),
      legend.position = 'none',
      plot.margin = margin(t = 10, l = 5, r = 10, b = 10) 
    )
  
  return(p)
}

# ==============================================================================
# 3. 绘制图表
# ==============================================================================

# --- 第一组：所有组织 (Original Request modified) ---
# 分别绘制三张图
p1_all <- plot_single_score(data_all, "Naive", subtype_col, title_prefix = "")
p2_all <- plot_single_score(data_all, "Exhaustion", subtype_col, title_prefix = "")
p3_all <- plot_single_score(data_all, "Cytotoxicity", subtype_col, title_prefix = "")

# --- 第二组：仅瘤内 (Tumor Only) ---
# 筛选瘤内数据
data_tumor <- data_all %>% filter(Tissue == "Tumor",minor_celltype %in% c("c08_CD8_Tem/Teff_HSPA1B", 
                                                                          "c07_CD8_Tem/Teff_TNFSF9",
                                                                          "c10_CD8_Tem/Teff_GZMK",
                                                                          "c09_CD8_Tem/Teff_GNLY",
                                                                          "c11_CD8_Tex_CXCL13")) 

# 分别绘制三张图
p1_tumor <- plot_single_score(data_tumor, "Naive", subtype_col, title_prefix = "")
p2_tumor <- plot_single_score(data_tumor, "Exhaustion", subtype_col, title_prefix = "")
p3_tumor <- plot_single_score(data_tumor, "Cytotoxicity", subtype_col, title_prefix = "")

# ==============================================================================
# 4. 拼图并输出
# ==============================================================================

pdf(file="output/CD8T_subcluster_geneset_score_Sorted.pdf", width = 18, height = 12)

# 页面 1: 所有组织的三张图横向排列
# 使用 patchwork 语法
(p1_all | p2_all | p3_all) + 
  plot_annotation(title = "",
                  theme = theme(plot.title = element_text(size = 20, hjust = 0.5)))

# 页面 2: 仅瘤内的三张图横向排列
(p1_tumor | p2_tumor | p3_tumor) + 
  plot_annotation(title = expression(underline("In Tumor")),
                  theme = theme(plot.title = element_text(size = 20, hjust = 0.5)))

dev.off()

print("绘图完成，文件已保存至 output/CD8T_subcluster_geneset_score_Sorted.pdf")



















