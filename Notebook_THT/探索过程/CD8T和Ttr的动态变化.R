### 此脚本主要是刻画R和NR的CD8T以及肿瘤反应性T的动态变化
### 7/5/2026 THT

### 1 浸润比例的动态变化-前面已经做过
### 2 转录组的动态变化-基因集打分的小提琴图
### 3-1 克隆相关属性的动态变化-把三个属性按6分类画箱线图
### 3-2 克隆相关属性的动态变化-克隆变化的四分类图
### 4 on和post阶段PCA分析

###loading pkgs
library(dplyr)
library(scales)
library(Startrac) 
library("tictoc")
library(data.table) ##startrac对##startrac版本有要求，必须是1.16.2



############# 2 转录组的动态变化-基因集打分的小提琴图 ##########################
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

### CD8+T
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


pdf(file="output/Violinplot_CD8T_geneset_score_All.pdf",width = 10,height = 15)
ggplot(data, aes(x = group, y = Score_Value, fill = group)) +
  geom_violin(alpha = 0.8,outlier.shape=NA, width = 0.6) +
  geom_boxplot(alpha = 0.8,outlier.shape=NA,  width = 0.1) +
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
stat_result <- data %>%
  group_by(Score_Type) %>%
  wilcox_test(Score_Value ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(Score_Type, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.05)
print(tmp)

#Naive+Exhaustion
data_subset <- data %>%
  filter(Score_Type %in% c("Naive", "Exhaustion")) %>%
  mutate(
    Response = ifelse(grepl("^R\\.", group), "Responder", "Non-Responder"),
    Stage = factor(gsub(".*\\.", "", group), levels = c("Pre", "On", "Post"))
  )

# 2. 全局统计计算
# 一次性计算出所有 Score_Type 和 Response 组合下的统计结果
stat_result <- data_subset %>%
  group_by(Score_Type, Response) %>%
  wilcox_test(Score_Value ~ Stage, comparisons = list(c("Pre", "On"), c("Pre", "Post"), c("On", "Post"))) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.3) %>%
  add_xy_position(x = "Stage", step.increase = 0.4) # 自动计算坐标

# 3. 单一绘图解决所有问题
p <- ggplot(data_subset, aes(x = Stage, y = Score_Value, fill = Response)) +
  geom_violin(alpha = 0.8, width = 1, lwd = 0.3) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1, lwd = 0.3, fill = "white") +
  # === 核心魔法：二维分面 ===
  # 行 = Score_Type (Naive, Exhaustion)，列 = Response (Responder, Non-Responder)
  facet_grid(Score_Type ~ Response, scales = "free") +
  stat_summary(fun = median, geom = "text", aes(label = sprintf("%.3f", after_stat(y))), vjust = -0.8, size =2.5, color = "#FFA500") +
  
  scale_fill_manual(values = c("Responder" = "#810D14FF", "Non-Responder" = "#003C67FF")) +
  labs(x = NULL, y = "Score", title = expression(underline("In-tumor CD8+T"))) +
  theme_pubr() +
  theme(
    # 1. 标题与图片的间距：将 b 设为极小值（比如 2 或 0），就能紧紧贴住图
    plot.title = element_text(hjust = 0.5, size = 9, margin = margin(b = 2)),
    
    # 2. 上下两图的间距：通过 panel.spacing.y 精准控制（设为 0 就是完全贴在一起）
    panel.spacing.y = unit(0.2, "lines"), 
    # 左右两图的间距
    panel.spacing.x = unit(1, "lines"),
    
    # 标签字体设置
    strip.text.x = element_text(size = 8), # 顶部的 Response 标签
    strip.text.y = element_text(size = 8), # 右侧的 Score_Type 标签
    strip.background = element_blank(),
    
    axis.text.x = element_text(angle=45,size = 8),
    axis.text.y = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    legend.position = 'none'
  )

# 4. 添加 P 值连线
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p.adj.signif", 
    tip.length = 0.01,
    size = 3,
    hide.ns = TRUE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}

# 5. 输出 PDF
pdf(file="output/ViolinPlot_CD8T_ExNa_genesetscore.pdf", width = 8/2.54, height = 6/2.54)
print(p)
dev.off()


#杀伤，氧化磷酸化
data_subset <- data %>%
  filter(Score_Type %in% c("Cytotoxicity", "Oxidative phosphorylation")) %>%
  mutate(
    Response = ifelse(grepl("^R\\.", group), "Responder", "Non-Responder"),
    Stage = factor(gsub(".*\\.", "", group), levels = c("Pre", "On", "Post"))
  )
data_subset <- data_subset %>%mutate(Score_Type = ifelse(Score_Type == "Chemokine/Chemokine receptor", "Chemokine/\nChemokine\n receptor",
                                             ifelse(Score_Type == "Activation:Effector function","Activation:\nEffector function",
                                                    ifelse(Score_Type == "Cytokine/Cytokine receptor","Cytokine/\nCytokine receptor",
                                                           ifelse(Score_Type == "Fatty acid metabolism","Fatty acid\n metabolism",
                                                                  ifelse(Score_Type == "Oxidative phosphorylation","Oxidative\n phosphorylation",Score_Type))))))
# 2. 全局统计计算
# 一次性计算出所有 Score_Type 和 Response 组合下的统计结果
stat_result <- data_subset %>%
  group_by(Score_Type, Response) %>%
  wilcox_test(Score_Value ~ Stage, comparisons = list(c("Pre", "On"), c("Pre", "Post"), c("On", "Post"))) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.3) %>%
  add_xy_position(x = "Stage", step.increase = 0.4) # 自动计算坐标

# 3. 单一绘图解决所有问题
p <- ggplot(data_subset, aes(x = Stage, y = Score_Value, fill = Response)) +
  geom_violin(alpha = 0.8, width = 1, lwd = 0.3) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1, lwd = 0.3, fill = "white") +
  # === 核心魔法：二维分面 ===
  # 行 = Score_Type (Naive, Exhaustion)，列 = Response (Responder, Non-Responder)
  facet_grid(Score_Type ~ Response, scales = "free") +
  stat_summary(fun = median, geom = "text", aes(label = sprintf("%.3f", after_stat(y))), vjust = -0.8, size =2.5, color = "#FFA500") +
  
  scale_fill_manual(values = c("Responder" = "#810D14FF", "Non-Responder" = "#003C67FF")) +
  labs(x = NULL, y = "Score", title = expression(underline("In-tumor CD8+T"))) +
  theme_pubr() +
  theme(
    # 1. 标题与图片的间距：将 b 设为极小值（比如 2 或 0），就能紧紧贴住图
    plot.title = element_text(hjust = 0.5, size = 9, margin = margin(b = 2)),
    
    # 2. 上下两图的间距：通过 panel.spacing.y 精准控制（设为 0 就是完全贴在一起）
    panel.spacing.y = unit(0.2, "lines"), 
    # 左右两图的间距
    panel.spacing.x = unit(1, "lines"),
    
    # 标签字体设置
    strip.text.x = element_text(size = 8), # 顶部的 Response 标签
    strip.text.y = element_text(size = 7), # 右侧的 Score_Type 标签
    strip.background = element_blank(),
    
    axis.text.x = element_text(angle=45,size = 8),
    axis.text.y = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    legend.position = 'none'
  )

# 4. 添加 P 值连线
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p.adj.signif", 
    tip.length = 0.01,
    size = 3,
    hide.ns = TRUE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}

# 5. 输出 PDF
pdf(file="output/ViolinPlot_CD8T_CytoOP_genesetscore.pdf", width = 8/2.54, height = 6/2.54)
print(p)
dev.off()



### Ttr
df_Ttr <- read.csv("output/Ttr_cellids.csv")
data1 <- Tcell_seurat_obj@meta.data %>%
  rownames_to_column() %>%
  filter(rowname %in% df_Ttr$cell_id) %>%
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
data1$group <- factor(data1$group, levels = target_order)

pdf(file="output/Violinplot_Ttr_geneset_score_All.pdf",width = 10,height = 15)
ggplot(data1, aes(x = group, y = Score_Value, fill = group)) +
  geom_violin(alpha = 0.8,outlier.shape=NA, width = 0.6) +
  geom_boxplot(alpha = 0.8,outlier.shape=NA,  width = 0.1) +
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
  labs(x = "", y = "Score",title = "In-tumor Ttr")+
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
stat_result <- data %>%
  group_by(Score_Type) %>%
  wilcox_test(Score_Value ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(Score_Type, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.05)
print(tmp)

#耗竭,杀伤，氧化磷酸化
data_subset <- data1 %>%
  filter(Score_Type %in% c("Exhaustion","Cytotoxicity","Oxidative phosphorylation")) %>%
  mutate(
    Response = ifelse(grepl("^R\\.", group), "Responder", "Non-Responder"),
    Stage = factor(gsub(".*\\.", "", group), levels = c("Pre", "On", "Post"))
  )
data_subset <- data_subset %>%mutate(Score_Type = ifelse(Score_Type == "Chemokine/Chemokine receptor", "Chemokine/\nChemokine\n receptor",
                                                         ifelse(Score_Type == "Activation:Effector function","Activation:\nEffector function",
                                                                ifelse(Score_Type == "Cytokine/Cytokine receptor","Cytokine/\nCytokine receptor",
                                                                       ifelse(Score_Type == "Fatty acid metabolism","Fatty acid\n metabolism",
                                                                              ifelse(Score_Type == "Oxidative phosphorylation","Oxidative\n phosphorylation",Score_Type))))))
# 2. 全局统计计算
# 一次性计算出所有 Score_Type 和 Response 组合下的统计结果
stat_result <- data_subset %>%
  group_by(Score_Type, Response) %>%
  wilcox_test(Score_Value ~ Stage, comparisons = list(c("Pre", "On"), c("Pre", "Post"), c("On", "Post"))) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.3) %>%
  add_xy_position(x = "Stage", step.increase = 0.4) # 自动计算坐标

# 3. 单一绘图解决所有问题
p <- ggplot(data_subset, aes(x = Stage, y = Score_Value, fill = Response)) +
  geom_violin(alpha = 0.8, width = 1, lwd = 0.3) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1, lwd = 0.3, fill = "white") +
  # === 核心魔法：二维分面 ===
  # 行 = Score_Type (Naive, Exhaustion)，列 = Response (Responder, Non-Responder)
  facet_grid(Score_Type ~ Response, scales = "free") +
  
  scale_fill_manual(values = c("Responder" = "#810D14FF", "Non-Responder" = "#003C67FF")) +
  labs(x = NULL, y = "Score", title = expression(underline("In-tumor Ttr"))) +
  theme_pubr() +
  stat_summary(fun = median, geom = "text", aes(label = sprintf("%.3f", after_stat(y))), vjust = -0.8, size =2.5, color = "#FFA500") +
  theme(
    # 1. 标题与图片的间距：将 b 设为极小值（比如 2 或 0），就能紧紧贴住图
    plot.title = element_text(hjust = 0.5, size = 9, margin = margin(b = 2)),
    
    # 2. 上下两图的间距：通过 panel.spacing.y 精准控制（设为 0 就是完全贴在一起）
    panel.spacing.y = unit(0.2, "lines"), 
    # 左右两图的间距
    panel.spacing.x = unit(1, "lines"),
    
    # 标签字体设置
    strip.text.x = element_text(size = 8), # 顶部的 Response 标签
    strip.text.y = element_text(size = 7), # 右侧的 Score_Type 标签
    strip.background = element_blank(),
    
    axis.text.x = element_text(angle=45,size = 8),
    axis.text.y = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    legend.position = 'none'
  )

# 4. 添加 P 值连线
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p.adj.signif", 
    tip.length = 0.01,
    size = 3,
    hide.ns = TRUE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}

# 5. 输出 PDF
pdf(file="output/ViolinPlot_Ttr_ExCytoOP_genesetscore.pdf", width = 8/2.54, height = 9/2.54)
print(p)
dev.off()

### 3 克隆相关属性的动态变化-把三个属性按6分类画箱线图以及克隆变化的四分类图 ###
#### CD8+T
gex_tcr_combined <- read.delim("input/gex_tcr_combined_1216.tsv")

## 克隆扩增程度
##Expansion Index = 发生扩增的细胞总数/样本中所有获得TCR序列的细胞总数
in.dat <- gex_tcr_combined %>%
  filter(!is.na(response_mpr),anatomic_site=="tumor",!is.na(clone.id),str_detect(minor_celltype,"CD8")) %>%
  mutate(group=ifelse(response_mpr==1 & treatment_stage=="pre","R.Pre",
               ifelse(response_mpr==1 & treatment_stage=="on","R.On",
               ifelse(response_mpr==1 & treatment_stage=="post","R.Post",
               ifelse(response_mpr==0 & treatment_stage=="pre","NR.Pre",
               ifelse(response_mpr==0 & treatment_stage=="on","NR.On",
               ifelse(response_mpr==0 & treatment_stage=="post","NR.Post",NA)  
                      ))))))    %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=group) %>%
  dplyr::select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
plot_data <- out@cluster.data[-c(1,2,3,4,5,6),] %>%
  mutate(patient=aid) %>%
  mutate(group=majorCluster) %>%
  select(group,patient,expa,gini,NCells) %>%
  mutate(group=factor(group,levels = c("NR.Pre",
                                       "NR.On",
                                       "NR.Post",
                                       "R.Pre",
                                       "R.On",
                                       "R.Post")))

##expa
pdf(file = "output/Boxplot_CD8T_Dynamics_Expa.pdf",width = 6/2.54,height = 4/2.54)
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
  wilcox_test(expa ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.2) %>%
  add_xy_position(x = "group", step.increase = 0.4) # 自动计算坐标
p <- plot_data %>% ggplot(aes(x = group, y = expa)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = .5, width=.5, fill=NA) +
  geom_point(aes(color=group), size=.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) + # 自定义颜色
  labs(x = NULL, y = "STARTRAC-Expa", title = expression(underline("In-tumor CD8+T"))) +
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(angle=45,size=8,vjust=0.75), 
        axis.text.y = element_text(size=8),
        axis.title.y = element_text(size = 8),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 8),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        #plot.margin = margin(t=30, l=10)
  )
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p", 
    tip.length = 0.01,
    size = 3,
    hide.ns = TRUE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}
print(p)
dev.off()

##Gini
pdf(file = "output/Boxplot_CD8T_Dynamics_Gini.pdf",width = 6/2.54,height = 4/2.54)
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
  wilcox_test(gini ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.2) %>%
  add_xy_position(x = "group", step.increase = 0.4) # 自动计算坐标
p <- plot_data %>% ggplot(aes(x = group, y = gini)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = .5, width=.5, fill=NA) +
  geom_point(aes(color=group), size=.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) + # 自定义颜色
  labs(x = NULL, y = "STARTRAC-Gini", title = expression(underline("In-tumor CD8+T"))) +
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(angle=45,size=8,vjust=0.75), 
        axis.text.y = element_text(size=8),
        axis.title.y = element_text(size = 8),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 8),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        #plot.margin = margin(t=30, l=10)
  )
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p.adj.signif", 
    tip.length = 0.01,
    size = 3,
    hide.ns = TRUE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}
print(p)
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
  filter(str_detect(minor_celltype,"CD8"),
         !is.na(response_mpr)) %>%
  # 创建绘图的分组标签
  mutate(group=ifelse(response_mpr==1 & treatment_stage=="pre","R.Pre",
                      ifelse(response_mpr==1 & treatment_stage=="on","R.On",
                             ifelse(response_mpr==1 & treatment_stage=="post","R.Post",
                                    ifelse(response_mpr==0 & treatment_stage=="pre","NR.Pre",
                                           ifelse(response_mpr==0 & treatment_stage=="on","NR.On",
                                                  ifelse(response_mpr==0 & treatment_stage=="post","NR.Post",NA)  
                                           )))))) %>%
  mutate(Stage=str_to_sentence(treatment_stage)) %>%
  mutate(Stage=factor(Stage,levels = c("Pre","On","Post"))) %>% 
  mutate(Response=ifelse(response_mpr==1,"Responder","Non-Responder"))
  
pdf(file = "output/Violinplot_CD8T_Dynamics_Proliferation.pdf",width = 6/2.54,height = 4/2.54)
stat_result <- sample_level_data %>%
  group_by(Response) %>%
  wilcox_test(Proliferation_Score ~ Stage, comparisons = list(c("Pre", "On"), c("Pre", "Post"), c("On", "Post"))) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.05) %>%
  add_xy_position(x = "Stage", step.increase = 0.6) # 自动计算坐标
p <- sample_level_data %>%
  
  ggplot(aes(x = Stage, y = Proliferation_Score,fill = Response)) +
  geom_violin(alpha = 0.8, width = 1, lwd = 0.3) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1, lwd = 0.3, fill = "white") +
  
  scale_fill_manual(values = c("Responder" = "#810D14FF", "Non-Responder" = "#003C67FF")) +
  theme_pubr() +
  facet_grid( ~ Response, scales = "free") +
  stat_summary(fun = median, geom = "text", aes(label = sprintf("%.3f", after_stat(y))), vjust = -0.8, size =2.5, color = "#FFA500") +
  labs(x = NULL, 
       y = "Average Proliferation Score", 
       title = expression(underline("In-tumor Ttr"))) +
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(angle=45,size=6,vjust = 0.75), 
        axis.text.y = element_text(size=6),
        axis.title = element_text(size = 6),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 8),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        #plot.margin = margin(t=30, l=10)
  )
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p.adj.signif", 
    tip.length = 0.01,
    size = 3,
    hide.ns = TRUE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}
print(p)
dev.off()

#### Ttr
gex_tcr_combined <- read.delim("input/gex_tcr_combined_1216.tsv")
df_Ttr <- read.csv("output/Ttr_cellids.csv")

## 克隆扩增程度
##Expansion Index = 发生扩增的细胞总数/样本中所有获得TCR序列的细胞总数
in.dat <- gex_tcr_combined %>%
  filter(!is.na(response_mpr),anatomic_site=="tumor",!is.na(clone.id),cell_id%in%df_Ttr$cell_id) %>%
  mutate(group=ifelse(response_mpr==1 & treatment_stage=="pre","R.Pre",
                      ifelse(response_mpr==1 & treatment_stage=="on","R.On",
                             ifelse(response_mpr==1 & treatment_stage=="post","R.Post",
                                    ifelse(response_mpr==0 & treatment_stage=="pre","NR.Pre",
                                           ifelse(response_mpr==0 & treatment_stage=="on","NR.On",
                                                  ifelse(response_mpr==0 & treatment_stage=="post","NR.Post",NA)  
                                           ))))))    %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=group) %>%
  dplyr::select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
plot_data <- out@cluster.data[-c(1,2,3,4,5,6),] %>%
  mutate(patient=aid) %>%
  mutate(group=majorCluster) %>%
  select(group,patient,expa,gini,NCells) %>%
  mutate(group=factor(group,levels = c("NR.Pre",
                                       "NR.On",
                                       "NR.Post",
                                       "R.Pre",
                                       "R.On",
                                       "R.Post")))

##expa
pdf(file = "output/Boxplot_Ttr_Dynamics_Expa.pdf",width = 6/2.54,height = 4/2.54)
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
  wilcox_test(expa ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.2) %>%
  add_xy_position(x = "group", step.increase = 0.4) # 自动计算坐标
p <- plot_data %>% ggplot(aes(x = group, y = expa)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = .5, width=.5, fill=NA) +
  geom_point(aes(color=group), size=.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) + # 自定义颜色
  labs(x = NULL, y = "STARTRAC-Expa", title = expression(underline("In-tumor Ttr"))) +
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(angle=45,size=8,vjust=0.75), 
        axis.text.y = element_text(size=8),
        axis.title.y = element_text(size = 8),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 8),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        #plot.margin = margin(t=30, l=10)
  )
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p", 
    tip.length = 0.01,
    size = 3,
    hide.ns = FALSE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}
print(p)
dev.off()

##Gini
pdf(file = "output/Boxplot_Ttr_Dynamics_Gini.pdf",width = 6/2.54,height = 4/2.54)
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
  wilcox_test(gini ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.2) %>%
  add_xy_position(x = "group", step.increase = 0.4) # 自动计算坐标
p <- plot_data %>% ggplot(aes(x = group, y = gini)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = .5, width=.5, fill=NA) +
  geom_point(aes(color=group), size=.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) + # 自定义颜色
  labs(x = NULL, y = "STARTRAC-Gini", title = expression(underline("In-tumor Ttr"))) +
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(angle=45,size=8,vjust=0.75), 
        axis.text.y = element_text(size=8),
        axis.title.y = element_text(size = 8),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 8),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        #plot.margin = margin(t=30, l=10)
  )
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p", 
    tip.length = 0.01,
    size = 3,
    hide.ns = FALSE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}
print(p)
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
  filter(cell_id %in% df_Ttr$cell_id,
         !is.na(response_mpr)) %>%
  # 创建绘图的分组标签
  mutate(group=ifelse(response_mpr==1 & treatment_stage=="pre","R.Pre",
                      ifelse(response_mpr==1 & treatment_stage=="on","R.On",
                             ifelse(response_mpr==1 & treatment_stage=="post","R.Post",
                                    ifelse(response_mpr==0 & treatment_stage=="pre","NR.Pre",
                                           ifelse(response_mpr==0 & treatment_stage=="on","NR.On",
                                                  ifelse(response_mpr==0 & treatment_stage=="post","NR.Post",NA)  
                                           )))))) %>%
  mutate(Stage=str_to_sentence(treatment_stage)) %>%
  mutate(Stage=factor(Stage,levels = c("Pre","On","Post"))) %>% 
  mutate(Response=ifelse(response_mpr==1,"Responder","Non-Responder"))

pdf(file = "output/Violinplot_Ttr_Dynamics_Proliferation.pdf",width = 6/2.54,height = 4/2.54)
stat_result <- sample_level_data %>%
  group_by(Response) %>%
  wilcox_test(Proliferation_Score ~ Stage, comparisons = list(c("Pre", "On"), c("Pre", "Post"), c("On", "Post"))) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.05) %>%
  add_xy_position(x = "Stage", step.increase = 0.6) # 自动计算坐标
p <- sample_level_data %>%
  
  ggplot(aes(x = Stage, y = Proliferation_Score,fill = Response)) +
  geom_violin(alpha = 0.8, width = 1, lwd = 0.3) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1, lwd = 0.3, fill = "white") +
  
  scale_fill_manual(values = c("Responder" = "#810D14FF", "Non-Responder" = "#003C67FF")) +
  theme_pubr() +
  facet_grid( ~ Response, scales = "free") +
  stat_summary(fun = median, geom = "text", aes(label = sprintf("%.3f", after_stat(y))), vjust = -0.8, size =2.5, color = "#FFA500") +
  labs(x = NULL, 
       y = "Average Proliferation Score", 
       title = expression(underline("In-tumor Ttr"))) +
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(angle=45,size=6,vjust = 0.75), 
        axis.text.y = element_text(size=6),
        axis.title = element_text(size = 6),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 8),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        #plot.margin = margin(t=30, l=10)
  )
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p.adj.signif", 
    tip.length = 0.01,
    size = 3,
    hide.ns = TRUE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}
print(p)
dev.off()

#################3-2 克隆相关属性的动态变化-克隆变化的四分类图############################

df <- read.delim("input/gex_tcr_combined_1216.tsv")
tTtr_ids <- read.csv("output/Ttr_cellids.csv")$cell_id 

###tTtr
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
      title = paste("Tumor-reactive-like cells", "Clonal Dynamics in Responders", sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.Ttr))"), # 修正标签
      y = expression(Log[10] * "(Proportion(% On./Post Ttr))"), # 修正标签
      size = "Clone Size", 
      color = "Category"
    ) +
    theme_pubr() + 
    guides(color = "none") +
    scale_color_manual(values = my_colors) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "right",
      title = element_text(size=4),
      axis.title = element_text(size = 6),
      axis.text.x = element_text(size=6),
      axis.text.y = element_text(size=6),
      legend.title = element_text(size = 6),      
      legend.text = element_text(size = 5),       
      legend.key.size = unit(0.2, "cm")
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
      axis.title = element_text(size = 6),
      axis.text.x = element_text(size=5),
      axis.text.y = element_text(size=5),
      legend.title = element_text(size = 6),      
      legend.text = element_text(size = 5),       
      legend.key.size = unit(0.2, "cm")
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
      title = paste("Tumor-reactive-like cells", "Clonal Dynamics in Non-Responders", sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.Ttr))"),
      y = expression(Log[10] * "(Proportion(% On./Post Ttr))"),
      size = "Clone Size", 
      color = "Category"
    ) +
    theme_pubr() + 
    guides(color = "none") +
    scale_color_manual(values = my_colors) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "right",
      title = element_text(size=4),
      axis.title = element_text(size = 6),
      axis.text.x = element_text(size=6),
      axis.text.y = element_text(size=6),
      legend.title = element_text(size = 6),      
      legend.text = element_text(size = 5),       
      legend.key.size = unit(0.2, "cm")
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
      axis.title = element_text(size = 6),
      axis.text.x = element_text(size=5),
      axis.text.y = element_text(size=5),
      legend.title = element_text(size = 6),      
      legend.text = element_text(size = 5),       
      legend.key.size = unit(0.2, "cm")
    )
  
  max_size_global <- max(
    max(plot_data$`Pre._clone_size` + plot_data$`On./Post._clone_size`, na.rm = TRUE),
    max(plot_data_nr$`Pre._clone_size` + plot_data_nr$`On./Post._clone_size`, na.rm = TRUE)
  )
  
  p1 <- p1+
    scale_size_continuous(
      limits = c(0, max_size_global), 
      range = c(0.5, 4)  # 这里的 4 可以根据需要调整，控制图中最大的点有多大
    ) 
  p3 <- p3+
    scale_size_continuous(
      limits = c(0, max_size_global), 
      range = c(0.5, 4)  # 这里的 4 可以根据需要调整，控制图中最大的点有多大
    ) 
  # 拼图返回
  final_design <- p1 + p2 + p3 + p4 + plot_layout(ncol=2, guides = "collect")
  return(final_design)
}

# --- 4. 执行并输出 PDF ---
pdf("output/Clonal_Dynamics_Ttr.pdf", width = 10/2.54, height = 8/2.54)

# 仅对 Ttr 执行一次
tryCatch({
  p <- plot_clonal_dynamics("Ttr", in.data)
  if (!is.null(p)) print(p)
}, error = function(e) {
  message(paste("Error plotting Ttr:", e$message))
})

dev.off()
message("PDF 文件已生成！")

#### CD8+T 
in.data <- df %>%
  filter(anatomic_site == "tumor") %>%
  # *** 关键修改：筛选 Ttr ID，并过滤掉无 Clone ID 的细胞 ***
  filter(str_detect(minor_celltype,"CD8"), !is.na(clone.id)) %>%
  # *** 关键修改：将这一组细胞统一命名为 Ttr，方便函数处理 ***
  mutate(minor_celltype = "CD8+T") %>%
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

pdf("output/Clonal_Dynamics_CD8.pdf", width = 10/2.54, height = 8/2.54)

plot_clonal_dynamics1 <- function(current_ct, data_source) {
  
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
      title = paste("In-tumor CD8+T", "Clonal Dynamics in Responders", sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.CD8+T))"), # 修正标签
      y = expression(Log[10] * "(Proportion(% On./Post. CD8+T))"), # 修正标签
      size = "Clone Size", 
      color = "Category"
    ) +
    theme_pubr() + 
    guides(color = "none") +
    scale_color_manual(values = my_colors) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "right",
      title = element_text(size=4),
      axis.title = element_text(size = 6),
      axis.text.x = element_text(size=6),
      axis.text.y = element_text(size=6),
      legend.title = element_text(size = 6),      
      legend.text = element_text(size = 5),       
      legend.key.size = unit(0.2, "cm")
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
      axis.title = element_text(size = 6),
      axis.text.x = element_text(size=5),
      axis.text.y = element_text(size=5),
      legend.title = element_text(size = 6),      
      legend.text = element_text(size = 5),       
      legend.key.size = unit(0.2, "cm")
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
      title = paste("In-tumor CD8+T", "Clonal Dynamics in Non-Responders", sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.CD8+T))"),
      y = expression(Log[10] * "(Proportion(% On./Post. CD8+T))"),
      size = "Clone Size", 
      color = "Category"
    ) +
    theme_pubr() + 
    guides(color = "none") +
    scale_color_manual(values = my_colors) +
    theme(
      plot.title = element_text(hjust = 0.5),
      legend.position = "right",
      title = element_text(size=4),
      axis.title = element_text(size = 6),
      axis.text.x = element_text(size=6),
      axis.text.y = element_text(size=6),
      legend.title = element_text(size = 6),      
      legend.text = element_text(size = 5),       
      legend.key.size = unit(0.2, "cm")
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
      axis.title = element_text(size = 6),
      axis.text.x = element_text(size=5),
      axis.text.y = element_text(size=5),
      legend.title = element_text(size = 6),      
      legend.text = element_text(size = 5),       
      legend.key.size = unit(0.2, "cm")
    )
  
  max_size_global <- max(
    max(plot_data$`Pre._clone_size` + plot_data$`On./Post._clone_size`, na.rm = TRUE),
    max(plot_data_nr$`Pre._clone_size` + plot_data_nr$`On./Post._clone_size`, na.rm = TRUE)
  )
  
  p1 <- p1+
    scale_size_continuous(
      limits = c(0, max_size_global), 
      range = c(0.5, 4)  # 这里的 4 可以根据需要调整，控制图中最大的点有多大
    ) 
  p3 <- p3+
    scale_size_continuous(
      limits = c(0, max_size_global), 
      range = c(0.5, 4)  # 这里的 4 可以根据需要调整，控制图中最大的点有多大
    ) 
  # 拼图返回
  final_design <- p1 + p2 + p3 + p4 + plot_layout(ncol=2, guides = "collect")
  return(final_design)
}
# 仅对 Ttr 执行一次
tryCatch({
  p <- plot_clonal_dynamics1("CD8+T", in.data)
  if (!is.null(p)) print(p)
}, error = function(e) {
  message(paste("Error plotting CD8+T:", e$message))
})

dev.off()
message("PDF 文件已生成！")

##################### 4 on和post阶段PCA分析 ####################################
##CD8+T On
data <- read.csv("output/CD8_On_Treatment_byMPR_PCA_results.csv")

### by response
filename="output/PCA_CD8_On_byResponse.pdf"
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
    title = "Transcriptional Programs \n(On-treatment CD8+T Cells)",
    x = paste0("PC1 (", pc1_var, ")"), 
    y = paste0("PC2 (", pc2_var, ")"),
    fill = "Response",  # 这里最好写 fill，因为你的 geom_point 映射的是 fill
    color = "Response"
  ) +
  
  guides(fill = guide_legend(override.aes = list(size = 1.5)))
print(p)
dev.off()

##CD8+T Post
data <- read.csv("output/CD8_Post_Treatment_byMPR_PCA_results.csv")

### by response
filename="output/PCA_CD8_Post_byResponse.pdf"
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
    legend.position  = c(0.9, 0.9)
  ) +
  
  # C. 【关键】使用 ggsci 自动配色
  scale_fill_jco() +
  scale_color_jco() +
  
  # 6. 标题和轴标签 (使用 paste0 动态拼接方差贡献率)
  labs(
    title = "Transcriptional Programs \n(Post-treatment  CD8+T Cells)",
    x = paste0("PC1 (", pc1_var, ")"), 
    y = paste0("PC2 (", pc2_var, ")"),
    fill = "Response",  # 这里最好写 fill，因为你的 geom_point 映射的是 fill
    color = "Response"
  ) +
  
  guides(fill = guide_legend(override.aes = list(size = 1.5)))
print(p)
dev.off()

### by tissue
filename="output/PCA_CD8_Post_byTissue.pdf"
pdf(file = filename,width = 6/2.54,height = 6/2.54,onefile = F)
# 确保 response 是因子 (CR 在前，NCR 在后)
data$Response <- factor(data$response, levels = c("R", "NR","Unknown"))
data$Tissue <- ifelse(data$sample_group=="op","Tumor","Blood")
# 绘图
pc1_var <- sprintf("%.1f%%", data$PC1_var_ratio[1] * 100)
pc2_var <- sprintf("%.1f%%", data$PC2_var_ratio[1] * 100)

# 2. 绘图代码
p <- ggplot(data, aes(x = PC1, y = PC2, fill = Tissue)) +
  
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
    legend.position  = c(0.9, 0.9)
  ) +
  
  # C. 【关键】使用 ggsci 自动配色
  scale_fill_jco() +
  scale_color_jco() +
  
  # 6. 标题和轴标签 (使用 paste0 动态拼接方差贡献率)
  labs(
    title = "Transcriptional Programs \n(Post-treatment  CD8+T Cells)",
    x = paste0("PC1 (", pc1_var, ")"), 
    y = paste0("PC2 (", pc2_var, ")"),
    fill = "Tissue",  # 这里最好写 fill，因为你的 geom_point 映射的是 fill
    color = "Tissue"
  ) +
  
  guides(fill = guide_legend(override.aes = list(size = 1.5)))
print(p)
dev.off()


### Ttr On
data <- read.csv("output/Ttr_On_Treatment_PCA_results.csv")
filename="output/PCA_Ttr_On_byResponse.pdf"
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
    legend.position  = c(0.8, 0.3)
  ) +
  
  # C. 【关键】使用 ggsci 自动配色
  scale_fill_jco() +
  scale_color_jco() +
  
  # 6. 标题和轴标签 (使用 paste0 动态拼接方差贡献率)
  labs(
    title = "Transcriptional Programs \n(On-treatment tTtr Cells)",
    x = paste0("PC1 (", pc1_var, ")"), 
    y = paste0("PC2 (", pc2_var, ")"),
    fill = "Response",  # 这里最好写 fill，因为你的 geom_point 映射的是 fill
    color = "Response"
  ) +
  
  guides(fill = guide_legend(override.aes = list(size = 1.5)))
print(p)
dev.off()

### Ttr Post
data <- read.csv("output/Ttr_Post_Treatment_PCA_results.csv")
filename="output/PCA_Ttr_Post_byResponse.pdf"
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
    legend.position  = c(0.3, 0.8)
  ) +
  
  # C. 【关键】使用 ggsci 自动配色
  scale_fill_jco() +
  scale_color_jco() +
  
  # 6. 标题和轴标签 (使用 paste0 动态拼接方差贡献率)
  labs(
    title = "Transcriptional Programs \n(Post-treatment tTtr Cells)",
    x = paste0("PC1 (", pc1_var, ")"), 
    y = paste0("PC2 (", pc2_var, ")"),
    fill = "Response",  # 这里最好写 fill，因为你的 geom_point 映射的是 fill
    color = "Response"
  ) +
  
  guides(fill = guide_legend(override.aes = list(size = 1.5)))
print(p)
dev.off()


