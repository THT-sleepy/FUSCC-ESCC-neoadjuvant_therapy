### 此脚本主要是对比基线R和NR的CD8T的差异
### 2/5/2026 THT

##目录
### 1-0 基线两组CD8T浸润比例-在上一个part已经有结果，无明显差异，甚至NR组中位数更高
### 2-1 基线两组的转录组差异-火山图
### 2-2 基线两组的转录组差异-打分箱线图+热图
### 2-3 基线两组的转录组差异-PCA分析
### 3-1 两组TCR组库的差异-克隆扩增程度 (Clonal Expansion) 与多样性
### 3-2 两组TCR组库的差异-克隆大小与表型连续性的相关分析
### 4-1 转录因子调控网络分析 (SCENIC)
### 5-1 单细胞通讯分析 (Cell-Cell Communication)-不用在这一步做,后面如果Ttr有差异再做(CellPhoneDB+NicheNet)
### 6-1 PDCD1的表达

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

##### loading pkgs
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(tibble) # 用于 rownames_to_column
library(readr)
library(tidyr)
library(stringr)
library(Startrac) 
library("tictoc")
library(data.table) ##startrac对##startrac版本有要求，必须是1.16.2
library(extremevalues)
library(UCell)
library(patchwork)
library(SCENIC)
library(SCopeLoomR)
library(pheatmap) 
library(ggsci)
library(reticulate)
####################### 2-1 基线两组的转录组差异-火山图 #############################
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

df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
wlh_long <- wlh_db %>%
  pivot_longer(everything(), names_to = "WLH__CD8T_anno", values_to = "gene") %>%
  filter(!is.na(gene)) %>%  # 去除空值
  distinct(gene, .keep_all = TRUE) # 去重：如果一个基因属于多个分类，这里默认保留第一个。

### 1. 添加 Metadata (patient_id,MPR 和 Stage)
Tcell_seurat_obj$patient_id <- sub(".*_", "",Tcell_seurat_obj$sample)
## 有几个patient_id不对，要修正下
replacements <- c(
  '2284071' = '2284017',
  '2306458' = '2306548',
  '2282682' = '2286282'
)
Tcell_seurat_obj$patient_id<- ifelse(Tcell_seurat_obj$patient_id %in% names(replacements), replacements[Tcell_seurat_obj$patient_id], Tcell_seurat_obj$patient_id)

# A. 添加 MPR 信息
Tcell_seurat_obj$MPR <- df_clin$MPR[match(Tcell_seurat_obj$patient_id, df_clin$patient_id)]

# B. 添加 Stage 信息
meta_data <- Tcell_seurat_obj@meta.data
meta_data$Stage <- dplyr::case_when(
  grepl("preC1", meta_data$sample) ~ "Pre",
  grepl("preC2", meta_data$sample) ~ "On",
  grepl("op", meta_data$sample) ~ "Post",
  TRUE ~ NA_character_ # 如果都不匹配，设为 NA
)
Tcell_seurat_obj$Stage <- meta_data$Stage

## CD8T pre R_vs_NR DEG
if(1){
  ### 2. 取出子集 (肿瘤内，MPR不为NA  & Stage为pre)
  sub_seurat <- subset(
    x = Tcell_seurat_obj,
    subset = (!is.na(MPR)) & (Stage == "Pre") & (!grepl("pbmc", sample, ignore.case = TRUE))
  )
  
  # 检查一下提取后的细胞数
  print(paste("子集细胞数量:", ncol(sub_seurat)))
  print(table(sub_seurat$MPR)) # 查看两组细胞数量
  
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
  
  Idents(sub_seurat_filtered) <- "MPR"
  
  ### 3. 差异基因分析 (MPR==1 vs MPR==0)
  
  # 设置默认的一份为 MPR
  Idents(sub_seurat_filtered) <- "MPR"
  # ident.1 是实验组(Responders, 1), ident.2 是对照组(Non-responders, 0)
  # test.use = 't' (t-test)
  # logfc.threshold = 0 (为了画图保留所有基因，如果只要显著基因可设为 0.25)
  de_results <- FindMarkers(
    sub_seurat_filtered, 
    ident.1 = "1",  # MPR == 1
    ident.2 = "0",  # MPR == 0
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
  top3_ifn <- get_top_genes(de_results_annotated, "IFN Response", 3)
  top3_activation <- get_top_genes(de_results_annotated, "Activation:Effector function", 3)
  de_results_final <- de_results_annotated %>%
    mutate(label_gene = ifelse(!is.na(WLH__CD8T_anno),label_gene, NA)) %>%
    mutate(label_gene = case_when(
      # 情况 A: 是 IFN Response 且 不在 Top 3 -> 去掉
      (WLH__CD8T_anno == "IFN Response") & !(rowname %in% top3_ifn) ~ NA_character_,
      
      # 情况 B: 是 Activation 且 不在 Top 3 -> 去掉
      (WLH__CD8T_anno == "Activation:Effector function") & !(rowname %in% top3_activation) ~ NA_character_,
      
      # 情况 C: 其他保持原样
      TRUE ~ label_gene
    ))
  
  
  
  #write.csv(de_results,file = "output/Ttr_RvsNR_pre_deg.csv",row.names = F,quote = F)
  pdf(file="output/Vocaloplot_BaselineCD8+T_RvsNR.pdf",width = 8,height = 6)
  ggplot(de_results_final) + 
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
    labs(title = "Baseline: In-tumor CD8+T cells") +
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
}


####################### 2-2 基线两组的转录组差异-打分箱线图 ####################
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

data <- Tcell_seurat_obj@meta.data %>%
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
  # --- 修改点 1：保留 sample 列以供后续聚合 ---
  dplyr::select(sample,Stage,Response,group, all_of(score_columns)) %>%
  
  # --- 宽变长 ---
  pivot_longer(
    cols = all_of(score_columns), 
    names_to = "Score_Type", 
    values_to = "Score_Value"
  ) %>%
  mutate(Score_Type = str_remove(Score_Type, "_UCell"))


### 箱线图
# 3. 设置因子顺序 (保证横坐标是从 NR.Pre 到 R.Post)
data1 <- data %>%
  filter(group %in% c("NR.Pre","R.Pre"))
target_order <- c("NR.Pre","R.Pre")
data1$group <- factor(data$group, levels = target_order)

## 看一下所有的基因集
pdf(file="output/Violinplot_CD8T_geneset_score_Baseline.pdf",width = 10/2.54,height = 8/2.54)
data1 <- data1 %>%mutate(Score_Type = ifelse(Score_Type == "Chemokine/Chemokine receptor", "Chemokine/\nChemokine\n receptor",
                                    ifelse(Score_Type == "Activation:Effector function","Activation:\nEffector function",
                                    ifelse(Score_Type == "Cytokine/Cytokine receptor","Cytokine/\nCytokine receptor",
                                    ifelse(Score_Type == "Fatty acid metabolism","Fatty acid\n metabolism",
                                    ifelse(Score_Type == "Oxidative phosphorylation","Oxidative\n phosphorylation",Score_Type))))))
my_comparisons <- list(
  c("NR.Pre", "R.Pre")
)
ggplot(data1 %>% filter(Score_Type!="Stress response"), aes(x = group, y = Score_Value, fill = group)) +
  geom_violin(alpha = 0.8, outlier.shape = NA, width = 0.6,lwd = 0.2) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1,lwd = 0.2) +
  facet_wrap(Score_Type ~ ., ncol = 5, scales = "free_y")+
  theme_pubr() +
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", # 组学数据通常非正态，建议用 wilcox
                     label = "p.signif",
                     size=1,
                     vjust = -0.5) +
  stat_summary(
    fun = median,               # 计算统计量：中位数
    geom = "text",              # 几何形状：文本
    aes(label = sprintf("%.3f", after_stat(y))), # label显示y值，保留3位小数
    vjust = -0.8,               # 垂直调整：负数代表向上移动，正数向下
    size = 1.5,                 # 文字大小
    color = "#FFA500",            # 文字颜色
    position = position_dodge(0.9) # 确保对齐
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.4)))+
  scale_fill_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                               "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                               "R.On"="#A73030FF","R.Post"="#810D14FF"
  ))+
  labs(x = "", y = "Score",title = "In Tumor CD8+T")+
  theme(strip.text.x = element_text(size = 4,face = "bold"),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=4),
        axis.text.y = element_text(size=4),
        axis.title = element_text(size = 6),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 9),
        legend.position = 'none',
        plot.margin = margin(t=30, l=10)
  )

dev.off()

if(0){
#耗竭，抗凋亡和Naive，Anergy
data_subset <- data %>%
  filter(Score_Type %in% c("Anergy","Exhaustion","Cytotoxicity")) %>%
  mutate(Score_Type=factor(Score_Type,levels=c("Anergy","Exhaustion","Anti-apoptosis","Naive","Cytotoxicity")))
my_comparisons <- list(
  c("NR.Pre", "R.Pre")
)
sample_data_subset <- data_subset %>%
  group_by(sample, group, Score_Type) %>%
  summarise(
    Score_Value = mean(Score_Value, na.rm = TRUE), # 聚合后的列名保持为 Score_Value 方便后续绘图代码直接运行
    .groups = "drop"
  )
pdf(file="output/Violinplot_CD8T_geneset_score_Baseline.pdf",width = 8/2.4,height = 8/2.4)
ggplot(data_subset, aes(x = group, y = Score_Value, fill = group)) +
  geom_violin(alpha = 0.8, outlier.shape = NA, width = 0.6) +
  geom_boxplot(alpha = 0.8, outlier.shape = NA, width = 0.1) +
  facet_wrap(Score_Type ~ ., nrow = 1, scales = "free_y")+
  theme_pubr() +
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", # 组学数据通常非正态，建议用 wilcox
                     label = "p.format",
                     size=2,
                     vjust = -0.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35)))+
  scale_fill_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                               "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                               "R.On"="#A73030FF","R.Post"="#810D14FF"
  ))+
  labs(x = "", y = "Score",title = "In-tumor CD8+T")+
  theme(strip.text.x = element_text(size = 11),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=8),
        axis.text.y = element_text(size=8),
        axis.title = element_text(size = 10),
        axis.line = element_line(size = .5),
        plot.title = element_text(hjust = 0.5,size = 13),
        legend.position = 'none',
        plot.margin = margin(t=30, l=10)
  )
#dev.off()
}

### 气泡图
stats_df <- data %>%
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
pdf("output/bubbleplot_CD8T基因集.pdf", width = 6/2.54, height = 8/2.54)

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




################# 2-3 基线两组的转录组差异-PCA分析 ###########################
data <- read.csv("output/CD8_Pre_Baseline_byMPR_PCA_results.csv")

### by response
filename="output/PCA_CD8_Baseline_byResponse.pdf"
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
    title = "Transcriptional Programs \n(Baseline CD8+T Cells)",
    x = paste0("PC1 (", pc1_var, ")"), 
    y = paste0("PC2 (", pc2_var, ")"),
    fill = "Response",  # 这里最好写 fill，因为你的 geom_point 映射的是 fill
    color = "Response"
  ) +
  
  guides(fill = guide_legend(override.aes = list(size = 1.5)))
print(p)
dev.off()


### 3-1 两组TCR组库的差异-克隆扩增程度 (Clonal Expansion) 与多样性
##loading files
gex_tcr_combined <- read.delim("input/gex_tcr_combined_1216.tsv")

## 克隆扩增程度+proliferation
############################Pre R#################################
## 克隆扩增程度
##Expansion Index = 发生扩增的细胞总数/样本中所有获得TCR序列的细胞总数
in.dat <- gex_tcr_combined %>%
  filter(!is.na(response_mpr),str_detect(minor_celltype,"CD8")) %>%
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
pdf(file = "output/Boxplot_CD8T_Baseline_Expa.pdf",width = 4/2.54,height = 4/2.54)
PreR %>% ggplot(aes(x = group, y = expa)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = .5, width=.5, fill=NA) +
  geom_point(aes(color=group), size=.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr()+
  
  stat_compare_means(comparisons = my_comparisons, 
                     method = "wilcox.test", 
                     label = "p.format",
                     size=2,
                     vjust = -0.5,
                     label.y = 0.28,
                     ) + # 显示数值，如 p = 0.032
  
  # 5. 美化主题
  theme_pubr() + 
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35)))+
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) + # 自定义颜色
  labs(x = NULL, y = "STARTRAC-Expa", title = expression(underline("In-tumor CD8+T"))) +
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
  filter(middle_celltype == "CD8+T",
         treatment_stage == "pre",
         anatomic_site == "tumor",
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
pdf(file = "output/Boxplot_CD8T_Baseline_Proliferation.pdf",width = 4/2.54,height = 4/2.54)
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
       title = expression(underline("In-tumor CD8+T"))) +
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
  filter(!is.na(response_mpr),str_detect(minor_celltype,"CD8")) %>%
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
pdf(file = "output/Boxplot_CD8T_Baseline_Gini.pdf",width = 4/2.54,height = 4/2.54)
PreR %>% ggplot(aes(x = group, y = gini)) +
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
  labs(x = NULL, y = "STARTRAC-Gini", title = expression(underline("In-tumor CD8+T"))) +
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

################# 3-2 两组TCR组库的差异-克隆大小与表型连续性的相关分析 #########
### 先打分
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

gex_tcr_combined <- read.delim("input/gex_tcr_combined_1216.tsv")

#提取 Seurat 对象的 metadata
# 假设 Seurat 的 row.names(metadata) 就是细胞 ID
metadata_full <- Tcell_seurat_obj@meta.data

#准备需要合并的子集（保留第 8 列及之后的所有列，并添加一个 cell_id 列用于匹配）
# 我们需要把 row.names 转换成一列，方便和 gex_tcr_combined 合并
metadata_to_join <- metadata_full[, 8:ncol(metadata_full), drop = FALSE]
metadata_to_join$cell_id <- rownames(metadata_to_join)

#将 metadata 整合到 gex_tcr_combined 中
# 使用 left_join，以 gex_tcr_combined 为主表
data <- gex_tcr_combined %>%
  left_join(metadata_to_join, by = "cell_id") %>%
  filter(!is.na(clone.id),!is.na(response_mpr),middle_celltype=="CD8+T",anatomic_site=="tumor",treatment_stage=="pre") %>%
  group_by(clone.id,response_mpr) %>% # 请将 clonotype_id 替换为你表中实际的克隆ID列名
  summarise(
    mean_Exhaustion = mean(Exhaustion_UCell, na.rm = TRUE),
    mean_Cytotoxicity = mean(Cytotoxicity_UCell, na.rm = TRUE),
    # 这里的 clone_size 如果每一行都一样，取 mean 或 unique 即可
    clone_size = unique(clone_size) 
  ) %>%
  ungroup()
##MPR 相关性
cor_test <- cor.test(data[data$response_mpr==1,]$clone_size, 
                     data[data$response_mpr==1,]$mean_Exhaustion, 
                     method = "spearman")
print(paste("Spearman Correlation:", cor_test$estimate)) #0.06
print(paste("P-value:", cor_test$p.value)) #0.006

cor_test <- cor.test(data[data$response_mpr==1,]$clone_size, 
                     data[data$response_mpr==1,]$mean_Cytotoxicity, 
                     method = "spearman")
print(paste("Spearman Correlation:", cor_test$estimate)) #0.15
print(paste("P-value:", cor_test$p.value)) #1.4286329006779e-11
##Non-MPR 相关性
cor_test <- cor.test(data[data$response_mpr==0,]$clone_size, 
                     data[data$response_mpr==0,]$mean_Exhaustion, 
                     method = "spearman")
print(paste("Spearman Correlation:", cor_test$estimate)) #0.058
print(paste("P-value:", cor_test$p.value)) #0.013

cor_test <- cor.test(data[data$response_mpr==0,]$clone_size, 
                     data[data$response_mpr==0,]$mean_Cytotoxicity, 
                     method = "spearman")
print(paste("Spearman Correlation:", cor_test$estimate)) #0.12
print(paste("P-value:", cor_test$p.value)) #4.64885989270329e-07

plot_data <- data %>%
  mutate(Group = ifelse(response_mpr == 1, "Baseline in-tumor\n CD8+T-R", "Baseline in-tumor\n CD8+T-NR"))

# 2. 定义绘图函数以减少重复代码
plot_cor <- function(df, y_var, y_label, color) {
  ggplot(df, aes_string(x = "clone_size", y = y_var)) +
    geom_point(size=0.2,alpha = 0.4, color = color) +
    geom_smooth(linewidth = 0.25,method = "lm", color = "black", se = TRUE) +
    stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top",size = 2) + # 自动标注 R 和 P
    scale_x_log10() + # 克隆大小通常建议 log 转换，否则点会挤在左侧
    facet_wrap(~Group) +
    labs(x = "Clone Size", y = y_label) +
    theme_pubr() +
    theme(
      strip.background = element_rect(fill = "white",color = "white"),
      axis.title = element_text(size = 5),       # 轴标题（X和Y轴）
      axis.text = element_text(size = 4),        # 刻度标签
      strip.text = element_text(size = 5),       # 分面标题 (MPR/Non-MPR)
      panel.grid.major = element_line(size = 0.2), # 细化背景网格线
      panel.grid.minor = element_blank()
    )
}
p1 <- plot_cor(plot_data, "mean_Exhaustion", "Average Exhaustion Score", "#CD534CFF")
p2 <- plot_cor(plot_data, "mean_Cytotoxicity", "Average Cytotoxicity Score", "#003C67FF")
pdf("output/dotplot_Baseline_clonesize与耗竭或杀伤相关性.pdf",width = 6/2.54,height = 6/2.54)
p1 / p2
dev.off()

##################### 4-1 转录因子调控网络分析 (SCENIC) #########################
Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds")
df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
Tcell_seurat_obj$patient_id <- sub(".*_", "",Tcell_seurat_obj$sample)
## 有几个patient_id不对，要修正下
replacements <- c(
  '2284071' = '2284017',
  '2306458' = '2306548',
  '2282682' = '2286282'
)
Tcell_seurat_obj$patient_id<- ifelse(Tcell_seurat_obj$patient_id %in% names(replacements), replacements[Tcell_seurat_obj$patient_id], Tcell_seurat_obj$patient_id)

# A. 添加 MPR 信息
Tcell_seurat_obj$MPR <- df_clin$MPR[match(Tcell_seurat_obj$patient_id, df_clin$patient_id)]

# B. 添加 Stage 信息
meta_data <- Tcell_seurat_obj@meta.data
meta_data$Stage <- dplyr::case_when(
  grepl("preC1", meta_data$sample) ~ "Pre",
  grepl("preC2", meta_data$sample) ~ "On",
  grepl("op", meta_data$sample) ~ "Post",
  TRUE ~ NA_character_ # 如果都不匹配，设为 NA
)
Tcell_seurat_obj$Stage <- meta_data$Stage
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  subset = (!is.na(MPR)) & (Stage == "Pre") & (!grepl("pbmc", sample, ignore.case = TRUE))
)
write.csv(t(as.matrix(sub_seurat@assays$RNA@counts)),file = "RData/CD8_gex.csv")

scenicLoomPath='CD8T_作为整体分析/CD8_Baseline_SCENIC.loom'
loom <- open_loom(scenicLoomPath)
# Read information from loom file: 
regulons_incidMat <- get_regulons(loom, column.attr.name="Regulons")
regulons <- regulonsToGeneLists(regulons_incidMat)
regulonAUC <- get_regulons_AUC(loom, column.attr.name="RegulonsAUC") 

#矩阵标准化与极值截断
n <- getAUC(regulonAUC)
n_scaled <- t(scale(t(n)))
n_scaled[n_scaled > 2] <- 2
n_scaled[n_scaled < -2] <- -2

ac <- data.frame(MPR_Status = sub_seurat$MPR)
rownames(ac) <- colnames(n_scaled)

# 对注释进行排序，这样热图里的细胞会按 MPR 状态整齐排列
ac <- ac[order(ac$MPR_Status), , drop = FALSE]
n_scaled <- n_scaled[, rownames(ac)]

# 计算 MPR 组和 non-MPR 组的平均 AUC 值
group_means <- sapply(unique(ac$MPR_Status), function(g) {
  rowMeans(n_scaled[, ac$MPR_Status == g])
})

# 计算两组间的绝对差值，挑选差值最大的前 30 个 TF
diff_tf <- abs(group_means[, 1] - group_means[, 2])
top_tfs <- names(sort(diff_tf, decreasing = TRUE))[1:30]

# 提取这些 TF 的矩阵内容
cg_n <- n_scaled[top_tfs, ]

# 绘制热图并保存
pheatmap(cg_n,
         show_colnames = FALSE, 
         show_rownames = TRUE,
         cluster_cols = FALSE, # 因为我们已经按 MPR 排序了，这里设为 FALSE
         annotation_col = ac,
         main = "Top 30 Differential Regulons by MPR Status",
         color = colorRampPalette(c("blue", "white", "red"))(100),
         filename = "output/heatmap_BaselineCD8T_Regulon_Heatmap.png",
         width = 10, height = 8)




