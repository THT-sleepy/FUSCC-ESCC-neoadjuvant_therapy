#####目录
##1 把T细胞的h5ad文件转换为Seurat对象
##2 Ttr pre/on/post R_vs_NR DEG
##3 overall/pre/on/post Ttr vs 非肿瘤特异性Tem/Teff DEG

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")
.libPaths(c('~/R/x86_64-pc-linux-gnu-library/4.4',
            '/refdir/Rlib',
            '/usr/local/lib/R/library',
            '~/R/x86_64-pc-linux-gnu-library/4.4'))


##### loading pkgs
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(tibble) # 用于 rownames_to_column
library(readr)
library(tidyr)

#############################################################################
# Part 1. 把T细胞的h5ad文件转换为Seurat对象
#############################################################################
library(sceasy)
library(reticulate)
# 2. 【关键】指定 Python 环境
use_condaenv("sc_infercnv")

# =======================================================
# 3. 执行转换 (传入内存中的对象)
# =======================================================
sceasy::convertFormat(
  obj = "RData/Tcell.h5ad", ##真的坑，这个obj参数需要给他文件路径而不是obj 
  from = "anndata",
  to = "seurat",
  outFile = "RData/Tcell.rds"
)

# 4. 检查是否转换成功
Tcell_seurat_obj <- readRDS("RData/Tcell.rds")
print(Tcell_seurat_obj)

##先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)

#############################################################################
# Part 2. Ttr pre/on/post R_vs_NR DEG
#############################################################################
tTtr_cellids=read.csv("output/tumorTtr_cellids.csv") #tTtr的细胞id
df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
wlh_db <- read_csv("input/王凌华泛癌T-CD8T功能基因.csv", show_col_types = FALSE) #王凌华的CD8T基因分类
wlh_long <- wlh_db %>%
  pivot_longer(everything(), names_to = "WLH__CD8T_anno", values_to = "gene") %>%
  filter(!is.na(gene)) %>%  # 去除空值
  distinct(gene, .keep_all = TRUE) %>% # 去重：如果一个基因属于多个分类，这里默认保留第一个。
  filter(!(WLH__CD8T_anno %in% c("NFKB Signaling",
                                 "Stress response",
                                 "MAPK Signaling",
                                 "Oxidative phosphorylation",
                                 "Glycolysis",
                                 "Fatty acid metabolism",
                                 "TCR Signaling"
                                 )),
          !(gene %in% c("NR4A1","BATF","JUND","CTSA","CTSW","CCL3"))
           ) #去除一些不那么重要的和功能不太明确的基因

### 1. 添加 Metadata (MPR 和 Stage)
# A. 添加 MPR 信息
Tcell_seurat_obj$MPR <- df_clin$MPR[match(Tcell_seurat_obj$patient_id, df_clin$patient_id)]

# B. 添加 Stage 信息
meta_data <- Tcell_seurat_obj@meta.data
meta_data$Stage <- dplyr::case_when(
  grepl("preC1", meta_data$sample) ~ "pre",
  grepl("preC2", meta_data$sample) ~ "on",
  grepl("op", meta_data$sample) ~ "post",
  TRUE ~ NA_character_ # 如果都不匹配，设为 NA
)
Tcell_seurat_obj$Stage <- meta_data$Stage

### 2. 取出子集 (MPR不为NA & 在tTtr列表中 & Stage为pre)
target_cells <- as.character(tTtr_cellids$cell_id)
sub_seurat <- subset(
  x = Tcell_seurat_obj,
  cells = target_cells,
  subset = (!is.na(MPR)) & (Stage == "pre")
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
  labs(title = "Baseline: Ttr-like cells") +
  # 主题设置 (保留你的原代码)
  theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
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


###保存用于附表的csv文件
df_to_save <- de_results_annotated %>%
  mutate(gene=rowname,function_anno=WLH__CD8T_anno,`pct.MPR`=`pct.1`,`pct.Non-MPR`=`pct.2`) %>%
  filter(p_val_adj<0.05) %>%
  dplyr::select(gene,function_anno,p_val,avg_log2FC,pct.MPR,`pct.Non-MPR`,p_val_adj)
write.csv(df_to_save,file = "output/TableS_Ttr_RvsNR_pre_deg.csv",row.names = F,quote = F)

###结果解释
if(0){
  '''
##Pre-treatment CD8+ T Cell States: "Exhausted Residents" vs. "Newly Recruited Effectors"
Our comparative analysis of baseline tumor-infiltrating CD8+ T cells revealed that 
clinical response to neoadjuvant immunotherapy is largely dictated by the pre-existing 
differentiation and residency status of T cells. 
We identified two distinct T cell archetypes distinguishing Non-MPR (non-responders) from MPR (responders) patients.
1. Exhaustion and Differentiation Status: 
Terminal vs. Precursor 
First, we observed a profound divergence in T cell exhaustion and differentiation trajectories.Non-MPR (Deep Exhaustion): 
T cells from non-responders exhibited a classic 
terminally exhausted phenotype, characterized by the significant upregulation of inhibitory checkpoints (HAVCR2, LAG3, 
-ENTPD1, CTLA4) and CXCL13. While these cells expressed high levels of the cytotoxic molecule GZMB, this likely reflects 
a late-differentiated state rather than functional superiority. Previous studies have established that GZMB expression, 
in the absence of proliferative potential, is a hallmark of terminally differentiated effector-memory or exhausted T cells 
that have lost stem-like properties [Ref 1]. Furthermore, the upregulation of transcription factors such as JUND and BATF 
in this group, despite their roles in T cell activation, is consistent with their involvement in driving the exhaustion 
program and reinforcing the dysfunction of chronically stimulated T cells [Ref 2].
MPR (Early/Plastic State): In contrast, T cells from responders were enriched for GZMK, a marker specifically associated 
with precursor exhausted or transitional memory T cells that retain self-renewal capacity and responsiveness to PD-1 
blockade [Ref 3]. Supporting this "younger" phenotype, MPR-associated T cells exclusively upregulated CD69. While CD69 
is often associated with residency, in the absence of ZNF683 (Hobit) and ITGAE (CD103), it serves as a canonical marker 
of recent antigen encounter and early activation [Ref 4]. This profile suggests that the T cell pool in responders 
comprises "freshly armed" effectors that have not yet succumbed to irreversible dysfunction.
2. Residency and Microenvironmental Dwell Time: Long-term Residents vs. Recent Immigrants 
Second, the transcriptional signatures provided insight into the "dwell time" of T cells within the tumor microenvironment (TME).
Non-MPR (Long-term Entrapment): 
T cells in non-responders highly expressed ZNF683 (Hobit), the master regulator of tissue residency, and CXCL13, suggesting 
these cells have engaged in prolonged interactions with the TME. Crucially, the concurrent upregulation of IL2RB (CD122) 
in this group points to a reliance on IL-15 signaling—a cytokine typically supplied by stromal and epithelial cells to maintain 
long-lived resident memory T cells (Trm) [Ref 5]. Additionally, the high expression of chemokines like CCL3 further indicates a 
chronic inflammatory state associated with long-term retention. Collectively, these markers depict a population of "veteran" T 
cells that have been entrapped in the TME for an extended period, relying on stromal support (IL-15) for survival.
MPR (Recent Recruitment): Conversely, T cells from responders were characterized by high expression of CXCR4. As a chemokine 
receptor critical for lymphocyte trafficking and homing, CXCR4 upregulation implies that these T cells retain migratory potential 
and may have been recently recruited from the periphery or lymph nodes [Ref 6]. This supports the notion that they are "recent 
immigrants" to the tumor site, possessing the vitality required for an effective anti-tumor response upon checkpoint blockade.
Summary: In essence, the pre-treatment TME of non-responders is dominated by "weary veterans"—long-term resident T cells that 
are deeply exhausted and dependent on homeostatic maintenance signals. In contrast, responders are equipped with "energetic 
recruits"—recently infiltrated, early-differentiated T cells that retain plasticity and migration capacity, forming the cellular 
substrate for successful immunotherapy.
还要加上对IFN Response的讨论

Suggested References (文献指引)
[Ref 1] GZMB vs GZMK in Differentiation:
Sassone-Corsi et al., "GZMK+ CD8+ T cells: A distinct subset..." (Immunology related)
Zhang et al., Nature 2018 (Pan-cancer T cell atlas): Explicitly defines GZMK+ as "Pre-exhausted/Transitional" and GZMB+ often appearing in Terminal Tex.
[Ref 2] JUND/BATF in Exhaustion:
Kurachi et al., Nature Immunology 2014: Discusses BATF as a key driver of exhaustion.
Wherry et al. papers on AP-1 family (JUND) in exhaustion.
[Ref 3] GZMK as Precursor/Plastic:
Miller et al., Nature Immunology 2019: "Subsets of exhausted CD8+ T cells differentially mediate tumor control..." (Highlights the stem-like role of GZMK+ cells).
[Ref 4] CD69 as Early Activation:
Cibrián & Sánchez-Madrid, 2017: Review on CD69 function (Early activation vs Retention).
[Ref 5] IL2RB/IL-15 & Residency:
Mackay et al., Science 2013: "The developmental pathway for CD103+CD8+ tissue-resident memory T cells..." (Establishes IL-15 dependence).
[Ref 6] CXCR4 & Migration:
General immunology textbooks or reviews on CXCL12-CXCR4 axis in lymphocyte homing.
  '''
}



















obj = cd8_blood_obj
Idents(obj) = obj$Ttr
de_blood_cd8_Ttr_nonTtr =FindMarkers(obj, `ident.1` = 'Ttr', `ident.2` = 'Non-Ttr',logfc.threshold = 0, test.use = 't')

### Plot

de_blood_cd8_Ttr_nonTtr %>% 
  ggplot() + 
  theme_pubr() +
  xlab('Log2(fold change)') + 
  ylab('-Log10 (adj. P value)') +
  geom_point(aes(x=avg_log2FC, y = -log10(p_val_adj), 
                 color = abs(avg_log2FC) > 0 & p_val_adj <=0.05), size=1) + 
  scale_color_manual(values = c('grey', '#BD4739'), name='') + 
  geom_text_repel(aes(x=avg_log2FC, y = -log10(p_val_adj), label=rowname), 
                  size=7, max.overlaps=20, fontface = "italic") +
  theme(strip.text.x = element_text(size = 18),
        strip.background =element_rect(fill='white', color = 'black', size = 1), 
        axis.text.x = element_text(size=20, angle = 0, hjust = .5),
        axis.text.y = element_text(size=20),
        axis.title = element_text(size = 20),
        axis.line = element_line(size = .8),
        legend.position = 'none',
        legend.key.size = unit(1.4,'line'),
        legend.text = element_text(size = 13),
        legend.title = element_text(size = 15, face = 'bold'),
        plot.margin = margin(t=10, l=10,r=10)) +
  guides(colour = guide_legend(override.aes = list(size=3, alpha = 1)))