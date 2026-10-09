#---- Figure 1 ----#
setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

## Library and data loading

library(data.table)
library(dplyr)
library(tidyr)
library(Seurat)
library(ggpubr)
library(ggplot2)
library(tidydr)
library(stringr)
library(ggsci)
library(rstatix)
library(ComplexHeatmap)


cd8t_subtype_col <- c(
  "CD8_c01_Tem/Teff_CXCR4"= '#F2D7D0',
  "CD8_c02_Tem/Teff_CCL5"= '#E8A7BA',
  "CD8_c03_Tex_CXCL13"='#8A7FA0',
  "CD8_c04_Tex_GNLY"= '#F4EFA9',
  "CD8_c05_Tex_IFNG"= '#E77772',
  "CD8_c06_T_IL7R"= '#4D4199',
  "CD8_c07_Temra_FGFBP2"= '#F1B9AE'
)

df_gex = read.delim('input/df_1216.tsv',header = T) #gex+clin data
df_clin <- read.csv("input/clin_metadata.csv")
## color setting
if(0){
  immune_major_cell_colors <- c("B cell"="#3A6FA4",
                         "T cell"="#E0823A",
                         "NK cell"="#BA3931",
                         "Myeloid cell"="#4E9669"
  )
  save(immune_major_cell_colors,file="RData/immune_major_cell_colors.rda")
  immune_middle_cell_colors <- c("Bp"="#0073C2FF",
                                 "Bm"="#3B3B3BFF",
                                 "Bn"="#CD534CFF",
                                 "Mono/Macro"="#7AA6DCFF",
                                 "DC"="#003C67FF",
                                 "Mast"="#8F7700FF",
                                 "CD4+T"="#EFC000FF",
                                 "CD8+T"="#A73030FF",
                                 "Tprf"="#868686FF",
                                 "NK"="#4A6990FF"
    
  )
  save(immune_middle_cell_colors,file="RData/immune_middle_cell_colors.rda")
  subtype_col <- c(
    'c01_CD4_Tn_TCF7'= '#4279AD',
    'c02_CD4_Tcm_S1PR1'= '#AFCCD3',
    'c03_CD4_Tcm_ANXA1'= '#A25936',
    'c04_CD4_Tem_NR4A1'= '#6171A8',
    'c05_CD4_Treg_FOXP3'= '#BD5BA5',
    'c06_CD4_TOX'= '#D5E1B4',
    "CD8_c01_Tem/Teff_CXCR4"= '#F2D7D0',
    "CD8_c02_Tem/Teff_CCL5"= '#E8A7BA',
    "CD8_c03_Tex_CXCL13"='#8A7FA0',
    "CD8_c04_Tex_GNLY"= '#F4EFA9',
    "CD8_c05_Tex_IFNG"= '#E77772',
    "CD8_c06_T_IL7R"= '#4D4199',
    "CD8_c07_Temra_FGFBP2"= '#F1B9AE',
    'c14_Tprf_MKI67'= '#C5A4C7',
    'c15_NK_CXXC5'= '#DF617B',
    'c16_NK/NKT_LAG3'= '#816AA9',
    'c17_NK_KLRC1'= '#CBD1E7',
    'c18_NK_NRGN'= '#5BA0D4',
    'c19_Bn_TCL1A'= '#5AA452',
    'c20_Bm_TNFRSF13B'= '#F29696',
    'c21_Bm_TUBA1A'= '#D8432E',
    'c22_Bp_MZB1'= '#F19B9B',
    'c23_Mono_CD14'= '#F4BC82',
    'c24_Mono_HDAC9'= '#ABE0ED',
    'c25_Mono_FCGR3A'= '#C0FEFC',
    'c26_Mono_CCL5'= '#D8C6DF',
    'c27_Macro_C1QC'= '#F6C589',
    'c28_Macro_G0S2'= '#F2ACAE',
    'c29_cDC1_CADM1'= '#EF8E42',
    'c30_cDC2_OTUD1'= '#8AA624',
    'c31_cDC2_CD1A'= '#D39FC8',
    'c32_cDC2_CD1D'= '#E5D9E3',
    'c33_cDC3_LAMP3'= '#F2BF7D',
    'c34_pDC_MZB1'= '#E9655B',
    'c35_DC_ECE1'= '#7DD076',
    'c36_Mast_KIT'= '#5D7AB1',
    'c37_VEC_ACKR1'= '#D2E9C7',
    'c38_VEC_ITPKC'= '#9DD1C8',
    'c39_AEC_GJA4'= '#BCDD7A',
    'c40_LEC_PROX1'= '#EA8675',
    'c41_capEC_RGCC'= '#BCBBD7',
    'c42_EC_CSF2RB'= '#9BBBD0',
    'c43_prfEC_MKI67'= '#4E8975',
    'c44_Fib_COL11A1'= '#E3C567',
    'c45_Fib_MMP1'= '#A63D40',
    'c46_Fib_COL6A5'= '#7F97A2',
    'c47_proFib_CD34'= '#8F913D',
    'c48_apFib_HLA-DRB1'= '#884C76',
    'c49_PC_RGS5'= '#48C0BF',
    'c50_PC_MYH11'= '#D9A779',
    'c51_Epi_Normal'= '#7FC696',
    'c52_Epi_Tumor'= '#2E4F73'
  )
  save(subtype_col,file ="RData/subtype_col.rda")
}
load('RData/immune_major_cell_colors.rda')
load("RData/immune_middle_cell_colors.rda")
#load('RData/subtype_col.rda')

##set immune celltype
df_gex <- df_gex %>%
  mutate(
    immune_major_celltype = case_when(
      # T cell: 包含 CD4 或 CD8 或 Tprf
      grepl("CD4|CD8|Tprf", minor_celltype) ~ "T cell",
      # NK cell: 包含 NK (注意：NK/NKT 也会被匹配到)
      grepl("NK", minor_celltype) ~ "NK cell",
      # B cell: 包含 Bn 或 Bp 或 Bm
      grepl("Bn|Bp|Bm", minor_celltype) ~ "B cell",
      # Myeloid cell: 包含 Mono, Macro, Mast, DC (注意：cDC, pDC 都包含 DC)
      grepl("Mono|Macro|Mast|DC", minor_celltype) ~ "Myeloid cell",
      # 其它情况设为 NA
      TRUE ~ NA_character_
    ),
    immune_middle_celltype = case_when(
      # T cells
      grepl("CD4", minor_celltype) ~ "CD4+T",
      grepl("CD8", minor_celltype) ~ "CD8+T",
      grepl("Tprf", minor_celltype) ~ "Tprf",
      
      # NK cells (包含 NK/NKT)
      grepl("NK", minor_celltype) ~ "NK",
      
      # B cells
      grepl("Bn", minor_celltype) ~ "Bn",
      grepl("Bm", minor_celltype) ~ "Bm",
      grepl("Bp", minor_celltype) ~ "Bp",
      
      # Myeloid cells
      # 注意：将 Mono 和 Macro 合并
      grepl("Mono|Macro", minor_celltype) ~ "Mono/Macro",
      grepl("Mast", minor_celltype) ~ "Mast",
      # 注意：DC 会匹配 cDC1, cDC2, pDC, DC 等所有包含"DC"字样的
      grepl("DC", minor_celltype) ~ "DC",
      
      # 非免疫细胞或其他
      TRUE ~ NA_character_
    ),
    # 2. 生成 CD45 (基于 immune_major_celltype 是否为 NA)
    CD45 = ifelse(!is.na(immune_major_celltype), 1, 0)
  )

##UMAP
##immune major
pdf(file="output/UMAP_immune_major.pdf",width =4/2.54,height = 4/2.54)
immune_major_cell_colors1 <- c("B cell"="#3A6FA4",
                               "T cell"="#E0823A",
                               "NK cell"="#BA3931",
                               "Myeloid\ncell"="#4E9669"
)
df_gex %>% 
  filter(CD45==1) %>%
  mutate(ifelse(immune_major_celltype=="Myeloid cell","Myeloid\ncell",immune_major_celltype))
  ggplot(aes(x=umap1, y=umap2, color=immune_major_celltype)) + 
  geom_point(size=.1, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  theme(
    axis.line.x.bottom = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 1
    ),
    axis.line.y.left = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 2
    )
  ) +
  scale_color_manual(values = immune_major_cell_colors, name='') + 
  labs(x="UMAP1",y="UMAP2",title="Major immune cell types\n(N=366138)")+
  theme( plot.title = element_text(size = 6, hjust = 0.5),
         panel.grid = element_blank(),
         axis.line = element_line(arrow = arrow(length = unit(.5, "mm"), type = "closed")),
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 6),
         legend.key.size = unit(0.5,'line'),
         legend.text = element_text(size = 5),
         legend.title = element_blank(),
         legend.position =c(0.7,-0.1),
         plot.margin = margin(t = 5.5, r = 5.5, b = 7.5, l = 5.5, unit = "pt"))+
  guides(colour = guide_legend(override.aes = list(size=2, alpha = 1),nrow =2))
dev.off()

## immune middle
pdf(file="output/UMAP_immune_middle.pdf",width = 4/2.54,height = 4/2.54)
df_gex %>% 
  filter(CD45==1) %>%
  ggplot(aes(x=umap1, y=umap2, color=immune_middle_celltype)) + 
  geom_point(size=.1, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  theme(
    axis.line.x.bottom = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 1
    ),
    axis.line.y.left = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 2
    )
  ) +
  scale_color_manual(values = immune_middle_cell_colors, name='') + 
  labs(x="UMAP1",y="UMAP2")+
  theme( panel.grid = element_blank(),
         axis.line = element_blank(),        # 去掉坐标轴线条
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 6),
         legend.key.size = unit(0.2,'line'),
         legend.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"),
         legend.text = element_text(size = 5),
         legend.title = element_blank(),
         legend.position = c(0.7,-0.1),
         plot.margin = margin(t = 5.5, r = 7.5, b = 15.5, l = 5.5, unit = "pt"))+
  guides(colour = guide_legend(override.aes = list(size=1.5, alpha = 1),ncol = 2))
dev.off()

## Proportion of major celltypes over all immune cells in tumor
### Calculating abundance matrix
imm_cls <- c('T cell', 'B cell', 'Myeloid cell', 'NK cell')

meta_clean <- df_gex %>% 
  filter(anatomic_site == 'tumor') %>%
  filter(immune_major_celltype %in% imm_cls) %>%
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post")),
    response_status = ifelse(response_mpr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

input <- meta_clean %>%
  group_by(patient, treatment_stage, response_status, group_label, immune_major_celltype) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           immune_major_celltype = imm_cls, 
           fill = list(n1 = 0)) %>%
  group_by(patient, treatment_stage, response_status) %>%
  mutate(n = sum(n1)) %>%
  mutate(freq = n1 / n) %>%
  ungroup()
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
input$group_label <- factor(input$group_label, levels = target_order)

##先看看顺序
if(0){
p <- input %>%
  ggplot(aes(x=group_label, y=freq)) +
  geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 0.3, width=.5, fill=NA) +
  geom_point(aes(color=group_label), size=.5, stroke=0, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~immune_major_celltype, ncol=2, scales = 'free_y') +
  labs(x="",y="Frequency",title = NULL) +
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))+
  theme(strip.text.x = element_text(size = 6),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=6,angle = 45,hjust = 1, vjust = 1), 
        axis.text.y = element_text(size=6),
        axis.title = element_text(size = 6),
        axis.line = element_line(size = .3),
        plot.title = element_text(hjust = 0.5,size = 6),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 20),
        plot.margin = margin(t=5, l=5,r=5,b=0),
  )

print(p)
}
#head(input)
#summary(input$freq)

### Plotting
pdf(file = "output/Boxplot_byImmuneMajor_byResponse.pdf",width = 6.5/2.54,height = 4/2.54)
stat_result <- input %>%
  group_by(immune_major_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = 
                list(
                  c("NR.Pre", "R.Pre"),
                  c("NR.On", "R.On"),
                  c("NR.Post", "R.Post"),
                  c("R.Pre","R.On"),
                  c("R.Pre","R.Post"),
                  c("R.On","R.Post"),
                  c("NR.Pre","NR.On"),
                  c("NR.On","NR.Post"),
                  c("NR.Pre","NR.Post")
                )) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.2) %>%
  add_xy_position(x = "group_label", step.increase = 0.03,scales = "free_y") %>%
  # ================= 新增代码：消除隐形占位 =================
  group_by(immune_major_celltype) %>%
  arrange(y.position) %>% # 确保括号从低到高排序
  mutate(
    # 找到当前分面中最贴近箱线图的那个基础高度
    base_y = min(y.position),
    # 重新紧凑堆叠：只为真正存在的行增加高度（这里的 0.08 代表阶梯间距，可根据视觉效果微调）
    y.position = base_y + (row_number() - 1) * (base_y * 0.25)
  ) %>%
  ungroup()
# ==========================================================# 自动计算坐标
p <- input %>%
  ggplot(aes(x=group_label, y=freq)) +
  geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 0.3, width=.5, fill=NA) +
  geom_point(aes(color=group_label), size=.5, stroke=0, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~immune_major_celltype, ncol=2, scales = 'free_y') +
  labs(x="",y="Frequency",title = NULL) +
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
                                )) +
  theme(
    # 1. 压缩分面标题的上下留白（默认会有较大的margin）
    strip.text.x = element_text(size=5, margin = margin(t = 1, b = 1, unit = "pt")),
    # 建议直接去掉 strip 的背景，比设置白色边框更省空间
    strip.background = element_blank(), 
    
    # 2. 调小分面图之间的纵向间距和横向间距
    panel.spacing.y = unit(1, "mm"),    # 纵向间距，如果还觉得大可以改为 0.5 mm
    panel.spacing.x = unit(1, "mm"),    # 横向间距
    
    axis.text.x = element_text(size=6, angle = 45, hjust = 1, vjust = 1), 
    axis.text.y = element_text(size=6),
    axis.title = element_text(size = 6),
    axis.line = element_line(size = .3),
    plot.title = element_text(hjust = 0.5,size = 6),
    legend.position = 'none',
    plot.margin = margin(t=2, l=2, r=2, b=0) # 整体画布边缘也可以再稍微收紧一点
  )
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p", 
    tip.length = 0.01,
    size = 1.5,
    hide.ns = FALSE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}
print(p)
dev.off()

## Proportion of middle celltypes over all immune cells in tumor
### Calculating abundance matrix
imm_cls <- c('CD4+T','CD8+T','Bp', 'Bm', 'Bn', 'Mono/Macro','DC','Mast')

meta_clean <- df_gex %>% 
  filter(anatomic_site == 'tumor') %>%
  filter(immune_middle_celltype %in% imm_cls) %>%
  filter(!is.na(response_mpr)) %>%
  mutate(
    treatment_stage = str_to_title(treatment_stage),
    treatment_stage = factor(treatment_stage, levels = c("Pre", "On", "Post")),
    response_status = ifelse(response_mpr == 1, "R", "NR"),
    group_label = paste(response_status, treatment_stage, sep = ".")
  )

input <- meta_clean %>%
  group_by(patient, treatment_stage, response_status, group_label, immune_middle_celltype) %>%
  summarise(n1 = n(), .groups = "drop") %>%
  complete(nesting(patient, treatment_stage, response_status, group_label), 
           immune_middle_celltype = imm_cls, 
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
pdf(file = "output/Boxplot_byImmuneMiddle_byResponse.pdf",width = 12/2.54,height = 4/2.54)
stat_result <- input %>%
  group_by(immune_middle_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = 
                list(
                  c("NR.Pre", "R.Pre"),
                  c("NR.On", "R.On"),
                  c("NR.Post", "R.Post"),
                  c("R.Pre","R.On"),
                  c("R.Pre","R.Post"),
                  c("R.On","R.Post"),
                  c("NR.Pre","NR.On"),
                  c("NR.On","NR.Post"),
                  c("NR.Pre","NR.Post")
                )) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  filter(p < 0.2) %>%
  add_xy_position(x = "group_label", step.increase = 0.03,scales = "free_y") %>%
  # ================= 新增代码：消除隐形占位 =================
group_by(immune_middle_celltype) %>%
  arrange(y.position) %>% # 确保括号从低到高排序
  mutate(
    # 找到当前分面中最贴近箱线图的那个基础高度
    base_y = min(y.position),
    # 重新紧凑堆叠：只为真正存在的行增加高度（这里的 0.08 代表阶梯间距，可根据视觉效果微调）
    y.position = base_y + (row_number() - 1) * (base_y * 0.25)
  ) %>%
  ungroup()
p <- input %>%
  ggplot(aes(x=group_label, y=freq)) +
  geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = .3, width=.5, fill=NA) +
  geom_point(aes(color=group_label), size=.5, stroke=0, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~immune_middle_celltype, ncol=4, scales = 'free_y') +
  labs(x="",y="Frequency",title = NULL) +
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) +
  theme(
    # 1. 压缩分面标题的上下留白（默认会有较大的margin）
    strip.text.x = element_text(size=5, margin = margin(t = 1, b = 1, unit = "pt")),
    # 建议直接去掉 strip 的背景，比设置白色边框更省空间
    strip.background = element_blank(), 
    
    # 2. 调小分面图之间的纵向间距和横向间距
    panel.spacing.y = unit(1, "mm"),    # 纵向间距，如果还觉得大可以改为 0.5 mm
    panel.spacing.x = unit(1, "mm"),    # 横向间距
    
    axis.text.x = element_text(size=6, angle = 45, hjust = 1, vjust = 1), 
    axis.text.y = element_text(size=6),
    axis.title = element_text(size = 6),
    axis.line = element_line(size = .3),
    plot.title = element_text(hjust = 0.5,size = 6),
    legend.position = 'none',
    plot.margin = margin(t=2, l=2, r=2, b=0) # 整体画布边缘也可以再稍微收紧一点
  )
if (nrow(stat_result) > 0) {
  p <- p + stat_pvalue_manual(
    stat_result, 
    label = "p", 
    tip.length = 0.01,
    size = 1.5,
    hide.ns = FALSE
  ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25)))
}
print(p)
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
  group_by(immune_middle_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(immune_middle_celltype, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.2)
print(tmp)

## Proportion of immune major cell types in each sample
mat1 <- df_clin %>%
  left_join(df_gex,by=c("patient_id")) %>%
  dplyr::select(pCR,MPR,patient_id,patient_number,treatment_stage,anatomic_site) %>%
  distinct() 
mat1$treatment_stage <- factor(mat1$treatment_stage,levels=c("pre","on","post"))
mat1 <- mat1 %>%
  arrange(desc(MPR),patient_number,desc(anatomic_site),treatment_stage,) %>%
  mutate(pCR=ifelse(pCR==0,"Non-pCR","pCR"),MPR=ifelse(MPR==0,"Non-MPR","MPR"))
rownames(mat1) <- paste(mat1$patient_number,mat1$patient_id,mat1$treatment_stage,mat1$anatomic_site,sep="_")
#split level determines show order
col_split <- factor(mat1$patient_number,levels=unique(mat1$patient_number))
row_split <- factor(c("pCR","MPR","anatomic_site","treatment_stage"),levels=c("MPR","pCR","anatomic_site","treatment_stage"))
mat1 <- mat1[,c(1,2,6,5)]
mat1 <- t(mat1)
col <- c(
  "Non-pCR"="#FFEBD9",
  "pCR"="#FCB07E",
  "Non-MPR"="#5778A2",
  "MPR"="#8A281E",
  "pre"="#E7872B",
  "on"="#925A44",
  "post"="#C03830",
  "tumor"="#65B7B3",
  "blood"="#EEB4D6"
)
##### legend
lgd_MPR = Legend(
  nrow=1,
  title = "Resonpse-MPR", 
  title_position = "topleft",
  labels = c("MPR",
             "Non-MPR",
             "NA"),
  grid_height = unit(0.4, "cm"), # 区别于前面的legend_height
  grid_width = unit(4, "mm"),
  border = "white",
  title_gp = gpar(fontsize = 10),
  legend_gp = gpar(fontsize = 10,fill = c("#8A281E",
                            "#5778A2",
                            "grey"
  )))
lgd_pCR = Legend(nrow=1,
                 title = "Response-pCR", 
                 title_position = "topleft",
                 labels = c("pCR",
                            "Non-pCR",
                            "NA"),
                 grid_height = unit(0.4, "cm"), # 区别于前面的legend_height
                 grid_width = unit(4, "mm"),
                 border = "white",
                 title_gp = gpar(fontsize = 10),
                 legend_gp = gpar(fontsize = 10,fill = c("#FCB07E",
                                           "#FFEBD9",
                                           "grey"
                 )))
lgd_treatmentstage = Legend(nrow = 1,
                            title = "Sample Stage", 
                            title_position = "topleft",
                            labels = c("Pre",
                                       "On",
                                       "Post"),
                            grid_height = unit(0.4, "cm"), # 区别于前面的legend_height
                            grid_width = unit(4, "mm"),
                            border = "white",
                            title_gp = gpar(fontsize = 10),
                            legend_gp = gpar(fontsize = 10,fill = c("#E7872B",
                                                      "#925A44",
                                                      "#C03830"
                            )))
lgd_tissue = Legend(nrow = 1,
                    title = "Tissue", 
                    title_position = "topleft",
                    labels = c("Tumor",
                               "Blood"),
                    grid_height = unit(0.4, "cm"), # 区别于前面的legend_height
                    grid_width = unit(4, "mm"),
                    border = "white",
                    title_gp = gpar(fontsize = 10),
                    legend_gp = gpar(fontsize = 10,fill = c("#65B7B3",
                                              "#EEB4D6")))
lgd_majorcelltype = Legend(
  by_row = T,
  title = "", 
  title_position = "topleft",
  labels = c("B cell","Myeloid cell","NK cell","T cell"),
  grid_height = unit(0.4, "cm"), # 区别于前面的legend_height
  grid_width = unit(4, "mm"),
  border = "white",
  title_gp = gpar(fontsize = 10),
  legend_gp = gpar(fontsize = 10,fill = c("#3A6FA4",
                            "#4E9669",
                            "#BA3931",
                            "#E0823A")))
##### column
m <- df_gex %>%
  filter(CD45==1) %>%
  mutate(sample=paste(patient_number,patient_id,treatment_stage,anatomic_site,sep="_")) %>%
  group_by(sample, immune_major_celltype) %>%
  summarise(count = n(), .groups = "drop_last") %>%  
  mutate(ratio = count / sum(count)) %>%
  dplyr::select(-count) %>%
  pivot_wider(
    id_cols = sample,
    names_from = immune_major_celltype,
    values_from = ratio,
    values_fill = 0 
  )
m <- as.data.frame(m)
rownames(m) <- m$sample
m$sample <- NULL
m <- m[colnames(mat1),]
m <- m[,c(4,3,2,1)]
bottom_ha <- HeatmapAnnotation(foo = anno_barplot(m, gp = gpar(fill =c("#E0823A",
                                                                       "#BA3931",
                                                                       "#4E9669",
                                                                       "#3A6FA4")),
bar_width = 1,
height = unit(3, "cm"),
axis_param = list(
  gp = gpar(fontsize = 12),     # 调整纵轴刻度数字的大小
  side = "left",               # 确保轴在左侧
  labels_rot = 0               # 标签旋转角度
)
),
show_annotation_name = FALSE)
ht1 <- Heatmap(mat1[,1:58],
               row_split=row_split,
               row_labels = c("Response-pCR","Response-MPR","Tissue","Sample Stage"),
               column_split = col_split[1:58],
               col=col,
               row_title = NULL,
               row_names_gp = gpar(fontsize =10),
               show_column_names = FALSE,
               column_title_gp = gpar(fontsize = 10),
               column_title_side = "bottom",
               column_title_rot = 90,
               width = ncol(mat1)*unit(1.2, "mm"),
               height = nrow(mat1)*unit(3, "mm"),
               row_gap = unit(2, "mm"),
               column_gap = unit(1.5, "mm"),
               show_heatmap_legend = FALSE,
               bottom_annotation = bottom_ha[1:58],
               na_col = "grey",
)
ht2 <- Heatmap(mat1[,59:120],
               row_split=row_split,
               row_labels = c("Response-pCR","Response-MPR","Tissue","Sample Stage"),
               column_split = col_split[59:120],
               col=col,
               row_title = NULL,
               row_names_gp = gpar(fontsize =10),
               show_column_names = FALSE,
               column_title_gp = gpar(fontsize = 10),
               column_title_side = "bottom",
               column_title_rot = 90,
               width = ncol(mat1)*unit(1.2, "mm"),
               height = nrow(mat1)*unit(3, "mm"),
               row_gap = unit(2, "mm"),
               column_gap = unit(1.5, "mm"),
               show_heatmap_legend = FALSE,
               bottom_annotation = bottom_ha[59:120],
               na_col = "grey",
)
pd = packLegend(lgd_MPR,lgd_pCR,lgd_treatmentstage,lgd_tissue,lgd_majorcelltype,
                direction = "vertical", # "vertical", "horizontal"
                max_height = unit(20, "cm"), 
                row_gap = unit(2, "mm") 
) 
pdf("output/Proportion_heatmap_430_part1.pdf",width = 17.5/2.4, height = 4)
ht1
dev.off()
pdf("output/Proportion_heatmap_430_part2.pdf",width = 17.5/2.4, height = 4)
ht2
dev.off()
pdf("output/Proportion_heatmap_430_part3.pdf",width = 3, height = 4)
grid.draw(pd)
dev.off()

