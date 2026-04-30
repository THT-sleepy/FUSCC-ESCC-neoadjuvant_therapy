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
    'c07_CD8_Tem/Teff_TNFSF9'= '#F2D7D0',
    'c08_CD8_Tem/Teff_HSPA1B'= '#E8A7BA',
    'c09_CD8_Tem/Teff_GNLY'= '#8A7FA0',
    'c10_CD8_Tem/Teff_GZMK'= '#F4EFA9',
    'c11_CD8_Tex_CXCL13'= '#E77772',
    'c12_CD8_Temra_FGFBP2'= '#4D4199',
    'c13_CD8_IL7R'= '#F1B9AE',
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
pdf(file="output/UMAP_immune_major.pdf",width = 8,height = 6)
df_gex %>% 
  filter(CD45==1) %>%
  ggplot(aes(x=umap1, y=umap2, color=immune_major_celltype)) + 
  geom_point(size=.1, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  scale_color_manual(values = immune_major_cell_colors, name='') + 
  labs(x="UMAP1",y="UMAP2",title="(N=366138)")+
  theme( plot.title = element_text(size = 18, hjust = 0.5),
         panel.grid = element_blank(),
         axis.line = element_blank(),        # 去掉坐标轴线条
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 15, face = 'bold'),
         legend.key.size = unit(1.4,'line'),
         legend.text = element_text(size = 13),
         legend.title = element_text(size = 15, face = 'bold'),
         legend.position = c(0.6,0.9))+
  guides(colour = guide_legend(override.aes = list(size=5, alpha = 1),nrow = 2))
dev.off()

## immune middle
pdf(file="output/UMAP_immune_middle.pdf",width = 8,height = 6)
df_gex %>% 
  filter(CD45==1) %>%
  ggplot(aes(x=umap1, y=umap2, color=immune_middle_celltype)) + 
  geom_point(size=.1, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  scale_color_manual(values = immune_middle_cell_colors, name='') + 
  labs(x="UMAP1",y="UMAP2")+
  theme( panel.grid = element_blank(),
         axis.line = element_blank(),        # 去掉坐标轴线条
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 15, face = 'bold'),
         legend.key.size = unit(1.4,'line'),
         legend.text = element_text(size = 13),
         legend.title = element_text(size = 15, face = 'bold'),
         legend.position = c(0.75,0.9))+
  guides(colour = guide_legend(override.aes = list(size=5, alpha = 1),nrow = 3))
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

#head(input)
#summary(input$freq)

### Plotting
pdf(file = "output/Boxplot_byImmuneMajor_byResponse.pdf",width = 8,height = 6)
input %>%
  ggplot(aes(x=group_label, y=freq)) +
  geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=group_label), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~immune_major_celltype, ncol=2, scales = 'free_y') +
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
  group_by(immune_major_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(immune_major_celltype, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.2)
print(tmp)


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
pdf(file = "output/Boxplot_byImmuneMiddle_byResponse.pdf",width = 8,height = 8)
input %>%
  ggplot(aes(x=group_label, y=freq)) +
  geom_boxplot(aes(color=group_label), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=group_label), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~immune_middle_celltype, ncol=2, scales = 'free_y') +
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
  group_by(immune_middle_celltype) %>%
  wilcox_test(freq ~ group_label, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(immune_middle_celltype, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.2)
print(tmp)

## Proportion of immune major cell types in each sample
##### matrix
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
  legend_gp = gpar(fill = c("#8A281E",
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
                 legend_gp = gpar(fill = c("#FCB07E",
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
                            legend_gp = gpar(fill = c("#E7872B",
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
                    legend_gp = gpar(fill = c("#65B7B3",
                                              "#EEB4D6")))
lgd_majorcelltype = Legend(
  by_row = T,
  title = "", 
  title_position = "topleft",
  labels = c("B cell","Myeloid cell","NK cell","T cell"),
  grid_height = unit(0.4, "cm"), # 区别于前面的legend_height
  grid_width = unit(4, "mm"),
  border = "white",
  legend_gp = gpar(fill = c("#3A6FA4",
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
                                                                       "#3A6FA4"
                                                                       
)),
bar_width = 1,
height = unit(3, "cm")),
show_annotation_name = FALSE)
ht1 <- Heatmap(mat1,
               row_split=row_split,
               row_labels = c("Response-pCR","Response-MPR","Tissue","Sample Stage"),
               column_split = col_split,
               col=col,
               row_title = NULL,
               row_names_gp = gpar(fontsize =12),
               show_column_names = FALSE,
               column_title_gp = gpar(fontsize = 12),
               column_title_side = "bottom",
               column_title_rot = 90,
               width = ncol(mat1)*unit(3, "mm"),
               height = nrow(mat1)*unit(4, "mm"),
               row_gap = unit(2, "mm"),
               column_gap = unit(1.5, "mm"),
               show_heatmap_legend = FALSE,
               bottom_annotation = bottom_ha,
               na_col = "grey",
)
pd = packLegend(lgd_MPR,lgd_pCR,lgd_treatmentstage,lgd_tissue,lgd_majorcelltype,
                direction = "vertical", # "vertical", "horizontal"
                max_height = unit(20, "cm"), 
                row_gap = unit(2, "mm") 
) 
pdf("output/Propheatmap_Immune.pdf",width = 22,height = 6)
draw(ht1,annotation_legend_list=pd)  
dev.off()

###修改为两行







