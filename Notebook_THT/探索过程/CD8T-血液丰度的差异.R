### loading pkgs
setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

### 目录
###1 血液中CD8T各亚群在MPR和Non-MPR的差异
###2 CD8T各亚群在血液-肿瘤交互程度(STARTRAC-migr)是否在R和NR组有差异

## Library and data loading

library(data.table)
library(dplyr)
library(tidyr)
library(Seurat)
library(ggpubr)
library(ggplot2)
library(tidydr)
library(stringr)
library("Startrac")
library("tictoc")
library("ggpubr")
library("ggplot2")
library("ComplexHeatmap")
library("RColorBrewer")
library("circlize")
library("data.table")

## loading files
df = read.delim('input/df_1128.tsv',header = T)
#去掉SZR_2279307 post tumor
df$sample <- paste(df$patient_number,df$patient_id,df$treatment_stage,df$anatomic_site,sep="_")
df <- df[df$sample != "P29_2279307_post_tumor",]

df_clin <- read.csv("input/clin_metadata.csv")
df_clin <- na.omit(df_clin)

#####1 血液中CD8T各亚群在MPR和Non-MPR的差异#####################################
imm_cls = c('CD8+T')
meta = df %>% filter(anatomic_site == 'blood')
anno_df = data.frame()
global_df = meta %>% 
  filter(middle_celltype %in% imm_cls) %>%
  group_by(anatomic_site,patient, treatment_stage) %>% 
  summarise(n = n())
sub_df = meta %>% 
  filter(middle_celltype %in% imm_cls) %>%
  group_by(minor_celltype, anatomic_site, patient, treatment_stage) %>% 
  summarise(n1 = n())
anno_df= meta %>% 
  filter(middle_celltype %in% imm_cls) %>%
  tidyr::expand(minor_celltype,patient,treatment_stage, anatomic_site) %>%
  dplyr::select(minor_celltype, patient, treatment_stage, anatomic_site) %>% 
  left_join(sub_df, by=c('minor_celltype', 'patient', 'treatment_stage','anatomic_site')) %>% 
  left_join(global_df, by = c('patient', 'treatment_stage','anatomic_site')) %>% 
  replace_na(list(n1=0,n=0)) %>%
  mutate(freq = n1/n) 
tmp = anno_df %>% 
  group_by(minor_celltype, patient) %>% 
  summarise(freq_dnmc = freq[which(treatment_stage=='post')] - freq[which(treatment_stage=='pre')])
anno_df = anno_df %>% left_join(tmp, by = c('minor_celltype','patient'))


#### post-treatment proportion
df_clin$patient_id <- as.character(df_clin$patient_id)
input = anno_df %>% 
  dplyr::select(-c(n1,n)) %>% 
  distinct() %>% 
  filter(treatment_stage == 'post') %>% 
  mutate(patient_id=sapply(stringr::str_split(patient, "_"), function(x) if (length(x)>=2) x[2] else NA)) %>%
  left_join(df_clin,by=c("patient_id")) %>%
  dplyr::select(-patient_id) %>%
  filter(!is.na(MPR)) %>%#去掉未手术者
  mutate(Response=ifelse(MPR==1,"Well responders","Poor responders"))
input$Response <- factor(input$Response,levels=c("Poor responders","Well responders"))
my_comparisons <- list(c("Well responders","Poor responders"))
input %>%
  ggplot(aes(x=Response, y=freq)) +
  geom_boxplot(aes(color=Response), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=Response), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~minor_celltype, ncol=3, scales = 'free_y') +
  stat_compare_means(
    comparisons = my_comparisons, # 指定比较组，会自动画出连线
    method = "wilcox.test",       # 使用 Wilcoxon 检验 (也可换成 "t.test")
    label = "p.format",           # 显示数值 (如 "p = 0.012")，若想显示星号用 "p.signif"
    size = 4                      # 字体大小
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(x="",y="Frequency at post-treatment (%CD8+T)") +
  scale_color_manual(values = c("Poor responders"='#5778A2',"Well responders"='#8A281E'), name='Response') +
  scale_x_discrete(labels = c("Poor responders" = "Poor\n responders\n(n=15)", "Well responders" = "Well\n responders\n(n=16)")) +
  theme(strip.text.x = element_text(size = 15),
        strip.background =element_rect(fill=NA, color = 'white', size = 1), 
        axis.text.x = element_text(size=15), 
        axis.text.y = element_text(size=15),
        axis.title = element_text(size = 20),
        axis.line = element_line(size = .5),
        #plot.title = element_text(hjust = 0.5,size = 15),
        legend.position = 'none',
        #legend.key.size = unit(1.4,'line'),
        #legend.text = element_text(size = 13),
        #legend.title = element_text(size = 15, face = 'bold'),
        plot.margin = margin(t=30, l=10)
  )

#####################2 CD8T各亚群在血液-肿瘤交互程度(STARTRAC-migr)是否在R和NR组有差异############
data <- read.delim("input/gex_tcr_combined_1216.tsv")
cd8_clts <- c(
  'c07_CD8_Tem/Teff_TNFSF9',
  'c08_CD8_Tem/Teff_HSPA1B',
  'c09_CD8_Tem/Teff_GNLY',
  'c10_CD8_Teff_GZMK',
  'c11_CD8_Tex_CXCL13',
  'c12_CD8_Temra_FGFBP2',
  'c13_CD8_IL7R')

### R
in.dat <- data %>%
  filter(response_mpr=="1") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  dplyr::select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf(file = "plots/MPR_startrac_4index.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="cluster.all",byPatient=F)
dev.off()

#cluster level index by patients.
pdf(file = "plots/MPR_startrac_4index_bypt.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="cluster.all",byPatient=T)
dev.off()

#pairwise index of all data
pdf(file = "plots/MPR_startrac_pairwise_migr.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.migr",byPatient=F)
dev.off()

pdf(file = "plots/MPR_startrac_pairwise_tran.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()

### NR
in.dat <- data %>%
  filter(response_mpr=="0") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  dplyr::select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf(file = "plots/NR_startrac_4index.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="cluster.all",byPatient=F)
dev.off()

#cluster level index by patients.
pdf(file = "plots/NR_startrac_4index_bypt.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="cluster.all",byPatient=T)
dev.off()

#pairwise index of all data
pdf(file = "plots/NR_startrac_pairwise_migr.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.migr",byPatient=F)
dev.off()

pdf(file = "plots/NR_startrac_pairwise_tran.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()
