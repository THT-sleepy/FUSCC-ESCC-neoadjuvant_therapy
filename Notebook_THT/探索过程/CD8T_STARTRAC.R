###肿瘤内各亚群的克隆expa+gini情况
##pre R
##pre NR
##on R
##on NR
##post R
##post NR

### loading packages
library("Startrac")
library("tictoc")
library("ggpubr")
library("ggplot2")
library("ComplexHeatmap")
library("RColorBrewer")
library("circlize")
library("data.table")
library(dplyr)

### loading files
df <- read.delim("input/gex_tcr_combined_1216.tsv")
cd8_clts <- c(
  'c07_CD8_Tem/Teff_TNFSF9',
  'c08_CD8_Tem/Teff_HSPA1B',
  'c09_CD8_Tem/Teff_GNLY',
  'c10_CD8_Teff_GZMK',
  'c11_CD8_Tex_CXCL13')
load("RData/subtype_col.rda")

############################Pre R#################################
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor",treatment_stage=="pre") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out1 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/expa_Intumor_preR.pdf",width = 8,height = 8)
Startrac::plot(out1,index.type="cluster.all",byPatient=F)
dev.off()

############################Pre NR#################################
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor",treatment_stage=="pre") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out2 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/expa_Intumor_preNR.pdf",width = 8,height = 8)
Startrac::plot(out2,index.type="cluster.all",byPatient=F)
dev.off()

############################On R#################################
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor",treatment_stage=="on") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out3 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/expa_Intumor_onR.pdf",width = 8,height = 8)
Startrac::plot(out3,index.type="cluster.all",byPatient=F)
dev.off()

############################On NR#################################
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor",treatment_stage=="on") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out4 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/expa_Intumor_onNR.pdf",width = 8,height = 8)
Startrac::plot(out4,index.type="cluster.all",byPatient=F)
dev.off()

############################Post R#################################
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor",treatment_stage=="post") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out5 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/expa_Intumor_PostR.pdf",width = 8,height = 8)
Startrac::plot(out5,index.type="cluster.all",byPatient=F)
dev.off()


############################Post NR#################################
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor",treatment_stage=="post") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out6 <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
pdf("output/expa_Intumor_PostNR.pdf",width = 8,height = 8)
Startrac::plot(out6,index.type="cluster.all",byPatient=F)
dev.off()


### 把数据合在一起绘制箱线图
PreR <- out1@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="R.Pre",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
PreNR <- out2@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="NR.Pre",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
OnR <- out3@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="R.On",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
OnNR <- out4@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="NR.On",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
PostR <- out5@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="R.Post",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)
PostNR <- out6@cluster.data[-c(1,2,3,4,5),] %>%
  mutate(group="NR.Post",patient=aid) %>%
  mutate(minor_celltype=majorCluster) %>%
  select(group,patient,minor_celltype,expa,gini,NCells)

df_combined <- rbind(PreR,PreNR,OnR,OnNR,PostR,PostNR)
#去掉小于30细胞者
df_combined <- df_combined %>%
  filter(NCells>30)

# 定义比较的组别 (用于统计检验)
target_order <- c("NR.Pre", "NR.On", "NR.Post", 
                  "R.Pre", "R.On", "R.Post")
df_combined$group <- factor(df_combined$group, levels = target_order)


# 绘图-expa
p_expa <- ggplot(df_combined, aes(x = group, y = expa)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=group), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~minor_celltype, ncol=3, scales = 'free_y') +
  
  # 4. 统计检验：添加 Wilcoxon 检验 P 值
  #stat_compare_means(comparisons = my_comparisons, 
  #                   method = "wilcox.test", 
  #                   label = "p.format") + # 显示数值，如 p = 0.032
  
  # 5. 美化主题
  theme_pubr() + 
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) + # 自定义颜色
  labs(x = NULL, y = "STARTRAC-Expa", title = expression(underline("In Tumor"))) +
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
pdf(file = "output/Boxplot_Expa_byCD8minor_byResponse.pdf",width = 10,height = 6)
print(p_expa)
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
stat_result <- df_combined %>%
  group_by(minor_celltype) %>%
  wilcox_test(expa ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.4)
print(tmp)

# 绘图-gini
p_gini <- ggplot(df_combined, aes(x = group, y = gini)) +
  geom_boxplot(aes(color=group), outlier.color = NA, lwd = 1, width=.5, fill=NA) +
  geom_point(aes(color=group), size=1.5, stroke=1, position = position_jitter(width=.15)) +
  theme_pubr() + 
  facet_wrap(~minor_celltype, ncol=3, scales = 'free_y') +
  
  # 4. 统计检验：添加 Wilcoxon 检验 P 值
  #stat_compare_means(comparisons = my_comparisons, 
  #                   method = "wilcox.test", 
  #                   label = "p.format") + # 显示数值，如 p = 0.032
  
  # 5. 美化主题
  theme_pubr() + 
  scale_color_manual(values = c("NR.Pre"="#7AA6DCFF","NR.On"="#0073C2FF",
                                "NR.Post"="#003C67FF","R.Pre"="#CD534CFF",
                                "R.On"="#A73030FF","R.Post"="#810D14FF"
  )) + # 自定义颜色
  labs(x = NULL, y = "STARTRAC-Gini", title = expression(underline("In Tumor"))) +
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
pdf(file = "output/Boxplot_Gini_byCD8minor_byResponse.pdf",width = 10,height = 6)
print(p_gini)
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
stat_result <- df_combined %>%
  group_by(minor_celltype) %>%
  wilcox_test(gini ~ group, comparisons = my_comparisons) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  select(minor_celltype, group1, group2, p, p.adj, p.adj.signif)
tmp <- stat_result %>%
  filter(p<0.4)
print(tmp)

############################Pre vs Post R#################################
in.dat <- df %>%
  filter(response_mpr==1) %>%
  filter(anatomic_site=="tumor",treatment_stage %in% c("pre","post")) %>%
  mutate(cluster=paste(treatment_stage,minor_celltype,sep="_")) %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=cluster) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
write.table(out@pIndex.tran,"output/startrac_prepost_tran.tsv",sep = "\t",quote = F,row.names = F)

## 仅绘制pre vs post
mat <- out@pIndex.tran[6:10,3:8]
rownames(mat) <- mat$majorCluster
mat$majorCluster <- NULL
mat
library(pheatmap)
pdf("output/startrac_prepostR_tran.pdf",width = 8,height = 6)
pheatmap(mat)
dev.off()

############################Pre vs Post NR#################################
in.dat <- df %>%
  filter(response_mpr==0) %>%
  filter(anatomic_site=="tumor",treatment_stage %in% c("pre","post")) %>%
  mutate(cluster=paste(treatment_stage,minor_celltype,sep="_")) %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=cluster) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
write.table(out@pIndex.tran,"output/startrac_prepost_tran.tsv",sep = "\t",quote = F,row.names = F)

## 仅绘制pre vs post
mat <- out@pIndex.tran[6:10,3:8]
rownames(mat) <- mat$majorCluster
mat$majorCluster <- NULL
mat
library(pheatmap)
pdf("output/startrac_prepostNR_tran.pdf",width = 8,height = 6)
pheatmap(mat)
dev.off()

