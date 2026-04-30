### loading packages
library("Startrac")
library("tictoc")
library("ggpubr")
library("ggplot2")
library("ComplexHeatmap")
library("RColorBrewer")
library("circlize")
library("data.table")

### loading files
df <- read.delim("input/gex_tcr_combined_1216.tsv")
cd8_clts <- c(
  'c07_CD8_Tem/Teff_TNFSF9',
  'c08_CD8_Tem/Teff_HSPA1B',
  'c09_CD8_Tem/Teff_GNLY',
  'c10_CD8_Teff_GZMK',
  'c11_CD8_Tex_CXCL13',
  'c12_CD8_Temra_FGFBP2',
  'c13_CD8_IL7R')
in.dat <- df %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(Cell_Name=cell_id,loc=anatomic_site,majorCluster=minor_celltype) %>%
  select(Cell_Name,clone.id,patient,majorCluster,loc)
in.dat$majorCluster=ifelse(in.dat$majorCluster=='c10_CD8_Teff_GZMK',"c10_CD8_Tem/Teff_GZMK",in.dat$majorCluster)
in.dat <- as.data.table(in.dat)
head(in.dat)

### run pipeline
tic("Startrac.run")
out <- Startrac.run(in.dat, proj="ESCC",verbose=F)
toc()

### visualization
#cluster level index of all data
Startrac::plot(out,index.type="cluster.all",byPatient=F)

#cluster level index by patients.
Startrac::plot(out,index.type="cluster.all",byPatient=T)

#pairwise index of all data
Startrac::plot(out,index.type="pairwise.migr",byPatient=F)

Startrac::plot(out,index.type="pairwise.tran",byPatient=T)

### 保存结果
write.table(out@cluster.data,"output/1211_startrac_clusterindex.tsv",sep = "\t",quote = F,row.names = F)
write.table(as.data.table(out@cluster.sig.data)[aid!=out@proj,],"output/1211_startrac_clusterindex_bypatient.tsv",sep = "\t",quote = F,row.names = F)
write.table(out@pIndex.migr,"output/1211_startrac_migr.tsv",sep = "\t",quote = F,row.names = F)
write.table(out@pIndex.tran,"output/1211_startrac_tran.tsv",sep = "\t",quote = F,row.names = F)

### 仅计算肿瘤样本
in.dat <- read.delim("input/1211_filtered_Tclonotype.tsv")
in.dat$patient <- paste(in.dat$patient,in.dat$treatment_stage,sep="_")
in.dat <- as.data.table(in.dat)
tic("Startrac.run")
out <- Startrac.run(in.dat[in.dat$loc=="tumor",], proj="ESCC",verbose=F)
toc()
write.table(out@cluster.data,"output/1211_startrac_clusterindex_onlytumor.tsv",sep = "\t",quote = F,row.names = F)
write.table(as.data.table(out@cluster.sig.data)[aid!=out@proj,],"output/1211_startrac_clusterindex_bypatient_onlytumor.tsv",sep = "\t",quote = F,row.names = F)



