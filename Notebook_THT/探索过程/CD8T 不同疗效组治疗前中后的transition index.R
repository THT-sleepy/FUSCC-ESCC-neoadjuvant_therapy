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
  'c09_CD8_Tem/Teff_GNLY',
  'c11_CD8_Tex_CXCL13')

################################## R pre #####################################
in.dat <- df %>%
  filter(response_mpr=="1",treatment_stage=="pre") %>%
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
pdf(file="plots/R_pre_pairwiseTran.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()

################################## R on #####################################
in.dat <- df %>%
  filter(response_mpr=="1",treatment_stage=="on") %>%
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
pdf(file="plots/R_on_pairwiseTran.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()

################################## R post #####################################
in.dat <- df %>%
  filter(response_mpr=="1",treatment_stage=="post",anatomic_site=="tumor") %>%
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
pdf(file="plots/R_post_pairwiseTran.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()

################################## NR pre #####################################
in.dat <- df %>%
  filter(response_mpr=="0",treatment_stage=="pre") %>%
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
pdf(file="plots/NR_pre_pairwiseTran.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()

################################## NR on #####################################
in.dat <- df %>%
  filter(response_mpr=="0",treatment_stage=="on") %>%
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
pdf(file="plots/NR_on_pairwiseTran.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()

################################## NR post #####################################
in.dat <- df %>%
  filter(response_mpr=="0",treatment_stage=="post",anatomic_site=="tumor") %>%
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
pdf(file="plots/NR_post_pairwiseTran.pdf",width = 8,height = 8,onefile = F)
Startrac::plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()

