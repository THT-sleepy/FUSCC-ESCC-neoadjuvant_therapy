###此脚本主要是把rds文件转为h5ad文件
library(Seurat)
library(SeuratData)
library(SeuratDisk) #需通过github安装，直接复制Readme里的命令就ok
library(sceasy)
library(reticulate)
conda_env_name <- "sc_preprocess"
use_condaenv(condaenv = conda_env_name, required = TRUE)

rds <- readRDS("tmp/CD8T_human_ref_v1.rds") 

sceasy::convertFormat(rds, from="seurat", to="anndata",
                      outFile='tmp/ref_TILAtlas_human_cd8t.h5ad')

#### 导出mana的barcode文件为csv
rds_test <- readRDS("tmp/mana_barcodes.rds")
mana_barcodes <- as.data.frame(rds_test)
write.csv(mana_barcodes,file = "tmp/mana_barcodes.csv",quote = F,row.names = F)

library(stringr)

# 使用 str_split_i (提取分割后的第1项)
rds_test$NewCol <- str_split_i(rds_test[, 1], "_", 1)

# 查看结果
print(df$NewCol)
# 输出: [1] "Gene"    "Protein" "Cell"
rds_test1 <- readRDS("tmp/GSE176021_CD8_annotations.rds")
cd8_barcodes <- as.data.frame(rds_test1)
cd8_barcodes$barcode <- rownames(cd8_barcodes)
write.csv(cd8_barcodes,file = "tmp/cd8_barcodes.csv",quote = F,row.names = F)


df <- read.delim("~/1000_noncoding/3.SV_analysis/1.resources/new_mut_fus_combined.txt")
df <- df[df$Hugo_Symbol=="KRAS",]
df <- na.omit(df)
write.csv(df,file = "~/FUSCC-ESCC-neoadjuvant_thrapy/tmp/1000_KRAS_toCH.csv")
df_clin <- read.delim("~/1000_noncoding/3.SV_analysis/1.resources/clin_info_1000_with_pathway_with_gene.txt")
