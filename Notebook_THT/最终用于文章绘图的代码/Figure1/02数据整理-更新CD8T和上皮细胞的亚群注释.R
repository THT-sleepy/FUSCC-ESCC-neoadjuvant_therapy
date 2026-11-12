### 姚均天师弟使用sample by sample的infercnv重新定义了肿瘤细胞，所以这里需要更新一下肿瘤细胞的注释

### 目录
### 1 更新上皮注释
### 2 更新CD8T注释
### 3 更新所有minor_celltype的序号
### 4 生成middle_celltype

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")
df_old <- read.delim("input/df_1216.tsv")

#-------------------------1 更新上皮注释--------------------------------------#

### 先看下原本的上皮细胞数目
table(df_old$major_celltype)

#Epithelial cell 
# 276351

### 姚师弟是分biospy和tumor两类去弄的
biopsy_data <- read.csv("~/FUSCC-ESCC-neoadjuvant_thrapy/input/adata_biopsy_cnv_metadata.csv")
head(biopsy_data)
#cell_id            sample cnv_malignant
#1 AAACCTGAGGAGTTTA-1 QBG_preC2_2300416        normal
#2 AAACCTGCAATCTGCA-1 QBG_preC2_2300416        normal
tumor_data <- read.csv("~/FUSCC-ESCC-neoadjuvant_thrapy/input/adata_tumor_cnv_metadata.csv")
head(tumor_data)
#cell_id         sample cnv_malignant
#1 AAACCTGAGAATTCCC-1 PDD_op_2284071        normal
#2 AAACCTGAGACTACAA-1 PDD_op_2284071        normal

combined_data <- rbind(biopsy_data,tumor_data)

table(combined_data$cnv_malignant)
#malignant    normal 
#40879    235472 
#也是276351

all(combined_data$cell_id %in% df_old$cell_id)
# TRUE

df_update_epi <- df_old %>%
  left_join(combined_data[,c("cell_id","cnv_malignant")],by="cell_id") %>%
  mutate(minor_celltype=ifelse(major_celltype=="Epithelial cell" & cnv_malignant=="normal","c51_Epi_Normal",
                        ifelse(major_celltype=="Epithelial cell" & cnv_malignant=="malignant","c52_Epi_Tumor",minor_celltype)
                               ))
table(df_update_epi$minor_celltype)  

#----------------------- 2 更新CD8T 注释--------------------------------------#
df_cd8new <- read.delim('input/df_CD8T_225.tsv',header = T)
df_updated_epi_cd8 <- df_update_epi %>%
  rows_update(
    df_cd8new %>% select(cell_id, minor_celltype), # 只取这两列参与更新
    by = "cell_id"
  )
table(df_updated_epi_cd8$minor_celltype)

#------------------------3 更新所有minor_celltype的序号------------------------#
df_updated_epi_cd8 <- df_updated_epi_cd8 %>%
  mutate(
    minor_celltype = recode(
      minor_celltype,
      
      # ============================================================
      # CD4 T cells
      # ============================================================
      "c01_CD4_Tn_TCF7"       = "CD4_c01_Tn_TCF7",
      "c02_CD4_Tcm_S1PR1"     = "CD4_c02_Tcm_S1PR1",
      "c03_CD4_Tcm_ANXA1"     = "CD4_c03_Tcm_ANXA1",
      "c04_CD4_Tem_NR4A1"     = "CD4_c04_Tem_NR4A1",
      "c05_CD4_Treg_FOXP3"    = "CD4_c05_Treg_FOXP3",
      "c06_CD4_TOX"           = "CD4_c06_TOX",
      
      # ============================================================
      # Proliferating T cells
      # only one subtype -> no numbering
      # ============================================================
      "c14_Tprf_MKI67"        = "Tprf_MKI67",
      
      # ============================================================
      # NK / NKT
      # ============================================================
      "c15_NK_CXXC5"          = "NK_c01_CXXC5",
      "c16_NK/NKT_LAG3"       = "NK_c02_NK/NKT_LAG3",
      "c17_NK_KLRC1"          = "NK_c03_KLRC1",
      "c18_NK_NRGN"           = "NK_c04_NRGN",
      
      # ============================================================
      # B cells
      # ============================================================
      "c19_Bn_TCL1A"          = "B_c01_Bn_TCL1A",
      "c20_Bm_TNFRSF13B"      = "B_c02_Bm_TNFRSF13B",
      "c21_Bm_TUBA1A"         = "B_c03_Bm_TUBA1A",
      "c22_Bp_MZB1"           = "B_c04_Bp_MZB1",
      
      # ============================================================
      # Monocytes
      # ============================================================
      "c23_Mono_CD14"         = "Mono_c01_CD14",
      "c24_Mono_HDAC9"        = "Mono_c02_HDAC9",
      "c25_Mono_FCGR3A"       = "Mono_c03_FCGR3A",
      "c26_Mono_CCL5"         = "Mono_c04_CCL5",
      
      # ============================================================
      # Macrophages
      # ============================================================
      "c27_Macro_C1QC"        = "Macro_c01_C1QC",
      "c28_Macro_G0S2"        = "Macro_c02_G0S2",
      
      # ============================================================
      # Dendritic cells
      # ============================================================
      "c29_cDC1_CADM1"        = "DC_c01_cDC1_CADM1",
      "c30_cDC2_OTUD1"        = "DC_c02_cDC2_OTUD1",
      "c31_cDC2_CD1A"         = "DC_c03_cDC2_CD1A",
      "c32_cDC2_CD1D"         = "DC_c04_cDC2_CD1D",
      "c33_cDC3_LAMP3"        = "DC_c05_cDC3_LAMP3",
      "c34_pDC_MZB1"          = "DC_c06_pDC_MZB1",
      "c35_DC_ECE1"           = "DC_c07_ECE1",
      
      # ============================================================
      # Mast
      # only one subtype
      # ============================================================
      "c36_Mast_KIT"          = "Mast_KIT",
      
      # ============================================================
      # Endothelial cells
      # ============================================================
      "c37_VEC_ACKR1"         = "EC_c01_VEC_ACKR1",
      "c38_VEC_ITPKC"         = "EC_c02_VEC_ITPKC",
      "c39_AEC_GJA4"          = "EC_c03_AEC_GJA4",
      "c40_LEC_PROX1"         = "EC_c04_LEC_PROX1",
      "c41_capEC_RGCC"        = "EC_c05_capEC_RGCC",
      "c42_EC_CSF2RB"         = "EC_c06_CSF2RB",
      "c43_prfEC_MKI67"       = "EC_c07_prfEC_MKI67",
      
      # ============================================================
      # Fibroblasts
      # ============================================================
      "c44_Fib_COL11A1"       = "Fib_c01_COL11A1",
      "c45_Fib_MMP1"          = "Fib_c02_MMP1",
      "c46_Fib_COL6A5"        = "Fib_c03_COL6A5",
      "c47_proFib_CD34"       = "Fib_c04_proFib_CD34",
      "c48_apFib_HLA-DRB1"    = "Fib_c05_apFib_HLA-DRB1",
      
      # ============================================================
      # Pericytes
      # ============================================================
      "c49_PC_RGS5"           = "PC_c01_RGS5",
      "c50_PC_MYH11"          = "PC_c02_MYH11",
      
      # ============================================================
      # Epithelial cells
      # ============================================================
      "c51_Epi_Normal"        = "Epi_c01_Normal",
      "c52_Epi_Tumor"         = "Epi_c02_Tumor"
      
      # CD8已经是新编号，不需要修改
    )
  )

table(df_updated_epi_cd8$minor_celltype)

#-----------------------生成middle_celltype-----------------------------------#
df_updated_epi_cd8 <- df_updated_epi_cd8 %>%
mutate(
  middle_celltype = case_when(
    str_detect(minor_celltype, "CD4") & !str_detect(minor_celltype, "Treg") ~ "CD4+T(excl. Treg)",
    str_detect(minor_celltype, "Treg") ~ "CD4+Treg",
    str_detect(minor_celltype, "CD8") ~ "CD8+T",
    str_detect(minor_celltype, "Tprf") ~ "Tprf",
    str_detect(minor_celltype, "NK") ~ "NK",
    str_detect(minor_celltype, "DC") ~ "DC",
    str_detect(minor_celltype, "Macro") ~ "Mono/Macro",
    str_detect(minor_celltype, "Mono") ~ "Mono/Macro",
    str_detect(minor_celltype, "Bn") ~ "Bn",
    str_detect(minor_celltype, "Bm") ~ "Bm",
    str_detect(minor_celltype, "Bp") ~ "Bp",
    str_detect(minor_celltype, "Mast") ~ "Mast",
    str_detect(minor_celltype, "EC") ~ "EC (excl. Pericyte)",
    str_detect(minor_celltype, "Fib") ~ "Fib",
    str_detect(minor_celltype, "PC") ~ "Pericyte",
    str_detect(minor_celltype, "Normal") ~ "Normal Epi",
    str_detect(minor_celltype, "Tumor") ~ "Malignant Epi",
    TRUE ~ "others" # 如果都不符合，则赋值为 others
  ))
table(df_updated_epi_cd8$middle_celltype)


###保存
write.table(df_updated_epi_cd8,"input/df_2026_919.tsv",sep="\t",row.names = F)


