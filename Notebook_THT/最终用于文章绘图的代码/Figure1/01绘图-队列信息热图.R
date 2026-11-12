### 绘制一个队列信息的热图，展示每个患者的疗效情况和样本情况
### THT 2026.9.17

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")


library(ComplexHeatmap)
library(grid)
library(dplyr)
library(circlize)

############################################################
## 1. Read data
############################################################

df <- read.delim(
  "input/clin_metadata_merge2026917.tsv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

############################################################
## 2. Standardize values
############################################################

df$pCR <- as.character(df$pCR)
df$MPR <- as.character(df$MPR)

df$pCR[is.na(df$pCR)] <- "N.A."
df$MPR[is.na(df$MPR)] <- "N.A."

############################################################
## 3. Define patient groups
############################################################
## 1) pCR group: pCR == 1
## 2) MPR group: pCR == 0 & MPR == 1
## 3) Non-MPR group: MPR == 0
## 4) N.A. group: MPR == "N.A."

df <- df %>%
  mutate(
    patient_group = case_when(
      pCR == "1" ~ "pCR",
      pCR == "0" & MPR == "1" ~ "MPR",
      MPR == "0" ~ "Non-MPR",
      MPR == "N.A." ~ "N.A.",
      TRUE ~ "N.A."
    )
  )

df$patient_group <- factor(
  df$patient_group,
  levels = c("pCR", "MPR", "Non-MPR", "N.A.")
)

############################################################
## 4. Order patients within groups
############################################################

df <- df %>%
  arrange(patient_group, patient_number)

############################################################
## 5. Build annotation matrix
############################################################
## rows = variables
## columns = patients

anno_df <- data.frame(
  `pCR` =
    ifelse(df$pCR == "1", "Response",
           ifelse(df$pCR == "0", "No Response", "N.A.")),
  
  `MPR` =
    ifelse(df$MPR == "1", "Response",
           ifelse(df$MPR == "0", "No Response", "N.A.")),
  
  `PreTx tumor` =
    ifelse(df$`preT.n.34.` == 1, "Present", "Absent"),
  
  `OnTx tumor` =
    ifelse(df$`onT.n.29.` == 1, "Present", "Absent"),
  
  `PostTx tumor` =
    ifelse(df$`postT.n.31.` == 1, "Present", "Absent"),
  
  `PostTx blood` =
    ifelse(df$`postB.n.26.` == 1, "Present", "Absent"),
  
  check.names = FALSE
)

mat <- t(as.matrix(anno_df))
colnames(mat) <- df$patient_number

############################################################
## 6. Define row split
############################################################

row_split <- factor(
  c(
    "Response metrics", "Response metrics",
    "Sample collection", "Sample collection",
    "Sample collection", "Sample collection"
  ),
  levels = c("Response metrics", "Sample collection")
)

############################################################
## 7. Define colors
############################################################

col_map <- c(
  "Response"      = "#E0823A",
  "No Response"  = "#d9d9d9",
  "N.A."     = "white",
  "Present"  = "#5778A2",
  "Absent"   = "#d9d9d9"
)


############################################################
## 8. Draw heatmap
############################################################


ht <- Heatmap(
  mat,
  name = "Color key",
  col = col_map,
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  row_split = row_split,
  column_split = df$patient_group,
  
  row_gap = unit(2, "mm"),
  column_gap = unit(1, "mm"),
  
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  
  show_row_names = TRUE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 6),
  
  show_column_names = TRUE,
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 5),
  
  rect_gp = gpar(
    col = "black",
    lwd = 0.8
  ),
  
  row_title =NULL,
  
  column_title = NULL,
  
  show_heatmap_legend = FALSE,
  
  width = unit(ncol(mat) * 2.5, "mm"),
  height = unit(nrow(mat) * 5, "mm")
)
lgd_response <- Legend(
  title = NULL,
  at = c("Response", "No Response", "N.A."),
  labels = c("Response", "No Response", "N.A."),
  legend_gp = gpar(
    fill = c(
      col_map["Response"],
      col_map["No Response"],
      col_map["N.A."]
    ),
    col = "#BDBDBD",
    lwd = 0.8
  ),
  grid_width = unit(3, "mm"),
  grid_height = unit(3, "mm"),
  labels_gp = gpar(fontsize = 6),
  border = "black"
)

lgd_sample <- Legend(
  title = NULL,
  at = c("Present", "Absent"),
  labels = c("Present", "Absent"),
  legend_gp = gpar(
    fill = c(
      col_map["Present"],
      col_map["Absent"]
    ),
    col = "#BDBDBD",
    lwd = 0.8
  ),
  grid_width = unit(3, "mm"),
  grid_height = unit(3, "mm"),
  labels_gp = gpar(fontsize = 6),
  border = "black"
)
############################################################
## 9. Save
############################################################

pdf("output/patient_annotation_heatmap_split.pdf", width = 14/2.54, height = 4.5/2.54)
draw(
  ht,
  heatmap_legend_list = list(
    lgd_response,
    lgd_sample
  ),
  padding = unit(
    c(2,2,2,2),
    "mm"
  )
)

dev.off()


