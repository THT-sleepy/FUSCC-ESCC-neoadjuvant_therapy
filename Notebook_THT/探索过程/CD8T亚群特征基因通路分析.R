### 主要是看一下各个亚群的高表达基因富集在什么通路，先以c01为例分析下
## THT 2026.8.22

## 目录
## 1 计算每个亚群的特征基因
## 2 对c01的上调基因进行ORA-GO+Reactome

### loading pkgs
library(Seurat)
library(UCell)
library(dplyr)
library(stringr)
library(ggpubr)
library(rstatix)
library(patchwork)
library(tibble)
library(purrr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ReactomePA)
library(enrichplot)
library(ggplot2)
library(stringr)


setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

### loading files
Tcell_seurat_obj <- readRDS("RData/CD8T_reanno.rds") #实际上是CD8T
#先标化
Tcell_seurat_obj <- UpdateSeuratObject(Tcell_seurat_obj) 
Tcell_seurat_obj <- NormalizeData(object = Tcell_seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
unique(Tcell_seurat_obj$minor_celltype)

df_gex <- read.delim(
  "input/df_CD8T_225.tsv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

head(df_gex)
colnames(df_gex)

df_gex_update <- df_gex %>%
  transmute(
    cell_id = trimws(as.character(cell_id)),
    minor_celltype_new = trimws(as.character(minor_celltype))
  ) %>%
  filter(
    !is.na(cell_id),
    cell_id != "",
    !is.na(minor_celltype_new),
    minor_celltype_new != ""
  )
duplicated_annotations <- df_gex_update %>%
  count(cell_id, name = "n_annotations") %>%
  filter(n_annotations > 1)

print(duplicated_annotations)

head(colnames(Tcell_seurat_obj))
head(rownames(Tcell_seurat_obj@meta.data))
identical(
  colnames(Tcell_seurat_obj),
  rownames(Tcell_seurat_obj@meta.data)
)

seurat_cell_ids <- colnames(Tcell_seurat_obj)

n_matched <- sum(
  seurat_cell_ids %in% df_gex_update$cell_id
)

cat("Seurat对象细胞数：", length(seurat_cell_ids), "\n")
cat("新注释文件细胞数：", nrow(df_gex_update), "\n")
cat("成功匹配细胞数：", n_matched, "\n")
cat(
  "匹配比例：",
  round(n_matched / length(seurat_cell_ids) * 100, 2),
  "%\n"
)
if(0){
## 备份原来的注释
if ("minor_celltype" %in% colnames(Tcell_seurat_obj@meta.data)) {
  Tcell_seurat_obj$minor_celltype_original <- as.character(
    Tcell_seurat_obj$minor_celltype
  )
} else {
  Tcell_seurat_obj$minor_celltype_original <- NA_character_
}
## 创建映射
minor_celltype_map <- setNames(
  df_gex_update$minor_celltype_new,
  df_gex_update$cell_id
)

new_annotation <- unname(
  minor_celltype_map[colnames(Tcell_seurat_obj)]
)
updated_minor_celltype <- as.character(
  Tcell_seurat_obj$minor_celltype_original
)

matched_index <- !is.na(new_annotation)

updated_minor_celltype[matched_index] <- new_annotation[matched_index]

Tcell_seurat_obj$minor_celltype <- updated_minor_celltype

cat("成功更新的细胞数：", sum(matched_index), "\n")
cat("未匹配、保留原注释的细胞数：", sum(!matched_index), "\n")
}
#-------------------------------------------------------------------------------
## 1 计算每个亚群的特征基因
#-------------------------------------------------------------------------------
cd8_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG",
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2"
)

# 检查这些亚群是否都存在
setdiff(
  cd8_clts,
  unique(as.character(Tcell_seurat_obj$minor_celltype))
)

# 提取这7个CD8 T细胞亚群
cd8_cells <- colnames(Tcell_seurat_obj)[
  as.character(Tcell_seurat_obj$minor_celltype) %in% cd8_clts
]

Tcell_cd8_obj <- subset(
  Tcell_seurat_obj,
  cells = cd8_cells
)

Tcell_cd8_obj$minor_celltype <- factor(
  Tcell_cd8_obj$minor_celltype,
  levels = cd8_clts
)

Idents(Tcell_cd8_obj) <- "minor_celltype"

table(Idents(Tcell_cd8_obj))

cd8_markers_all <- FindAllMarkers(
  object = Tcell_cd8_obj,
  assay = "RNA",
  slot = "data",
  only.pos = FALSE,
  logfc.threshold = 0,
  min.pct = 0,
  return.thresh = 1,
  verbose = TRUE
)
head(cd8_markers_all)
colnames(cd8_markers_all)

## 筛选上调的基因
cd8_markers_up <- cd8_markers_all %>%
  filter(
    avg_log2FC > 0.5,
    p_val_adj < 0.05
  ) %>%
  arrange(cluster, desc(avg_log2FC))
cd8_markers_up %>%
  count(cluster, name = "n_marker_genes") %>%
  print(n = Inf)

## 分别保存每个亚群的特征基因
marker_list <- split(
  cd8_markers_up,
  cd8_markers_up$cluster
)

walk(
  names(marker_list),
  function(cluster_name) {
    
    # 将文件名中的特殊字符替换为下划线
    safe_name <- gsub(
      "[^A-Za-z0-9_-]",
      "_",
      cluster_name
    )
    
    write.csv(
      marker_list[[cluster_name]],
      file = paste0(
        "tmp/CD8_markers/",
        safe_name,
        "_up_genes.csv"
      ),
      row.names = FALSE
    )
  }
)

#-------------------------------------------------------------------------------
# 2 ORA(超几何检验富集)
#-------------------------------------------------------------------------------
## 拿到特征基因
target_cluster <- "CD8_c01_Tem/Teff_CXCR4"

c01_genes_symbol <- cd8_markers_up %>%
  dplyr::filter(cluster == target_cluster) %>%
  dplyr::pull(gene) %>%
  as.character() %>%
  unique()

cat("c01用于ORA的特征基因数：", length(c01_genes_symbol), "\n")

head(c01_genes_symbol, 20)

## 过滤掉和上皮相关的所有基因
contamination_gene_pattern <- paste(
  c(
    # 角蛋白及角蛋白相关基因
    "^KRT[0-9]",
    "^KRTAP",
    
    # 上皮标记
    "^EPCAM$",
    "^SFN$",
    "^KLF5$",
    "^GRHL[123]$",
    "^MUC[0-9]",
    "^CLDN[0-9]",
    "^OCLN$",
    "^TJP[123]$",
    "^DSG[0-9]",
    "^DSC[0-9]",
    "^DSP$",
    "^PKP[0-9]",
    "^JUP$",
    "^SPRR",
    "^LCE",
    "^IVL$",
    "^LOR$",
    "^FLG$",
    "^TGM[0-9]",
    
    # 常见成纤维/基质标记
    "^COL[0-9]",
    "^DCN$",
    "^LUM$",
    "^COL1A1$",
    "^COL1A2$",
    "^COL3A1$",
    "^COL6A",
    "^FAP$",
    "^PDGFRA$",
    "^PDGFRB$",
    "^THY1$",
    "^POSTN$",
    "^FN1$",
    "^BGN$",
    "^SPARC$",
    "^VCAN$",
    "^TAGLN$",
    "^ACTA2$",
    "^MYL9$"
  ),
  collapse = "|"
)

## 拿到背景基因
c01_universe_symbol <- cd8_markers_all %>%
  dplyr::filter(cluster == target_cluster) %>%
  dplyr::pull(gene) %>%
  as.character() %>%
  unique()

cat("背景基因数：", length(c01_universe_symbol), "\n")

## 确认特征基因都在背景基因内
c01_genes_symbol <- intersect(
  c01_genes_symbol,
  c01_universe_symbol
)

cat("与背景基因匹配后的目标基因数：", length(c01_genes_symbol), "\n")


## 过滤掉和上皮相关的所有基因
contamination_gene_pattern <- paste(
  c(
    # 角蛋白及角蛋白相关基因
    "^KRT[0-9]",
    "^KRTAP",
    
    # 上皮标记
    "^EPCAM$",
    "^SFN$",
    "^KLF5$",
    "^GRHL[123]$",
    "^MUC[0-9]",
    "^CLDN[0-9]",
    "^OCLN$",
    "^TJP[123]$",
    "^DSG[0-9]",
    "^DSC[0-9]",
    "^DSP$",
    "^PKP[0-9]",
    "^JUP$",
    "^SPRR",
    "^LCE",
    "^IVL$",
    "^LOR$",
    "^FLG$",
    "^TGM[0-9]",
    
    # 常见成纤维/基质标记
    "^COL[0-9]",
    "^DCN$",
    "^LUM$",
    "^COL1A1$",
    "^COL1A2$",
    "^COL3A1$",
    "^COL6A",
    "^FAP$",
    "^PDGFRA$",
    "^PDGFRB$",
    "^THY1$",
    "^POSTN$",
    "^FN1$",
    "^BGN$",
    "^SPARC$",
    "^VCAN$",
    "^TAGLN$",
    "^ACTA2$",
    "^MYL9$"
  ),
  collapse = "|"
)

c01_genes_symbol_clean <- c01_genes_symbol[
  !str_detect(
    c01_genes_symbol,
    regex(contamination_gene_pattern, ignore_case = TRUE)
  )
]

c01_universe_symbol_clean <- c01_universe_symbol[
  !str_detect(
    c01_universe_symbol,
    regex(contamination_gene_pattern, ignore_case = TRUE)
  )
]

cat(
  "过滤前目标基因数：",
  length(c01_genes_symbol),
  "\n"
)

cat(
  "过滤后目标基因数：",
  length(c01_genes_symbol_clean),
  "\n"
)



## Symbol转换为Entrez ID
c01_gene_mapping <- clusterProfiler::bitr(
  c01_genes_symbol_clean,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

c01_universe_mapping <- clusterProfiler::bitr(
  c01_universe_symbol_clean,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
) %>%
  dplyr::distinct(ENTREZID, .keep_all = TRUE)

c01_entrez <- unique(c01_gene_mapping$ENTREZID)
c01_universe_entrez <- unique(c01_universe_mapping$ENTREZID)

cat("输入Symbol数：", length(c01_genes_symbol), "\n")
cat("成功转换的目标Entrez ID数：", length(c01_entrez), "\n")
cat("背景Symbol数：", length(c01_universe_symbol), "\n")
cat("成功转换的背景Entrez ID数：", length(c01_universe_entrez), "\n")

## GO富集分析
## GO biological process(什么细胞成分的意义不大不需要看了)
ego_bp <- enrichGO(
  gene = c01_entrez,
  universe = c01_universe_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.20,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)

ego_bp

ego_bp_df <- as.data.frame(ego_bp)

cat("显著GO BP条目数：", nrow(ego_bp_df), "\n")

head(
  ego_bp_df[
    order(ego_bp_df$p.adjust),
  ],
  20
)

## Reactome 富集分析
reactome_result <- ReactomePA::enrichPathway(
  gene = c01_entrez,
  universe = c01_universe_entrez,
  organism = "human",
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff = 0.20,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)

reactome_result

## 绘制富集的气泡图
## GO BP
if (nrow(as.data.frame(ego_bp)) > 0) {
  
  p_go_bp <- enrichplot::dotplot(
    ego_bp,
    showCategory = 20,
    orderBy = "GeneRatio"
  ) +
    labs(
      title = "GO Biological Process Enrichment",
      subtitle = "CD8_c01_Tem/Teff_CXCR4 marker genes"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      plot.subtitle = element_text(
        hjust = 0.5
      ),
      axis.text.y = element_text(size = 9)
    )
  
  print(p_go_bp)
  
  ggsave(
    "tmp/CD8_markers/c01_ORA/c01_GO_BP_dotplot.pdf",
    p_go_bp,
    width = 9,
    height = 7
  )
}
### 去除含义相近的通路
if (nrow(as.data.frame(ego_bp)) > 0) {
  
  ego_bp_simplified <- clusterProfiler::simplify(
    ego_bp,
    cutoff = 0.7,
    by = "p.adjust",
    select_fun = min,
    measure = "Wang"
  )
  
  write.csv(
    as.data.frame(ego_bp_simplified),
    "tmp/CD8_markers/c01_ORA/c01_GO_BP_ORA_simplified.csv",
    row.names = FALSE
  )
  
  p_go_bp_simplified <- enrichplot::dotplot(
    ego_bp_simplified,
    showCategory = 20
  ) +
    labs(
      title = "Simplified GO Biological Process Enrichment",
      subtitle = "CD8_c01_Tem/Teff_CXCR4 marker genes"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )
  
  print(p_go_bp_simplified)
  
  ggsave(
    "tmp/CD8_markers/c01_ORA/c01_GO_BP_simplified_dotplot.pdf",
    p_go_bp_simplified,
    width = 9,
    height = 7
  )
}



## Reactome
if (nrow(as.data.frame(reactome_result)) > 0) {
  
  p_reactome <- enrichplot::dotplot(
    reactome_result,
    showCategory = 20,
    orderBy = "GeneRatio"
  ) +
    labs(
      title = "Reactome Pathway Enrichment",
      subtitle = "CD8_c01_Tem/Teff_CXCR4 marker genes"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      plot.subtitle = element_text(
        hjust = 0.5
      ),
      axis.text.y = element_text(size = 9)
    )
  
  print(p_reactome)
  
  ggsave(
    "tmp/CD8_markers/c01_ORA/c01_Reactome_dotplot.pdf",
    p_reactome,
    width = 9,
    height = 7
  )
}



