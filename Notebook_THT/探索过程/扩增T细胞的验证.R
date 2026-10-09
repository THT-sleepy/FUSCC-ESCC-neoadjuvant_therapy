### 在我们的数据集里，CD8T整体的克隆扩增和MPR没有明显的关系，在pabo数据看一下是否这样

##目录
### 0 导入包和整理数据
### 1 CD8T STARTRAC-expa和gini指数 post 和病理缓解率的关系(相关性点图+R vs NR箱线图)

### loading pkgs
library(dplyr)
library(stringr)

### loading files

### TCR数据
df_tcr <- read.csv("/home/data/t190513/YJT/data/fuscc_escc_msd_tcr/aggr/filtered_contig_annotations.csv")

### 看一下是不是raw_clonotype_id只对应一个样本
clonotype_multi_donor <- df_tcr %>%
  filter(
    !is.na(raw_clonotype_id),
    raw_clonotype_id != "",
    !is.na(donor),
    donor != ""
  ) %>%
  distinct(raw_clonotype_id, donor) %>%
  count(raw_clonotype_id, name = "n_donor") %>%
  filter(n_donor > 1)

clonotype_multi_donor

### 都是只对应一个，那其实直接使用raw_clonotype_id就可以了

### 注释数据
df_anno <- read.delim("input/pabo_data/EESCC_scRNA_current38_20260720_obs_CellTypist_UMAP.tsv")

### 整合到一起并筛选肿瘤数据


# 1. 在df_tcr中生成与df_anno对应的cell_id：
#    donor和barcode使用“-”连接
df_tcr2 <- df_tcr %>%
  mutate(
    donor = trimws(as.character(donor)),
    barcode = trimws(as.character(barcode)),
    raw_clonotype_id = na_if(
      trimws(as.character(raw_clonotype_id)),
      ""
    ),
    cell_id = paste(
      donor,
      barcode,
      sep = "-"
    )
  ) %>%
  select(
    cell_id,
    raw_clonotype_id
  ) %>%
  distinct()

# 2. 检查同一个cell_id是否对应多个raw_clonotype_id
conflicting_cells <- df_tcr2 %>%
  filter(!is.na(raw_clonotype_id)) %>%
  group_by(cell_id) %>%
  summarise(
    n_clonotype = n_distinct(raw_clonotype_id),
    raw_clonotype_ids = paste(
      sort(unique(raw_clonotype_id)),
      collapse = ", "
    ),
    .groups = "drop"
  ) %>%
  filter(n_clonotype > 1)

if (nrow(conflicting_cells) > 0) {
  print(conflicting_cells)
  stop("部分cell_id对应多个raw_clonotype_id，请先检查。")
}

# 每个cell_id只保留一行
df_tcr2 <- df_tcr2 %>%
  group_by(cell_id) %>%
  summarise(
    raw_clonotype_id = first(
      raw_clonotype_id[!is.na(raw_clonotype_id)],
      default = NA_character_
    ),
    .groups = "drop"
  )

# 3. 检查df_anno中的cell_id是否唯一
if (anyDuplicated(df_anno$cell_id) > 0) {
  warning("df_anno中存在重复cell_id，整合后这些细胞仍会保留多行。")
}

# 如果df_anno原来已有raw_clonotype_id，先删除，避免产生.x和.y
df_anno2 <- df_anno %>%
  select(-any_of("raw_clonotype_id")) %>%
  mutate(
    cell_id = trimws(as.character(cell_id))
  ) %>%
  left_join(
    df_tcr2,
    by = "cell_id"
  )

# 4. 筛选肿瘤组织且具有raw_clonotype_id的细胞
df_anno_tumor_tcr <- df_anno2 %>%
  filter(
    str_to_lower(trimws(as.character(tissue_type))) == "tumor",
    !is.na(raw_clonotype_id),
    raw_clonotype_id != ""
  )

# 5. 查看匹配结果
cat("df_anno总行数：", nrow(df_anno), "\n")
cat(
  "成功匹配raw_clonotype_id的行数：",
  sum(!is.na(df_anno2$raw_clonotype_id)),
  "\n"
)
cat(
  "筛选后tumor且有TCR信息的行数：",
  nrow(df_anno_tumor_tcr),
  "\n"
)

head(df_anno_tumor_tcr)

