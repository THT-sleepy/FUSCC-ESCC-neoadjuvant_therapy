#### 主要是看一下各亚群趋化因子配体在治疗前后的表达变化
### THT 2026/9/8


### Part 1 Seurat预处理
library(Seurat)
library(dplyr)
library(stringr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(patchwork)


seurat_obj <- readRDS(
  "RData/1128_final_escc120_slim.rds"
)

seurat_obj <- UpdateSeuratObject(seurat_obj)

seurat_obj <- NormalizeData(
  seurat_obj,
  normalization.method="LogNormalize",
  scale.factor=10000
)

seurat_obj@meta.data <- seurat_obj@meta.data %>%
  mutate(
    middle_celltype = case_when(
      
      # T cells
      str_detect(minor_celltype, "CD4|CD8|Tprf|Treg") ~ "T",
      
      # NK
      str_detect(minor_celltype, "NK") ~ "NK",
      
      # B cells
      str_detect(minor_celltype, "Bn|Bm|Bp|B cell|Plasma") ~ "B",
      
      # Myeloid
      str_detect(minor_celltype, "DC|Mono|Macro|Mast") ~ "Myeloid",
      
      # Endothelial
      str_detect(minor_celltype, "EC|Endo|Endothelial") ~ "EC",
      
      # Fibroblast
      str_detect(minor_celltype, "Fib") ~ "Fib",
      
      # Pericyte
      str_detect(minor_celltype, "PC|Pericyte") ~ "PC",
      
      # Epithelial
      str_detect(minor_celltype, "Epi|Epithelial") ~ "Epi",
      
      TRUE ~ NA_character_
    )
  )

### Part 2 添加临床信息
## 添加分组 (stage, response, group)
seurat_obj$patient_id <- sub(".*_", "",seurat_obj$sample)

## 修正个别异常的 patient_id
replacements <- c(
  '2284071' = '2284017',
  '2306458' = '2306548',
  '2282682' = '2286282'
)
seurat_obj$patient_id<- ifelse(seurat_obj$patient_id %in% names(replacements), replacements[seurat_obj$patient_id], seurat_obj$patient_id)

df_clin <- read.csv("input/clin_metadata.csv")  #疗效信息
# A. 添加 MPR 信息
seurat_obj$response_mpr <- df_clin$MPR[match(seurat_obj$patient_id, df_clin$patient_id)]
seurat_obj$treatment_stage <- case_when(
  str_detect(seurat_obj$sample, regex("preC1", ignore_case = TRUE)) ~ "Pre",
  str_detect(seurat_obj$sample, regex("PreC2", ignore_case = TRUE)) ~ "On",  # 对应 On
  str_detect(seurat_obj$sample, regex("op", ignore_case = TRUE))    ~ "Post",
  TRUE ~ NA_character_ # 匹配不到的设为 NA
)
seurat_obj$group <- case_when(
  seurat_obj$response_mpr == 0 & seurat_obj$treatment_stage == "Pre"  ~ "NR.Pre",
  seurat_obj$response_mpr == 0 & seurat_obj$treatment_stage == "On"   ~ "NR.On",
  seurat_obj$response_mpr == 0 & seurat_obj$treatment_stage == "Post" ~ "NR.Post",
  seurat_obj$response_mpr == 1 & seurat_obj$treatment_stage == "Pre"  ~ "R.Pre",
  seurat_obj$response_mpr == 1 & seurat_obj$treatment_stage == "On"   ~ "R.On",
  seurat_obj$response_mpr == 1 & seurat_obj$treatment_stage == "Post" ~ "R.Post",
  TRUE ~ NA_character_
)

seurat_obj <- subset(
  seurat_obj,
  subset =
    !grepl("pbmc", sample, ignore.case = TRUE) &
    !is.na(group)
)

target_order <- c(
  "NR.Pre",
  "NR.On",
  "NR.Post",
  "R.Pre",
  "R.On",
  "R.Post"
)


###Part 3 ligand panel
ligand_panel <- c(
  
  "CCL1","CCL2","CCL3","CCL4",
  "CCL5","CCL7","CCL8",
  "CCL11","CCL13","CCL14",
  "CCL15","CCL16","CCL17",
  "CCL18","CCL19","CCL20",
  "CCL21","CCL22","CCL23",
  "CCL24","CCL25","CCL26",
  "CCL27","CCL28",
  
  "CXCL1","CXCL2","CXCL3",
  "CXCL5","CXCL6","CXCL8",
  "CXCL9","CXCL10",
  "CXCL11","CXCL12",
  "CXCL13","CXCL14",
  "CXCL16","CXCL17",
  
  "CX3CL1",
  
  "XCL1",
  "XCL2"
)

#### Part 4 提取sample平均表达
calculate_ligand_expression <- function(
    obj,
    genes,
    group_column
){
  
  library(Matrix)
  library(dplyr)
  library(tidyr)
  
  
  expr <- GetAssayData(
    obj,
    assay="RNA",
    layer="data"
  )
  
  
  meta <- obj@meta.data
  
  
  keep_gene <- intersect(
    genes,
    rownames(expr)
  )
  
  
  if(length(keep_gene)==0){
    stop("No genes found")
  }
  
  
  # 保证matrix格式
  expr_sub <- expr[keep_gene, , drop=FALSE]
  
  
  # 关键修改：
  # 用 Matrix::t 后直接转data.frame
  expr_df <- as.data.frame(
    Matrix::t(expr_sub)
  )
  
  
  # 修正列名
  colnames(expr_df) <- keep_gene
  
  
  # 加metadata
  expr_df$sample <- meta$sample
  expr_df$group <- meta[[group_column]]
  expr_df$middle_celltype <- meta$middle_celltype
  
  
  
  expr_long <- expr_df %>%
    pivot_longer(
      cols = all_of(keep_gene),
      names_to = "gene",
      values_to = "expression"
    )
  
  
  expr_long %>%
    group_by(
      sample,
      group,
      middle_celltype,
      gene
    ) %>%
    summarise(
      expression=mean(expression),
      .groups="drop"
    )
  
}

### Part 5 整个tumor ligand变化
ligand_sample <- calculate_ligand_expression(
  seurat_obj,
  ligand_panel,
  "group"
)
tumor_ligand <- ligand_sample %>%
  group_by(
    sample,
    group,
    gene
  )%>%
  summarise(
    expression=mean(expression),
    .groups="drop"
  )

### Part 6 绘制肿瘤样本趋化因子配体表达的panel
plot_ligand <- function(ligand_name){
  df <- tumor_ligand %>%
    filter(
      gene == ligand_name
    ) %>%
    mutate(
      group=factor(
        group,
        levels=target_order
      )
    )
  
  
  comparisons_use <- list(
    c("NR.Pre","NR.Post"),
    c("R.Pre","R.Post"),
    c("NR.Post","R.Post")
  )
  
  
  # 检查每个比较是否有足够样本
  
  valid_comparisons <- comparisons_use[
    sapply(
      comparisons_use,
      function(comp){
        
        all(
          comp %in% unique(df$group)
        ) &&
          all(
            table(df$group)[comp] >= 2
          )
      }
    )
  ]
  
  
  if(length(valid_comparisons)>0){
    
    stat <- df %>%
      wilcox_test(
        expression ~ group,
        comparisons = valid_comparisons
      )
    
  }else{
    
    stat <- NULL
    
  }
  
  
  p <- ggplot(
    df,
    aes(
      x = group,
      y = expression,
      color = group
    )
  ) +
    
    geom_boxplot(
      fill = NA,
      outlier.shape = NA,
      linewidth = 0.6
    ) +
    
    geom_point(
      size = 2,
      position = position_jitter(width = 0.1)
    ) +
    
    geom_line(
      aes(group = sample),
      color = "grey70",
      linewidth = 0.5
    ) +
    scale_color_manual(
      values = c(
        "NR.Pre"="#7AA6DCFF",
        "NR.On"="#0073C2FF",
        "NR.Post"="#003C67FF",
        "R.Pre"="#CD534CFF",
        "R.On"="#A73030FF",
        "R.Post"="#810D14FF"
      )
    ) +
    
    theme_pubr() +
    
    labs(
      title = ligand_name,
      x = "",
      y = "Expression in whole tumor sample"
    ) +
    
    theme(
      legend.position = "none",
      axis.text.x =
        element_text(
          angle = 45,
          hjust = 1,
          vjust = 1
        ),
      plot.title =
        element_text(
          hjust = 0.5,
          size = 14
        )
    )
  if(!is.null(stat)){
    
    p <- p +
      stat_compare_means(
        comparisons=valid_comparisons,
        method="wilcox.test",
        label="p.format",
        size=3
      )
    
  }
  
  return(p)
  
}

plots <- lapply(
  ligand_panel,
  function(x){
    plot_ligand(x)
  }
)


pdf(
  "output/tumor_ligand_dynamic.pdf",
  width=12,
  height=50
)

wrap_plots(
  plots,
  ncol=4
)

dev.off()

############################################################
## Part7 CXCL12 expression across middle_celltypes
############################################################
cxcl12_expr <- calculate_ligand_expression(
  seurat_obj,
  genes = "CXCL12",
  group_column = "group"
)


head(cxcl12_expr)
cxcl12_df <- cxcl12_expr %>%
  filter(
    gene == "CXCL12",
    middle_celltype %in%
      c(
        "T",
        "NK",
        "B",
        "Myeloid",
        "EC",
        "Epi",
        "PC",
        "Fib"
      )
  ) %>%
  mutate(
    group = factor(
      group,
      levels=c(
        "NR.Pre",
        "NR.On",
        "NR.Post",
        "R.Pre",
        "R.On",
        "R.Post"
      )
    )
  )
table(cxcl12_df$middle_celltype)

head(cxcl12_df)
my_comparisons <- list(
  c("NR.Pre","NR.Post"),
  c("R.Pre","R.Post"),
  c("NR.Post","R.Post")
)


stat_cxcl12 <- cxcl12_df %>%
  group_by(middle_celltype) %>%
  wilcox_test(
    expression ~ group,
    comparisons = my_comparisons
  ) %>%
  add_significance("p") %>%
  mutate(
    p_label = ifelse(
      p < 0.001,
      "<0.001",
      sprintf("%.3f",p)
    )
  )


stat_cxcl12

############################################################
## CXCL12 plot
############################################################


p_cxcl12 <- ggplot(
  cxcl12_df,
  aes(
    x=group,
    y=expression,
    color=group
  )
)+
  
  
  geom_boxplot(
    fill=NA,
    outlier.shape=NA,
    linewidth=0.5
  )+
  
  
  geom_point(
    size=1.8,
    position=position_jitter(
      width=0.1
    )
  )+
  
  
  # 同一patient不同stage连线
  geom_line(
    aes(
      group=sample
    ),
    color="grey70",
    linewidth=0.4
  )+
  
  
  stat_compare_means(
    comparisons=my_comparisons,
    method="wilcox.test",
    label="p.format",
    size=3
  )+
  
  
  scale_color_manual(
    values=c(
      "NR.Pre"="#7AA6DCFF",
      "NR.On"="#0073C2FF",
      "NR.Post"="#003C67FF",
      "R.Pre"="#CD534CFF",
      "R.On"="#A73030FF",
      "R.Post"="#810D14FF"
    )
  )+
  
  
  facet_wrap(
    ~middle_celltype,
    nrow=2,
    scales="free_y"
  )+
  
  
  theme_pubr()+
  
  
  labs(
    x="",
    y="CXCL12 expression",
    title="CXCL12 expression across tumor cell populations"
  )+
  
  
  theme(
    legend.position="none",
    
    strip.background=element_blank(),
    
    strip.text=
      element_text(
        size=12
      ),
    
    axis.text.x=
      element_text(
        angle=45,
        hjust=1,
        vjust=1,
        size=10
      ),
    
    axis.text.y=
      element_text(
        size=10
      ),
    
    plot.title=
      element_text(
        hjust=0.5,
        size=15
      )
  )


p_cxcl12


ggsave(
  "output/CXCL12_expression_by_middle_celltype.pdf",
  p_cxcl12,
  width=10,
  height=7
)
