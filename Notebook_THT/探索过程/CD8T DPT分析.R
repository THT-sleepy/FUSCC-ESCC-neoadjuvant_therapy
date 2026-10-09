###这个脚本主要是把肿瘤内CD8T计算得来的Diffusion map按疗效和阶段绘制
###13/3/2026 THT

##目录
##1 绘制总的Diffusion map(color by亚群by pseudotime) 和分疗效分阶段的Diffusion map
##2 绘制各亚群pseudotime的山脊图
##3 绘制R和NR的pre post密度曲线图
##4 绘制功能基因集打分随DPT的变化情况 按response分组和不分组都画一下

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

##loading pkgs
library(dplyr)
library(ggplot2)
library(patchwork)
library(ggridges)

##loading files
df_gex <- read.delim("input/df_CD8T_225.tsv")
df_dpt <- read.delim("input/df_intumorCD8T_DPT313.tsv")
## set color
cd8t_subtype_col <- c(
  "CD8_c01_Tem/Teff_CXCR4"= '#F2D7D0',
  "CD8_c02_Tem/Teff_CCL5"= '#E8A7BA',
  "CD8_c03_Tex_CXCL13"='#8A7FA0',
  "CD8_c04_Tex_GNLY"= '#F4EFA9',
  "CD8_c05_Tex_IFNG"= '#E77772',
  "CD8_c06_T_IL7R"= '#4D4199',
  "CD8_c07_Temra_FGFBP2"= '#F1B9AE'
)

###################1      DIFFMAP         ##############################
df <- df_gex %>%
  left_join(df_dpt[,c("cell_id","dpt_pseudotime","DIFFMAP1","DIFFMAP2")],by="cell_id") %>%
  filter(!is.na(dpt_pseudotime))
  

##总的

#### color by cluster
pdf(file="output/DIFFMAP_intumorCD8T.pdf",width = 6,height = 5)
df %>% 
  ggplot(aes(x=-DIFFMAP1, y=DIFFMAP2, color=minor_celltype)) + 
  geom_point(size=.5, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  scale_color_manual(values = cd8t_subtype_col, name='Subtypes') + 
  labs(x="DC1",y="DC2",title="Diffusion map")+
  theme( plot.title = element_text(size = 22, hjust = 0.5),
         plot.margin = margin(t = 60, r = 60, b = 60, l = 60, unit = "pt"),
         panel.grid = element_blank(),
         axis.line = element_blank(),        # 去掉坐标轴线条
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 15, face = 'bold'),
         legend.key.size = unit(1.4,'line'),
         legend.text = element_text(size = 16),
         legend.title = element_text(size = 18),
         legend.position = 'none')+
  guides(colour = guide_legend(override.aes = list(size=5, alpha = 1)))
dev.off()

#### color by DPT
pdf(file="output/DIFFMAP_pseudotime_intumorCD8T.pdf",width = 6,height = 5)
df %>% 
  ggplot(aes(x = -DIFFMAP1, y = DIFFMAP2, color = dpt_pseudotime)) + 
  geom_point(size = .5, shape = 16, stroke = 0) + 
  theme_minimal() + # 小箭头坐标轴（若无该 theme，请替换为 theme_minimal() 等）
  labs(x = "", y = "", title = "Pseudotime", color = "DPT") +
  scale_color_gradient(low = "#3c1d52", high = "#f1e90f", na.value = "grey50") +
  theme(
    plot.title = element_text(size = 22, hjust = 0.5),
    plot.margin = margin(t = 60, r = 60, b = 60, l = 60, unit = "pt"),
    panel.grid = element_blank(),
    axis.line = element_blank(),        # 去掉坐标轴线条
    axis.ticks = element_blank(),       # 去掉刻度线
    axis.text = element_blank(),        # 去掉刻度标签（如数值）
    axis.title = element_text(size = 15, face = "bold"),
    legend.key.size = unit(1.4, "line"),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title.align = 0.5
  ) +
  guides(color = guide_colorbar(
    title = "DPT",
    title.position = "bottom",
    title.hjust = 0.5,
    barwidth = 12,
    barheight = 0.5,
    ticks = TRUE,
    label = TRUE
  ))
dev.off()

### 分疗效分阶段
pdf(file="output/DIFFMAP_CD8TbyRbyStage.pdf",width = 8,height = 5)
df %>%
  mutate(Response=ifelse(response_mpr==1,"R",
                         ifelse(response_mpr==0,"NR",NA))) %>%
  mutate(Response=factor(Response,levels=c("R","NR"))) %>%
  filter(!is.na(Response)) %>%
  ggplot(aes(x=-DIFFMAP1, y=DIFFMAP2)) + 
  facet_grid(cols=vars(factor(Stage, levels=c('Pre','On','Post'))),
             rows=vars(Response)) +
  geom_point(aes(x=-DIFFMAP1, y=DIFFMAP2, color=minor_celltype), size=.01, alpha=1) + 
  scale_color_manual(values = cd8t_subtype_col)+
  theme_pubr() +
  labs(x="DC1",y="DC2")+
  theme(plot.title = element_text(size=22,hjust = 0.5),
        strip.text.y= element_text(angle = 0),
        strip.text = element_text(size = 18),
        strip.background =element_rect( color = NA, size = .1), 
        axis.text = element_blank(),
        axis.title = element_text(size = 18),
        axis.line = element_line(size = .8),
        legend.position = 'none',
        legend.key.size = unit(1.4,'line'),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        plot.margin = margin(b=0, l=10, t=10, r=10))
dev.off()

###################2  山脊图 ##############################
pdf(file="output/ridgeplot_CD8T_DPT.pdf",width = 6,height = 5)
df %>%
  mutate(minor_celltype=factor(minor_celltype,
                               levels = c(
                                 "CD8_c01_Tem/Teff_CXCR4",
                                 "CD8_c02_Tem/Teff_CCL5",
                                 "CD8_c03_Tex_CXCL13",
                                 "CD8_c05_Tex_IFNG",
                                 "CD8_c04_Tex_GNLY"       
                               ))) %>%
  ggplot(aes(x = dpt_pseudotime, y = minor_celltype, fill = minor_celltype)) +
  theme_pubr()+
  geom_density_ridges(scale = 3, alpha = 0.7) +
  scale_fill_manual(values = cd8t_subtype_col)+
  labs(x = "DPT", y = "")+
  theme(axis.text.y = element_blank(),
        axis.title = element_text(size = 18),
        axis.line = element_line(size = .8),
        legend.position = 'none')
dev.off()

##3 绘制R和NR的pre post密度曲线图
pdf("output/densityplot_CD8T_DPT.pdf",width = 9,height = 5)
df %>%
  filter(Stage %in% c("Pre","On","Post")) %>%
  mutate(dpt_pseudotime = as.numeric(dpt_pseudotime),
         Stage = factor(Stage, levels = c("Pre", "On","Post"))) %>%
  mutate(Response=ifelse(response_mpr==1,"R",
                         ifelse(response_mpr==0,"NR",NA))) %>%
  mutate(Response=factor(Response,levels=c("R","NR"))) %>%
  filter(!is.na(Response)) %>%
  ggplot(aes(x = dpt_pseudotime, color = Stage, fill = Stage)) +
  facet_wrap(~Response) +
  geom_density(aes(y = ..density..), alpha = 0.35, adjust = 1, size = 0.6, position = "identity") +
  scale_color_manual(values = c("Pre" = "#3c1d52","On"="grey", "Post" = "#f1e90f")) +
  scale_fill_manual(values = c("Pre" = "#3c1d52","On"="grey" ,"Post" = "#f1e90f")) +
  labs(x = "DPT", y = "Density", title = "", color = "Stage", fill = "Stage") +
  theme_pubr() +
  theme(
    axis.title.x = element_text(size=15),
    axis.title.y = element_text(size=15),
    axis.text.x = element_text(size=12), 
    axis.text.y = element_text(size=12),
    strip.text = element_text(size = 18),
    strip.background =element_rect(color = NA, size = .1), 
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  ) +
  guides(color = guide_legend(nrow = 1, byrow = TRUE),
         fill = guide_legend(nrow = 1, byrow = TRUE))
dev.off()


jto_colors <- c(
  "#0073C2FF",  # JTO主蓝（1）
  "#EFC000FF",  # 亮黄（2）
  "#868686FF",  # 深灰（3）
  "#CD534CFF",  # 砖红（4）
  "#7AA6DCFF",  # 浅蓝（5）
  "#003C67FF",  # 藏蓝（6）
  "#A73030FF",  # 暗红（7）
  "#8F7700FF",  # 暗黄（8）
  "#92C6FF",    # 极浅蓝（9）
  "#0055A7FF"   # 深蓝（10）
)

#-------------------------------------------------------------------------------
##4 绘制功能基因集打分随DPT的变化情况 按response分组和不分组都画一下
#-------------------------------------------------------------------------------
### 1. 加载包和Seurat对象
library(Seurat)
library(UCell)
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(readr)
library(ggplot2)
library(mgcv)

dir.create(
  "output",
  recursive = TRUE,
  showWarnings = FALSE
)

Tcell_seurat_obj <- readRDS(
  "RData/CD8T_reanno.rds"
)

Tcell_seurat_obj <- UpdateSeuratObject(
  Tcell_seurat_obj
)

Tcell_seurat_obj <- NormalizeData(
  object = Tcell_seurat_obj,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

### 2. 整理功能基因集

wlh_db <- read_csv(
  "input/王凌华泛癌T-CD8T功能基因.csv",
  show_col_types = FALSE
)

geneset_df_wlh <- wlh_db %>%
  pivot_longer(
    cols = everything(),
    names_to = "geneset",
    values_to = "gene"
  ) %>%
  filter(
    !is.na(gene),
    gene != ""
  )
db <- read_csv(
  "input/Tex_Texp_GeneSet.csv",
  show_col_types = FALSE
)

geneset_df_tex <- db %>%
  pivot_longer(
    cols = everything(),
    names_to = "geneset",
    values_to = "gene"
  ) %>%
  filter(
    !is.na(gene),
    gene != ""
  ) %>%
  mutate(
    geneset = case_when(
      geneset %in% c(
        "Texp signature",
        "Tpex signature",
        "Texp"
      ) ~ "CD8_G",
      
      geneset %in% c(
        "Tex signature",
        "Tex"
      ) ~ "CD8_B",
      
      TRUE ~ geneset
    )
  )
geneset_df <- bind_rows(
  geneset_df_tex,
  geneset_df_wlh
) %>%
  transmute(
    geneset = trimws(as.character(geneset)),
    gene = trimws(as.character(gene))
  ) %>%
  filter(
    geneset != "",
    gene != ""
  ) %>%
  distinct(
    geneset,
    gene
  )

table(geneset_df$geneset)

gene_list <- split(
  geneset_df$gene,
  geneset_df$geneset
)

gene_list <- lapply(
  gene_list,
  function(x) {
    unique(
      intersect(
        x,
        rownames(Tcell_seurat_obj)
      )
    )
  }
)

gene_set_size <- lengths(gene_list)

print(
  sort(
    gene_set_size,
    decreasing = TRUE
  )
)

empty_gene_sets <- names(
  gene_set_size[
    gene_set_size == 0
  ]
)

if (length(empty_gene_sets) > 0) {
  warning(
    "以下基因集没有基因匹配到Seurat对象，已删除：",
    paste(empty_gene_sets, collapse = ", ")
  )
}

gene_list <- gene_list[
  lengths(gene_list) > 0
]

###3. 计算UCell评分
Tcell_seurat_obj <- UCell::AddModuleScore_UCell(
  Tcell_seurat_obj,
  features = gene_list,
  name = NULL
)

score_columns_requested <- c(
  "Activation:Effector function",
  "Adhesion",
  "Anergy",
  "Anti-apoptosis",
  "Chemokine/Chemokine receptor",
  "Cytokine/Cytokine receptor",
  "Cytotoxicity",
  "Exhaustion",
  "Fatty acid metabolism",
  "Glycolysis",
  "IFN Response",
  "MAPK Signaling",
  "Naive",
  "NFKB Signaling",
  "Oxidative phosphorylation",
  "Pro-apoptosis",
  "Senescence",
  "Stress response",
  "TCR Signaling",
  "CD8_B",
  "CD8_G"
)

score_columns <- intersect(
  score_columns_requested,
  colnames(Tcell_seurat_obj@meta.data)
)

missing_score_columns <- setdiff(
  score_columns_requested,
  colnames(Tcell_seurat_obj@meta.data)
)

if (length(missing_score_columns) > 0) {
  warning(
    "以下评分列不存在，将不绘制：",
    paste(missing_score_columns, collapse = ", ")
  )
}

if (length(score_columns) == 0) {
  stop("Seurat对象中没有找到任何指定的UCell评分列。")
}

### 4. 整理肿瘤、拟时序和疗效信息
required_dpt_columns <- c(
  "cell_id",
  "dpt_pseudotime"
)

required_gex_columns <- c(
  "cell_id",
  "Tissue",
  "response_mpr"
)

if (
  !all(required_dpt_columns %in% colnames(df_dpt))
) {
  stop("df_dpt中缺少cell_id或dpt_pseudotime列。")
}

if (
  !all(required_gex_columns %in% colnames(df_gex))
) {
  stop("df_gex中缺少cell_id、Tissue或response_mpr列。")
}

dpt_info <- df_dpt %>%
  transmute(
    cell_id = as.character(cell_id),
    dpt_pseudotime = as.numeric(dpt_pseudotime)
  ) %>%
  filter(
    !is.na(cell_id),
    cell_id != "",
    is.finite(dpt_pseudotime)
  ) %>%
  distinct(
    cell_id,
    .keep_all = TRUE
  )

clinical_cell_info <- df_gex %>%
  transmute(
    cell_id = as.character(cell_id),
    Tissue = as.character(Tissue),
    sample = as.character(sample),
    minor_celltype = as.character(minor_celltype),
    
    Response = case_when(
      response_mpr == 1 ~ "R",
      response_mpr == 0 ~ "NR",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    !is.na(cell_id),
    cell_id != ""
  ) %>%
  distinct(
    cell_id,
    .keep_all = TRUE
  )

seurat_score_data <- Tcell_seurat_obj@meta.data %>%
  rownames_to_column(
    var = "cell_id"
  ) %>%
  mutate(
    cell_id = as.character(cell_id)
  ) %>%
  select(
    cell_id,
    all_of(score_columns)
  )

cell_score_data <- seurat_score_data %>%
  inner_join(
    dpt_info,
    by = "cell_id"
  ) %>%
  inner_join(
    clinical_cell_info,
    by = "cell_id"
  ) %>%
  filter(
    Tissue == "Tumor",
    is.finite(dpt_pseudotime)
  )

cell_score_data <- cell_score_data %>%
  filter(
    str_detect(
      minor_celltype,
      regex("^CD8", ignore_case = TRUE)
    )
  )

cat(
  "Seurat对象细胞数：",
  ncol(Tcell_seurat_obj),
  "\n"
)

cat(
  "有拟时序且为肿瘤来源的CD8 T细胞数：",
  nrow(cell_score_data),
  "\n"
)

table(
  cell_score_data$Response,
  useNA = "always"
)

summary(
  cell_score_data$dpt_pseudotime
)

### 5. 转成长格式
plot_data_long <- cell_score_data %>%
  select(
    cell_id,
    sample,
    minor_celltype,
    Response,
    dpt_pseudotime,
    all_of(score_columns)
  ) %>%
  pivot_longer(
    cols = all_of(score_columns),
    names_to = "Score_Type",
    values_to = "Score_Value"
  ) %>%
  mutate(
    Score_Type = str_remove(
      Score_Type,
      "_UCell$"
    )
  ) %>%
  filter(
    is.finite(Score_Value),
    is.finite(dpt_pseudotime)
  )
###6. 定义安全文件名函数
make_safe_filename <- function(x) {
  
  x %>%
    str_replace_all(
      "[^A-Za-z0-9_-]+",
      "_"
    ) %>%
    str_replace_all(
      "_+",
      "_"
    ) %>%
    str_remove("^_") %>%
    str_remove("_$")
}

###7. 绘制总体拟时序曲线
plot_overall_pseudotime <- function(
    data,
    score_name
) {
  
  df_plot <- data %>%
    filter(
      Score_Type == score_name,
      is.finite(dpt_pseudotime),
      is.finite(Score_Value)
    )
  
  if (nrow(df_plot) < 20) {
    warning(
      score_name,
      "的数据点少于20个，无法稳定拟合。"
    )
    return(NULL)
  }
  
  ggplot(
    df_plot,
    aes(
      x = dpt_pseudotime,
      y = Score_Value
    )
  ) +
    geom_smooth(
      method = "gam",
      formula = y ~ s(
        x,
        bs = "cs",
        k = 6
      ),
      method.args = list(
        method = "REML"
      ),
      se = TRUE,
      level = 0.95,
      color = "#3B6FB6",
      fill = "#9EC1E6",
      alpha = 0.35,
      linewidth = 1.2
    ) +
    labs(
      x = "DPT pseudotime",
      y = "UCell score",
      title = score_name
    ) +
    theme_classic(
      base_size = 14
    ) +
    theme(
      axis.text = element_text(
        color = "black"
      ),
      axis.title = element_text(
        color = "black"
      ),
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.8
      )
    )
}

### 8. 绘制R和NR拟时序曲线
plot_response_pseudotime <- function(
    data,
    score_name
) {
  
  df_plot <- data %>%
    filter(
      Score_Type == score_name,
      !is.na(Response),
      Response %in% c("R", "NR"),
      is.finite(dpt_pseudotime),
      is.finite(Score_Value)
    ) %>%
    mutate(
      Response = factor(
        Response,
        levels = c("R", "NR")
      )
    )
  
  group_counts <- df_plot %>%
    count(
      Response,
      name = "n_cells"
    )
  
  print(
    group_counts %>%
      mutate(
        Score_Type = score_name
      )
  )
  
  if (
    !all(c("R", "NR") %in% as.character(group_counts$Response))
  ) {
    warning(
      score_name,
      "缺少R组或NR组，不能绘制两组曲线。"
    )
    return(NULL)
  }
  
  ggplot(
    df_plot,
    aes(
      x = dpt_pseudotime,
      y = Score_Value,
      color = Response,
      fill = Response
    )
  ) +
    geom_smooth(
      method = "gam",
      formula = y ~ s(
        x,
        bs = "cs",
        k = 6
      ),
      method.args = list(
        method = "REML"
      ),
      se = TRUE,
      level = 0.95,
      alpha = 0.22,
      linewidth = 1.2
    ) +
    scale_color_manual(
      values = c(
        "R" = "#659EC7",
        "NR" = "#F4A259"
      ),
      drop = FALSE
    ) +
    scale_fill_manual(
      values = c(
        "R" = "#659EC7",
        "NR" = "#F4A259"
      ),
      drop = FALSE
    ) +
    labs(
      x = "DPT pseudotime",
      y = "UCell score",
      title = score_name,
      color = "Response",
      fill = "Response"
    ) +
    theme_classic(
      base_size = 14
    ) +
    theme(
      axis.text = element_text(
        color = "black"
      ),
      axis.title = element_text(
        color = "black"
      ),
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      legend.position = "top",
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.8
      )
    )
}

### 9. 批量绘制并保存所有功能基因集
overall_output_dir <- file.path(
  "output",
  "CD8T_pseudotime_overall"
)

response_output_dir <- file.path(
  "output",
  "CD8T_pseudotime_R_vs_NR"
)

dir.create(
  overall_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  response_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
score_types <- unique(
  plot_data_long$Score_Type
)

length(score_types)
score_types
overall_plot_list <- list()
response_plot_list <- list()

for (score_name in score_types) {
  
  message("正在绘制：", score_name)
  
  safe_name <- make_safe_filename(
    score_name
  )
  
  # --------------------------------------------------------------------------
  # 所有肿瘤内CD8 T细胞的总体曲线
  # --------------------------------------------------------------------------
  
  p_overall <- plot_overall_pseudotime(
    data = plot_data_long,
    score_name = score_name
  )
  
  if (!is.null(p_overall)) {
    
    overall_plot_list[[score_name]] <- p_overall
    
    ggsave(
      filename = file.path(
        overall_output_dir,
        paste0(
          safe_name,
          "_overall_pseudotime.pdf"
        )
      ),
      plot = p_overall,
      width = 6.5,
      height = 5.5
    )
    
    ggsave(
      filename = file.path(
        overall_output_dir,
        paste0(
          safe_name,
          "_overall_pseudotime.png"
        )
      ),
      plot = p_overall,
      width = 6.5,
      height = 5.5,
      units = "in",
      dpi = 600,
      bg = "white"
    )
  }
  
  # --------------------------------------------------------------------------
  # R和NR两条曲线
  # --------------------------------------------------------------------------
  
  p_response <- plot_response_pseudotime(
    data = plot_data_long,
    score_name = score_name
  )
  
  if (!is.null(p_response)) {
    
    response_plot_list[[score_name]] <- p_response
    
    ggsave(
      filename = file.path(
        response_output_dir,
        paste0(
          safe_name,
          "_R_vs_NR_pseudotime.pdf"
        )
      ),
      plot = p_response,
      width = 6.5,
      height = 5.5
    )
    
    ggsave(
      filename = file.path(
        response_output_dir,
        paste0(
          safe_name,
          "_R_vs_NR_pseudotime.png"
        )
      ),
      plot = p_response,
      width = 6.5,
      height = 5.5,
      units = "in",
      dpi = 600,
      bg = "white"
    )
  }
}

print(
  overall_plot_list[["Cytotoxicity"]]
)

print(
  response_plot_list[["Cytotoxicity"]]
)

