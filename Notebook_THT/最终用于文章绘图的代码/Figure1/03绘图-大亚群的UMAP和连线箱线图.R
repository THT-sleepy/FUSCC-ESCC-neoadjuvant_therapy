###绘制major_celltype的UMAP+连线箱线图
setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

##目录
### 1 大类UMAP
### 2 大类比例变化的箱线图
### 3 MPR与DFS的关系

## Library and data loading

library(data.table)
library(dplyr)
library(tidyr)
library(Seurat)
library(ggpubr)
library(ggplot2)
library(tidydr)
library(stringr)
library(ggsci)
library(rstatix)
library(ComplexHeatmap)
library(survminer)
library(survival)
library(circlize)


df_gex = read.delim('input/df_2026_919.tsv',header = T) #gex+clin data

## color setting
major_cell_colors <- c("B cell"="#6F5198",
                         "T&ILC cell"="#E0823A",
                         "Myeloid cell"="#BA3931",
                         "Endothelial cell"="#81564C",
                         "Epithelial cell"="#3A6FA4",
                         "Fibrocyte"="#4E9669")
                         
                         
#------------------1 大类 UMAP--------------------#
##major
pdf(file="output/UMAP_major.pdf",width =4/2.54,height = 4/2.54)
df_gex %>% 
  ggplot(aes(x=umap1, y=umap2, color=major_celltype)) + 
  geom_point(size=.1, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  theme(
    axis.line.x.bottom = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 1
    ),
    axis.line.y.left = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 2
    )
  ) +
  scale_color_manual(values = major_cell_colors, name='') + 
  labs(x="UMAP1",y="UMAP2",title="Major cell types\n(N=717050)")+
  theme( plot.title = element_text(size = 6, hjust = 0.5),
         panel.grid = element_blank(),
         axis.line = element_line(arrow = arrow(length = unit(.5, "mm"), type = "closed")),
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 6),
         legend.key.size = unit(0.5,'line'),
         legend.text = element_text(size = 3),
         legend.title = element_blank(),
         legend.position =c(0.7,-0.05),
         plot.margin = margin(t = 5.5, r = 5.5, b = 7.5, l = 5.5, unit = "pt"))+
  guides(colour = guide_legend(override.aes = list(size=2, alpha = 1),nrow =3))
dev.off()

### 组织来源
pdf(file="output/UMAP_tissue.pdf",width =4/2.54,height = 4/2.54)
df_gex %>% 
  mutate(Tissue=str_to_title(anatomic_site)) %>%
  ggplot(aes(x=umap1, y=umap2, color=Tissue)) + 
  geom_point(size=.1, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  theme(
    axis.line.x.bottom = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 1
    ),
    axis.line.y.left = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 2
    )
  ) +
  scale_color_manual(values = c("Tumor"="#8A281E","Blood"="#5778A2"))+ 
  labs(x="UMAP1",y="UMAP2",title=NULL)+
  theme( plot.title = element_text(size = 6, hjust = 0.5),
         panel.grid = element_blank(),
         axis.line = element_line(arrow = arrow(length = unit(.5, "mm"), type = "closed")),
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 6),
         legend.key.size = unit(0.5,'line'),
         legend.text = element_text(size = 5),
         legend.title = element_blank(),
         legend.position =c(0.85,0.2),
         plot.margin = margin(t = 5.5, r = 5.5, b = 7.5, l = 5.5, unit = "pt"))+
  guides(colour = guide_legend(override.aes = list(size=2, alpha = 1)))
dev.off()

## 治疗阶段
pdf(file="output/UMAP_stage.pdf",width =4/2.54,height = 4/2.54)
df_gex %>% 
  mutate(Stage=factor(str_to_title(treatment_stage),levels = c("Pre","On","Post"))) %>%
  ggplot(aes(x=umap1, y=umap2, color=Stage)) + 
  geom_point(size=.1, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  theme(
    axis.line.x.bottom = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 1
    ),
    axis.line.y.left = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 2
    )
  ) +
  scale_color_manual(values = c("Pre"="#E7872B","On"="#925A44","Post"="#C03830"))+ 
  labs(x="UMAP1",y="UMAP2",title=NULL)+
  theme( plot.title = element_text(size = 6, hjust = 0.5),
         panel.grid = element_blank(),
         axis.line = element_line(arrow = arrow(length = unit(.5, "mm"), type = "closed")),
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 6),
         legend.key.size = unit(0.5,'line'),
         legend.text = element_text(size = 5),
         legend.title = element_blank(),
         legend.position =c(0.85,0.2),
         plot.margin = margin(t = 5.5, r = 5.5, b = 7.5, l = 5.5, unit = "pt"))+
  guides(colour = guide_legend(override.aes = list(size=2, alpha = 1)))
dev.off()

## 患者
pdf(file="output/UMAP_patient.pdf",width =8/2.54,height = 4/2.54)
df_gex %>% 
  mutate(
    patient_number = sprintf(
      "P%02d",
      match(patient_id, sort(unique(patient_id)))
    )
  )%>%
  ggplot(aes(x=umap1, y=umap2, color=patient_number)) + 
  geom_point(size=.1, shape=16, stroke=0) + 
  theme_dr() + #小箭头坐标轴 
  theme(
    axis.line.x.bottom = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 1
    ),
    axis.line.y.left = element_line2(
      arrow = arrow(length = unit(0.06, "inches"), type = "closed", ends = "last"),
      id = 2
    )
  ) +
  scale_color_manual(values = c(
    "P01" = "#4279AD",
    "P02" = "#AFCCD3",
    "P03" = "#A25936",
    "P04" = "#6171A8",
    "P05" = "#BD5BA5",
    "P06" = "#D5E1B4",
    "P07" = "#F2D7D0",
    "P08" = "#E8A7BA",
    "P09" = "#8A7FA0",
    "P10" = "#F4EFA9",
    "P11" = "#E77772",
    "P12" = "#4D4199",
    "P13" = "#F1B9AE",
    "P14" = "#C5A4C7",
    "P15" = "#DF617B",
    "P16" = "#816AA9",
    "P17" = "#CBD1E7",
    "P18" = "#5BA0D4",
    "P19" = "#5AA452",
    "P20" = "#F29696",
    "P21" = "#D8432E",
    "P22" = "#F19B9B",
    "P23" = "#F4BC82",
    "P24" = "#ABE0ED",
    "P25" = "#C0FEFC",
    "P26" = "#D8C6DF",
    "P27" = "#F6C589",
    "P28" = "#F2ACAE",
    "P29" = "#EF8E42",
    "P30" = "#8AA624",
    "P31" = "#D39FC8",
    "P32" = "#E5D9E3",
    "P33" = "#F2BF7D",
    "P34" = "#E9655B",
    "P35" = "#7DD076",
    "P36" = "#5D7AB1",
    "P37" = "#D2E9C7",
    "P38" = "#9DD1C8",
    "P39" = "#BCDD7A",
    "P40" = "#EA8675"
  ))+ 
  labs(x="UMAP1",y="UMAP2",title=NULL)+
  theme( plot.title = element_text(size = 6, hjust = 0.5),
         panel.grid = element_blank(),
         axis.line = element_line(arrow = arrow(length = unit(.5, "mm"), type = "closed")),
         axis.ticks = element_blank(),       # 去掉刻度线
         axis.text = element_blank(),        # 去掉刻度标签（如数值）
         axis.title = element_text(size = 6),
         legend.key.size = unit(0.5,'line'),
         legend.text = element_text(size = 5),
         legend.title = element_blank(),
         legend.position ='right',
         plot.margin = margin(t = 5.5, r = 5.5, b = 7.5, l = 5.5, unit = "pt"))+
  guides(colour = guide_legend(override.aes = list(size=2, alpha = 1),nrow=10))
dev.off()

## marker gene
## 见FigureS1-大类Marker.ipynb

#-------------------------2 大类连线箱线图-------------------------------#
############################################################
## Major cell-type frequency:
## separate plots for each cell type × tissue
############################################################


############################################################
## 1. Settings
############################################################

imm_cls <- c(
  "T&ILC cell",
  "B cell",
  "Myeloid cell"
)

non_imm_cls <- c(
  "Epithelial cell",
  "Endothelial cell",
  "Fibrocyte"
)

all_cls <- c(
  imm_cls,
  non_imm_cls
)

target_order <- c(
  "NR.Pre",
  "NR.On",
  "NR.Post",
  "R.Pre",
  "R.On",
  "R.Post"
)

group_colors <- c(
  "NR.Pre"  = "#7AA6DCFF",
  "NR.On"   = "#0073C2FF",
  "NR.Post" = "#003C67FF",
  "R.Pre"   = "#CD534CFF",
  "R.On"    = "#A73030FF",
  "R.Post"  = "#810D14FF"
)


############################################################
## 2. Comparisons
############################################################

comparisons_all <- list(
  
  ## R vs NR at same stage
  c("NR.Pre",  "R.Pre"),
  c("NR.On",   "R.On"),
  c("NR.Post", "R.Post"),
  
  ## longitudinal comparisons in R
  c("R.Pre",  "R.On"),
  c("R.Pre",  "R.Post"),
  c("R.On",   "R.Post"),
  
  ## longitudinal comparisons in NR
  c("NR.Pre",  "NR.On"),
  c("NR.On",   "NR.Post"),
  c("NR.Pre",  "NR.Post")
)


############################################################
## 3. Prepare sample-level frequency data
############################################################

prepare_major_freq <- function(df, site) {
  
  ##########################################################
  ## Cell types present in this tissue
  ##########################################################
  
  if (site == "tumor") {
    
    target_cls <- all_cls
    
  } else if (site == "blood") {
    
    target_cls <- imm_cls
    
  } else {
    
    stop("site must be either 'tumor' or 'blood'")
    
  }
  
  
  ##########################################################
  ## Sample-level metadata
  ##########################################################
  
  sample_meta <- df %>%
    
    filter(
      anatomic_site == site,
      !is.na(response_mpr)
    ) %>%
    
    mutate(
      treatment_stage = str_to_title(treatment_stage),
      
      response_status = ifelse(
        response_mpr == 1,
        "R",
        "NR"
      ),
      
      group_label = paste(
        response_status,
        treatment_stage,
        sep = "."
      )
    ) %>%
    
    filter(
      treatment_stage %in% c("Pre", "On", "Post")
    ) %>%
    
    distinct(
      sample,
      patient_id,
      treatment_stage,
      response_status,
      group_label
    )
  
  
  ##########################################################
  ## Count cells
  ##########################################################
  
  cell_counts <- df %>%
    
    filter(
      anatomic_site == site,
      !is.na(response_mpr),
      major_celltype %in% target_cls
    ) %>%
    
    count(
      sample,
      major_celltype,
      name = "n1"
    )
  
  
  ##########################################################
  ## Generate every sample × major cell type combination
  ##
  ## Important:
  ## If a sample contains zero cells of a cell type,
  ## the corresponding row is explicitly retained as n1 = 0.
  ##########################################################
  
  input <- sample_meta %>%
    
    tidyr::crossing(
      major_celltype = target_cls
    ) %>%
    
    left_join(
      cell_counts,
      by = c(
        "sample",
        "major_celltype"
      )
    ) %>%
    
    mutate(
      n1 = replace_na(n1, 0),
      
      compartment = case_when(
        major_celltype %in% imm_cls ~ "CD45+",
        major_celltype %in% non_imm_cls ~ "CD45-"
      )
    )
  
  
  ##########################################################
  ## Calculate denominator separately
  ##
  ## Immune:
  ##   cell type / all immune cells
  ##
  ## Non-immune:
  ##   cell type / all non-immune cells
  ##########################################################
  
  input <- input %>%
    
    group_by(
      sample,
      compartment
    ) %>%
    
    mutate(
      denominator = sum(n1),
      
      freq = case_when(
        
        denominator > 0 ~
          100 * n1 / denominator,
        
        ## 0 / 0 is undefined.
        ## Do not falsely treat it as 0%.
        TRUE ~ NA_real_
      )
    ) %>%
    
    ungroup()
  
  
  ##########################################################
  ## Factor order
  ##########################################################
  
  input$group_label <- factor(
    input$group_label,
    levels = target_order
  )
  
  input$major_celltype <- factor(
    input$major_celltype,
    levels = target_cls
  )
  
  
  return(input)
}


############################################################
## 4. Prepare tumor and blood data
############################################################

tumor_freq <- prepare_major_freq(
  df = df_gex,
  site = "tumor"
)

blood_freq <- prepare_major_freq(
  df = df_gex,
  site = "blood"
)


############################################################
## 5. Function for one cell type × one tissue
############################################################

plot_one_major_celltype <- function(
    input,
    celltype,
    site,
    p_show_cutoff = 0.3
) {
  
  ##########################################################
  ## Subset one cell type
  ##########################################################
  
  plot_df <- input %>%
    
    filter(
      major_celltype == celltype
    ) %>%
    
    mutate(
      group_label = factor(
        group_label,
        levels = target_order
      )
    )
  
  
  ##########################################################
  ## Y-axis label
  ##########################################################
  
  if (celltype %in% imm_cls) {
    
    y_label <- "Frequency (%CD45+)"
    
  } else {
    
    y_label <- "Frequency (%CD45-)"
    
  }
  
  
  ##########################################################
  ## Determine groups with actual observations
  ##########################################################
  
  group_counts <- plot_df %>%
    
    filter(
      !is.na(freq)
    ) %>%
    
    count(
      group_label
    )
  
  
  groups_present <- as.character(
    group_counts$group_label[
      group_counts$n > 0
    ]
  )
  
  
  ##########################################################
  ## Keep only valid comparisons
  ##########################################################
  
  comparisons_use <- comparisons_all[
    sapply(
      comparisons_all,
      function(x) {
        all(x %in% groups_present)
      }
    )
  ]
  
  
  ##########################################################
  ## Wilcoxon rank-sum tests
  ## Unadjusted P values
  ##########################################################
  
  if (length(comparisons_use) > 0) {
    
    stat_result <- plot_df %>%
      
      filter(
        !is.na(freq)
      ) %>%
      
      wilcox_test(
        freq ~ group_label,
        comparisons = comparisons_use,
        paired = FALSE
      )
    
  } else {
    
    stat_result <- tibble()
    
  }
  
  
  ##########################################################
  ## Filter displayed P values
  ##########################################################
  
  if (nrow(stat_result) > 0) {
    
    stat_result <- stat_result %>%
      
      filter(
        p < p_show_cutoff
      )
    
  }
  
  
  ##########################################################
  ## Format P labels + positions
  ##########################################################
  
  if (nrow(stat_result) > 0) {
    
    ymax <- max(
      plot_df$freq,
      na.rm = TRUE
    )
    
    ymin <- min(
      plot_df$freq,
      na.rm = TRUE
    )
    
    yrange <- ymax - ymin
    
    
    ## avoid too-small bracket spacing
    step_y <- max(
      yrange * 0.12,
      ymax * 0.08,
      0.15
    )
    
    
    stat_result <- stat_result %>%
      
      mutate(
        
        p_label = case_when(
          
          p < 0.001 ~ "<0.001",
          
          TRUE ~ formatC(
            p,
            format = "f",
            digits = 3
          )
        ),
        
        y.position =
          ymax +
          step_y * seq_len(n())
      )
  }
  
  
  ##########################################################
  ## Same jitter object for points and paired lines
  ##########################################################
  
  jitter_position <- position_jitter(
    width = 0.08,
    height = 0,
    seed = 123
  )
  
  
  ##########################################################
  ## Plot
  ##########################################################
  
  p <- ggplot(
    plot_df,
    aes(
      x = group_label,
      y = freq
    )
  ) +
    
    
    ########################################################
  ## Connect samples from same patient
  ########################################################
  
  geom_line(
    aes(
      group = patient_id
    ),
    color = "grey75",
    linewidth = 0.3,
    alpha = 0.8,
    position = jitter_position,
    na.rm = TRUE
  ) +
    
    
    ########################################################
  ## Boxplot
  ########################################################
  
  geom_boxplot(
    aes(
      color = group_label
    ),
    width = 0.5,
    fill = NA,
    outlier.shape = NA,
    linewidth = 0.3,
    na.rm = TRUE
  ) +
    
    
    ########################################################
  ## Each sample = one point
  ########################################################
  
  geom_point(
    aes(
      color = group_label
    ),
    size = 0.8,
    stroke = 0,
    position = jitter_position,
    na.rm = TRUE
  ) +
    
    
    ########################################################
  ## Colors
  ########################################################
  
  scale_color_manual(
    values = group_colors,
    drop = FALSE
  ) +
    
    
    ########################################################
  ## Labels
  ########################################################
  
  labs(
    x = NULL,
    y = y_label,
    title = celltype
  ) +
    
    
    ########################################################
  ## Theme
  ########################################################
  
  theme_pubr() +
    
    theme(
      
      plot.title = element_text(
        hjust = 0.5,
        size = 6
      ),
      
      axis.text.x = element_text(
        size = 6,
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      
      axis.text.y = element_text(
        size = 6
      ),
      
      axis.title.y = element_text(
        size = 6
      ),
      
      axis.line = element_line(
        linewidth = 0.3
      ),
      
      axis.ticks = element_line(
        linewidth = 0.3
      ),
      
      legend.position = "none",
      
      plot.margin = margin(
        t = 2,
        r = 2,
        b = 0,
        l = 2
      )
    )
  
  
  ##########################################################
  ## Add P values
  ##########################################################
  
  if (nrow(stat_result) > 0) {
    
    p <- p +
      
      stat_pvalue_manual(
        stat_result,
        label = "p_label",
        xmin = "group1",
        xmax = "group2",
        y.position = "y.position",
        
        tip.length = 0.01,
        bracket.size = 0.25,
        size = 1.5,
        
        hide.ns = FALSE
      ) +
      
      scale_y_continuous(
        expand = expansion(
          mult = c(
            0.04,
            0.08
          )
        )
      )
    
  } else {
    
    p <- p +
      
      scale_y_continuous(
        expand = expansion(
          mult = c(
            0.04,
            0.08
          )
        )
      )
  }
  
  
  ##########################################################
  ## Return
  ##########################################################
  
  return(
    list(
      plot = p,
      data = plot_df,
      stat = stat_result
    )
  )
}


############################################################
## 6. Create output folder
############################################################

dir.create(
  "output/MajorCelltype_frequency",
  recursive = TRUE,
  showWarnings = FALSE
)


############################################################
## 7. Tumor plots
############################################################
## Tumor:
## 3 immune + 3 non-immune plots

tumor_results <- list()


for (ct in all_cls) {
  
  res <- plot_one_major_celltype(
    input = tumor_freq,
    celltype = ct,
    site = "tumor",
    p_show_cutoff = 0.3
  )
  
  
  tumor_results[[ct]] <- res
  
  
  ##########################################################
  ## File-safe name
  ##########################################################
  
  file_ct <- ct %>%
    str_replace_all("&", "and") %>%
    str_replace_all("[^A-Za-z0-9]+", "_")
  
  
  pdf(
    file = paste0(
      "output/MajorCelltype_frequency/Tumor_",
      file_ct,
      ".pdf"
    ),
    width = 6.5 / 2.54,
    height = 4 / 2.54
  )
  
  print(
    res$plot
  )
  
  dev.off()
}


############################################################
## 8. Blood plots
############################################################
## Blood:
## only 3 immune-cell plots

blood_results <- list()


for (ct in imm_cls) {
  
  res <- plot_one_major_celltype(
    input = blood_freq,
    celltype = ct,
    site = "blood",
    p_show_cutoff = 0.3
  )
  
  
  blood_results[[ct]] <- res
  
  
  ##########################################################
  ## File-safe name
  ##########################################################
  
  file_ct <- ct %>%
    str_replace_all("&", "and") %>%
    str_replace_all("[^A-Za-z0-9]+", "_")
  
  
  pdf(
    file = paste0(
      "output/MajorCelltype_frequency/Blood_",
      file_ct,
      ".pdf"
    ),
    width = 6.5 / 2.54,
    height = 4 / 2.54
  )
  
  print(
    res$plot
  )
  
  dev.off()
}


############################################################
## 9. Optional: inspect individual results
############################################################

## Example:
##
## tumor_results[["T&ILC cell"]]$plot
##
## tumor_results[["T&ILC cell"]]$stat
##
## tumor_results[["T&ILC cell"]]$data
##
## blood_results[["B cell"]]$plot
############################################################









#-------------------- 补充 Freq change -----------------------------------#

############################################################
## 1. Settings
############################################################

all_cls <- c(
  "T&ILC cell",
  "B cell",
  "Myeloid cell",
  "Epithelial cell",
  "Endothelial cell",
  "Fibrocyte"
)

group_colors <- c(
  "NR" = "#0073C2FF",
  "R"  = "#A73030FF"
)

############################################################
## 2. Calculate tumor frequency change (Post - Pre)
############################################################

tumor_change <- tumor_freq %>%
  filter(treatment_stage %in% c("Pre", "Post")) %>%
  select(
    patient_id,
    response_status,
    major_celltype,
    treatment_stage,
    freq
  ) %>%
  tidyr::pivot_wider(
    names_from = treatment_stage,
    values_from = freq
  ) %>%
  filter(
    !is.na(Pre),
    !is.na(Post)
  ) %>%
  mutate(
    freq_change = Post - Pre,
    response_status = factor(response_status, levels = c("NR", "R")),
    major_celltype = factor(major_celltype, levels = all_cls)
  )

############################################################
## 3. Wilcoxon test: compare R vs NR within each cell type
############################################################

stat_result <- tumor_change %>%
  group_by(major_celltype) %>%
  wilcox_test(
    freq_change ~ response_status,
    paired = FALSE
  ) %>%
  ungroup() %>%
  mutate(
    p_label = ifelse(
      p < 0.001,
      "p<0.001",
      paste0("p=", formatC(p, format = "f", digits = 3))
    )
  )

############################################################
## 4. Calculate bracket positions manually
############################################################

ypos_df <- tumor_change %>%
  group_by(major_celltype) %>%
  summarise(
    ymax = max(freq_change, na.rm = TRUE),
    ymin = min(freq_change, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    yrange = ymax - ymin,
    step = pmax(yrange * 0.12, abs(ymax) * 0.08, 1),
    y.position = ymax + step
  )

stat_result <- stat_result %>%
  left_join(ypos_df, by = "major_celltype") %>%
  mutate(
    x = seq_along(all_cls),
    xmin = x - 0.18,
    xmax = x + 0.18
  )

############################################################
## 5. Plot
############################################################

p <- ggplot(
  tumor_change,
  aes(
    x = major_celltype,
    y = freq_change,
    color = response_status
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.3
  ) +
  geom_boxplot(
    position = position_dodge(width = 0.55),
    width = 0.42,
    fill = NA,
    outlier.shape = NA,
    linewidth = 0.4
  ) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.08,
      dodge.width = 0.55,
      seed = 123
    ),
    size = 0.9,
    stroke = 0
  ) +
  geom_segment(
    data = stat_result,
    aes(
      x = xmin,
      xend = xmax,
      y = y.position,
      yend = y.position
    ),
    inherit.aes = FALSE,
    linewidth = 0.3,
    color = "black"
  ) +
  geom_segment(
    data = stat_result,
    aes(
      x = xmin,
      xend = xmin,
      y = y.position - step * 0.12,
      yend = y.position
    ),
    inherit.aes = FALSE,
    linewidth = 0.3,
    color = "black"
  ) +
  geom_segment(
    data = stat_result,
    aes(
      x = xmax,
      xend = xmax,
      y = y.position - step * 0.12,
      yend = y.position
    ),
    inherit.aes = FALSE,
    linewidth = 0.3,
    color = "black"
  ) +
  geom_text(
    data = stat_result,
    aes(
      x = x,
      y = y.position + step * 2,
      label = p_label
    ),
    inherit.aes = FALSE,
    size = 2
  ) +
  scale_color_manual(
    values = group_colors,
    drop = FALSE
  ) +
  labs(
    x = NULL,
    y = "Frequency change (Post - Pre, %)",
    color = NULL
  ) +
  theme_pubr() +
  theme(
    axis.text.x = element_text(
      size = 6,
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    axis.text.y = element_text(size = 6),
    axis.title.y = element_text(size = 6),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    legend.position = "top",
    legend.text = element_text(size = 6),
    plot.margin = margin(t = 2, r = 2, b = 0, l = 2)
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.08, 0.18))
  )

############################################################
## 6. Save
############################################################

pdf(
  "output/MajorCelltype_FreqChange_Tumor_RvsNR_onepanel.pdf",
  width = 12 / 2.54,
  height = 5 / 2.54
)

print(p)

dev.off()

############################################################
## 7. Optional checks
############################################################

stat_result
tumor_change %>% count(major_celltype, response_status, name = "n_paired")
