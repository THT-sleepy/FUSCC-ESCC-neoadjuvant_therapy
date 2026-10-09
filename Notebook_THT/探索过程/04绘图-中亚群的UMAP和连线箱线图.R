############################################################
## Middle cell type analysis
############################################################

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")


############################################################
## Library and data loading
############################################################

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
library(ggunchull)


df_gex <- read.delim(
  "input/df_2026_919.tsv",
  header = TRUE
)


############################################################
## 0. Middle cell-type settings
############################################################

## Color setting
middle_cell_colors <- c(
  "Bp"                    = "#0073C2FF",
  "Bm"                    = "#3B3B3BFF",
  "Bn"                    = "#CD534CFF",
  "Mono/Macro"            = "#7AA6DCFF",
  "DC"                    = "#003C67FF",
  "Mast"                  = "#8F7700FF",
  "CD4+T(excl. Treg)"     = "#EFC000FF",
  "CD4+Treg"              = "#FF7F0EFF",
  "CD8+T"                 = "#A73030FF",
  "Tprf"                  = "#868686FF",
  "NK"                    = "#4A6990FF",
  "EC (excl. Pericyte)"   = "#81564CFF",
  "Fib"                   = "#4E9669FF",
  "Pericyte"              = "#C68DC0FF",
  "Normal Epi"            = "#C2E0EEFF",
  "Malignant Epi"          = "#4F587DFF"
)


############################################################
## Immune / non-immune middle cell types
############################################################

imm_middle_cls <- c(
  "Bp",
  "Bm",
  "Bn",
  "Mono/Macro",
  "DC",
  "Mast",
  "CD4+T(excl. Treg)",
  "CD4+Treg",
  "CD8+T",
  "Tprf",
  "NK"
)


non_imm_middle_cls <- c(
  "EC (excl. Pericyte)",
  "Fib",
  "Pericyte",
  "Normal Epi",
  "Malignant Epi"
)


all_middle_cls <- c(
  imm_middle_cls,
  non_imm_middle_cls
)


############################################################
## Check names before analysis
##
## If the following returns character(0), all names match.
############################################################

## middle_celltype present in data but without color
setdiff(
  unique(na.omit(df_gex$middle_celltype)),
  names(middle_cell_colors)
)

## cell types defined above but absent from data
setdiff(
  all_middle_cls,
  unique(na.omit(df_gex$middle_celltype))
)



#============================================================
# 1. Middle cell-type UMAP
#============================================================

umap_df <- df_gex %>%
  select(
    umap1,
    umap2,
    middle_celltype
  )

set.seed(123)

umap_hull_df <- umap_df %>%
  filter(
    !is.na(middle_celltype)
  ) %>%
  group_by(
    middle_celltype
  ) %>%
  group_modify(
    ~ slice_sample(
      .x,
      n = min(
        3000,
        nrow(.x)
      )
    )
  ) %>%
  ungroup()



middle_label_pos <- umap_df %>%
  
  group_by(
    middle_celltype
  ) %>%
  
  summarise(
    umap1 = median(umap1),
    umap2 = median(umap2),
    .groups = "drop"
  )




pdf(
  "output/UMAP_middle.pdf",
  width = 4/2.54,
  height = 4/2.54
)


p <- ggplot(
  umap_df,
  aes(
    x = umap1,
    y = umap2
  )
) +
  
  
  ## cell points
  geom_point(
    aes(
      color = middle_celltype
    ),
    size = 0.1,
    alpha = 1,
    shape=16,
    stroke=0,
    show.legend = FALSE
  ) +
  
  
  scale_color_manual(
    values = middle_cell_colors
  ) +
  
  scale_fill_manual(
    values = middle_cell_colors
  ) +
  
  
  ## 添加亚群名称
  geom_text_repel(
    data = middle_label_pos,
    aes(
      label = middle_celltype
    ),
    size = 1.5,
    fontface = "plain",
    color = "black",
    box.padding = 0.2,
    point.padding = 0.1,
    max.overlaps = 10,
    show.legend = FALSE
  ) +
  
  
  theme_dr() +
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
  
  
  theme(
    
    aspect.ratio = 1,
    
    panel.grid = element_blank(),
    
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    
    axis.line = element_line(
      arrow = arrow(
        length = unit(
          0.08,
          "inches"
        ),
        type = "closed"
      )
    ),
    
    axis.title = element_text(
      size = 6
    ),
    
    legend.position = "none",
    
    plot.title = element_text(
      size = 7,
      hjust = 0.5
    )
  ) +
  
  labs(
    x = "UMAP1",
    y = "UMAP2",
    title = NULL
  )


print(p)

dev.off()




#============================================================
# 2. Middle cell-type frequency
#============================================================


############################################################
## 2.1 Settings
############################################################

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
## 2.2 Comparisons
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
  c("NR.Pre", "NR.On"),
  c("NR.On",  "NR.Post"),
  c("NR.Pre", "NR.Post")
)



############################################################
## 2.3 Prepare sample-level middle cell-type frequency
############################################################

prepare_middle_freq <- function(
    df,
    site
) {
  
  
  ##########################################################
  ## Cell types present in this tissue
  ##########################################################
  
  if (site == "tumor") {
    
    target_cls <- all_middle_cls
    
  } else if (site == "blood") {
    
    ## blood only contains immune middle cell types
    target_cls <- imm_middle_cls
    
  } else {
    
    stop(
      "site must be either 'tumor' or 'blood'"
    )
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
      treatment_stage = str_to_title(
        treatment_stage
      ),
      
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
      treatment_stage %in% c(
        "Pre",
        "On",
        "Post"
      )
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
      middle_celltype %in% target_cls
    ) %>%
    
    count(
      sample,
      middle_celltype,
      name = "n1"
    )
  
  
  
  ##########################################################
  ## Every sample × middle cell type combination
  ##
  ## Important:
  ## zero-cell combinations are retained as n1 = 0
  ##########################################################
  
  input <- sample_meta %>%
    
    tidyr::crossing(
      middle_celltype = target_cls
    ) %>%
    
    left_join(
      cell_counts,
      by = c(
        "sample",
        "middle_celltype"
      )
    ) %>%
    
    mutate(
      n1 = replace_na(
        n1,
        0
      ),
      
      compartment = case_when(
        
        middle_celltype %in% imm_middle_cls ~
          "CD45+",
        
        middle_celltype %in% non_imm_middle_cls ~
          "CD45-",
        
        TRUE ~ NA_character_
      )
    )
  
  
  
  ##########################################################
  ## Calculate denominator
  ##
  ## Immune middle cell types:
  ##   cell type / all CD45+ cells
  ##
  ## Non-immune middle cell types:
  ##   cell type / all CD45- cells
  ##
  ## Malignant Epi:
  ##   Malignant Epi / all cells in the tumor sample
  ##########################################################
  
  
  ##########################################################
  ## Total number of cells per sample
  ##
  ## Used specifically as denominator for Malignant Epi
  ##########################################################
  
  total_cell_counts <- df %>%
    
    filter(
      anatomic_site == site,
      !is.na(response_mpr)
    ) %>%
    
    count(
      sample,
      name = "n_total_cells"
    )
  
  
  ##########################################################
  ## Calculate CD45+ / CD45- denominator first
  ##########################################################
  
  input <- input %>%
    
    group_by(
      sample,
      compartment
    ) %>%
    
    mutate(
      compartment_denominator = sum(n1)
    ) %>%
    
    ungroup() %>%
    
    left_join(
      total_cell_counts,
      by = "sample"
    ) %>%
    
    mutate(
      
      denominator = case_when(
        
        ## Malignant epithelial cells:
        ## denominator = all cells in tumor sample
        middle_celltype == "Malignant Epi" ~
          n_total_cells,
        
        ## Other cell types:
        ## denominator = CD45+ or CD45- compartment
        TRUE ~
          compartment_denominator
      ),
      
      
      freq = case_when(
        
        denominator > 0 ~
          100 * n1 / denominator,
        
        TRUE ~
          NA_real_
      )
    )
  
  
  
  ##########################################################
  ## Factor order
  ##########################################################
  
  input$group_label <- factor(
    input$group_label,
    levels = target_order
  )
  
  
  input$middle_celltype <- factor(
    input$middle_celltype,
    levels = target_cls
  )
  
  
  return(input)
}



############################################################
## 2.4 Prepare tumor and blood data
############################################################

tumor_middle_freq <- prepare_middle_freq(
  df = df_gex,
  site = "tumor"
)


blood_middle_freq <- prepare_middle_freq(
  df = df_gex,
  site = "blood"
)



############################################################
## 2.5 Plot one middle cell type × one tissue
############################################################

plot_one_middle_celltype <- function(
    input,
    celltype,
    site,
    p_show_cutoff = 0.3
) {
  
  
  ##########################################################
  ## Subset one middle cell type
  ##########################################################
  
  plot_df <- input %>%
    
    filter(
      middle_celltype == celltype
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
  
  if (celltype %in% imm_middle_cls) {
    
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
        all(
          x %in% groups_present
        )
      }
    )
  ]
  
  
  
  ##########################################################
  ## Wilcoxon rank-sum test
  ##
  ## Keeps your original setting:
  ## paired = FALSE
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
  ## Only display selected P values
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
    
    
    step_y <- max(
      yrange * 0.12,
      ymax * 0.08,
      0.15
    )
    
    
    stat_result <- stat_result %>%
      
      mutate(
        
        p_label = case_when(
          
          p < 0.001 ~
            "<0.001",
          
          TRUE ~
            formatC(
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
## 2.6 Create output folder
############################################################

dir.create(
  "output/MiddleCelltype_frequency",
  recursive = TRUE,
  showWarnings = FALSE
)



############################################################
## 2.7 Tumor plots
##
## Tumor:
## all immune + non-immune middle cell types
############################################################

tumor_middle_results <- list()


for (ct in all_middle_cls) {
  
  res <- plot_one_middle_celltype(
    input = tumor_middle_freq,
    celltype = ct,
    site = "tumor",
    p_show_cutoff = 0.3
  )
  
  
  tumor_middle_results[[ct]] <- res
  
  
  ##########################################################
  ## File-safe name
  ##########################################################
  
  file_ct <- ct %>%
    
    str_replace_all(
      "&",
      "and"
    ) %>%
    
    str_replace_all(
      "[^A-Za-z0-9]+",
      "_"
    )
  
  
  pdf(
    file = paste0(
      "output/MiddleCelltype_frequency/Tumor_",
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
## 2.8 Blood plots
##
## Blood:
## only immune middle cell types
############################################################

blood_middle_results <- list()


for (ct in imm_middle_cls) {
  
  res <- plot_one_middle_celltype(
    input = blood_middle_freq,
    celltype = ct,
    site = "blood",
    p_show_cutoff = 0.3
  )
  
  
  blood_middle_results[[ct]] <- res
  
  
  ##########################################################
  ## File-safe name
  ##########################################################
  
  file_ct <- ct %>%
    
    str_replace_all(
      "&",
      "and"
    ) %>%
    
    str_replace_all(
      "[^A-Za-z0-9]+",
      "_"
    )
  
  
  pdf(
    file = paste0(
      "output/MiddleCelltype_frequency/Blood_",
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
## 2.9 Optional: inspect individual results
############################################################

## Example:
##
## tumor_middle_results[["CD8+T"]]$plot
## tumor_middle_results[["CD8+T"]]$stat
## tumor_middle_results[["CD8+T"]]$data
##
## blood_middle_results[["Bp"]]$plot
## blood_middle_results[["Bp"]]$stat



#============================================================
# 3. Supplementary:
#    Middle cell-type frequency change
#
#    Tumor Post - Pre
#    R vs NR
#============================================================


############################################################
## 3.1 Colors
############################################################

change_group_colors <- c(
  "NR" = "#0073C2FF",
  "R"  = "#A73030FF"
)



############################################################
## 3.2 Calculate tumor frequency change
##
## Post - Pre
##
## If one patient has >1 tumor sample at the same stage,
## frequencies are averaged at patient × stage level first.
############################################################

tumor_middle_change <- tumor_middle_freq %>%
  
  filter(
    treatment_stage %in% c(
      "Pre",
      "Post"
    )
  ) %>%
  
  select(
    patient_id,
    response_status,
    middle_celltype,
    treatment_stage,
    freq
  ) %>%
  
  group_by(
    patient_id,
    response_status,
    middle_celltype,
    treatment_stage
  ) %>%
  
  summarise(
    freq = ifelse(
      all(is.na(freq)),
      NA_real_,
      mean(
        freq,
        na.rm = TRUE
      )
    ),
    .groups = "drop"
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
    
    response_status = factor(
      response_status,
      levels = c(
        "NR",
        "R"
      )
    ),
    
    middle_celltype = factor(
      middle_celltype,
      levels = all_middle_cls
    )
  )



############################################################
## 3.3 Number of paired patients
############################################################

tumor_middle_change %>%
  count(
    middle_celltype,
    response_status,
    name = "n_paired"
  )



############################################################
## 3.4 Wilcoxon test:
## R vs NR within each middle cell type
############################################################

stat_middle_change <- tumor_middle_change %>%
  
  group_by(
    middle_celltype
  ) %>%
  
  filter(
    n_distinct(response_status) == 2
  ) %>%
  
  wilcox_test(
    freq_change ~ response_status,
    paired = FALSE
  ) %>%
  
  ungroup() %>%
  
  mutate(
    p_label = ifelse(
      p < 0.001,
      "p<0.001",
      paste0(
        "p=",
        formatC(
          p,
          format = "f",
          digits = 3
        )
      )
    )
  )



############################################################
## 3.5 Calculate bracket positions
############################################################

ypos_middle_df <- tumor_middle_change %>%
  
  group_by(
    middle_celltype
  ) %>%
  
  summarise(
    ymax = max(
      freq_change,
      na.rm = TRUE
    ),
    
    ymin = min(
      freq_change,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) %>%
  
  mutate(
    yrange = ymax - ymin,
    
    step = pmax(
      yrange * 0.12,
      abs(ymax) * 0.08,
      1
    ),
    
    y.position = ymax + step
  )


stat_middle_change <- stat_middle_change %>%
  
  left_join(
    ypos_middle_df,
    by = "middle_celltype"
  ) %>%
  
  mutate(
    
    ## safer than seq_along():
    ## always corresponds to the actual factor position
    x = match(
      as.character(middle_celltype),
      all_middle_cls
    ),
    
    xmin = x - 0.18,
    xmax = x + 0.18
  )



############################################################
## 3.6 Plot
############################################################

p_middle_change <- ggplot(
  tumor_middle_change,
  aes(
    x = middle_celltype,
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
    position = position_dodge(
      width = 0.55
    ),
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
    data = stat_middle_change,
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
    data = stat_middle_change,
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
    data = stat_middle_change,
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
    data = stat_middle_change,
    aes(
      x = x,
      y = y.position + step * 2,
      label = p_label
    ),
    inherit.aes = FALSE,
    size = 2
  ) +
  
  scale_color_manual(
    values = change_group_colors,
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
    
    legend.position = "top",
    
    legend.text = element_text(
      size = 6
    ),
    
    plot.margin = margin(
      t = 2,
      r = 2,
      b = 0,
      l = 2
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.08,
        0.18
      )
    )
  )



############################################################
## 3.7 Save
############################################################

pdf(
  "output/MiddleCelltype_FreqChange_Tumor_RvsNR_onepanel.pdf",
  width = 20 / 2.54,
  height = 5 / 2.54
)

print(
  p_middle_change
)

dev.off()



############################################################
## 3.8 Checks
############################################################

stat_middle_change


tumor_middle_change %>%
  count(
    middle_celltype,
    response_status,
    name = "n_paired"
  )
