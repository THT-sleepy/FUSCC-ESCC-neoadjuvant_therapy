#!/usr/bin/env Rscript

# ==============================================================================
# Overall CD8 T-cell clonotype expansion analysis
# Patient-level analysis
# ==============================================================================

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(ggpubr)
  library(readr)
  library(scales)
  library(grid)
})

# ==============================================================================
# 1. 参数和输出目录
# ==============================================================================

output_dir <- "output/CD8T_overall_expansion_patient_level"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cd8_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG",
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2"
)

cd8t_subtype_col <- c(
  "CD8_c01_Tem/Teff_CXCR4" = "#F2D7D0",
  "CD8_c02_Tem/Teff_CCL5" = "#E8A7BA",
  "CD8_c03_Tex_CXCL13" = "#8A7FA0",
  "CD8_c04_Tex_GNLY" = "#F4EFA9",
  "CD8_c05_Tex_IFNG" = "#E77772",
  "CD8_c06_T_IL7R" = "#4D4199",
  "CD8_c07_Temra_FGFBP2" = "#F1B9AE"
)

# ==============================================================================
# 2. 通用函数
# ==============================================================================

classify_response_clones <- function(tcr_data) {
  
  # ---------------------------------------------------------------------------
  # 1. 先确定每位患者真实存在的TCR时间点
  # ---------------------------------------------------------------------------
  
  stage_availability <- tcr_data %>%
    distinct(
      patient_id_analysis,
      Response,
      treatment_stage
    ) %>%
    group_by(
      patient_id_analysis,
      Response
    ) %>%
    summarise(
      has_pre = "pre" %in% treatment_stage,
      has_on = "on" %in% treatment_stage,
      has_post = "post" %in% treatment_stage,
      
      n_stages = n_distinct(
        treatment_stage
      ),
      
      .groups = "drop"
    )
  
  
  # ---------------------------------------------------------------------------
  # 2. 计算每个clone在各时间点的cell number
  # ---------------------------------------------------------------------------
  
  clone_dynamics <- tcr_data %>%
    group_by(
      patient_id_analysis,
      Response,
      clone_key,
      clone.id
    ) %>%
    summarise(
      clone_size = n(),
      
      n_pre = sum(
        treatment_stage == "pre"
      ),
      
      n_on = sum(
        treatment_stage == "on"
      ),
      
      n_post = sum(
        treatment_stage == "post"
      ),
      
      .groups = "drop"
    ) %>%
    
    left_join(
      stage_availability,
      by = c(
        "patient_id_analysis",
        "Response"
      )
    ) %>%
    
    mutate(
      
      # -----------------------------------------------------------------------
      # 只有两个时间点真实存在，这个comparison才有效
      # -----------------------------------------------------------------------
      
      valid_pre_on =
        has_pre & has_on,
      
      valid_on_post =
        has_on & has_post,
      
      valid_pre_post =
        has_pre & has_post,
      
      
      # -----------------------------------------------------------------------
      # Expansion
      # -----------------------------------------------------------------------
      
      expanded_pre_on =
        valid_pre_on &
        n_on > n_pre,
      
      expanded_on_post =
        valid_on_post &
        n_post > n_on,
      
      expanded_pre_post =
        valid_pre_post &
        n_post > n_pre,
      
      
      # -----------------------------------------------------------------------
      # Broad Response Clone
      #
      # 保持你原来的定义：
      # total clone size >= 3
      # 且任意一个“有效”的时间比较出现增加
      # -----------------------------------------------------------------------
      
      is_response_clone =
        clone_size >= 3 &
        (
          expanded_pre_on |
            expanded_on_post |
            expanded_pre_post
        ),
      
      
      # -----------------------------------------------------------------------
      # Response subtype
      #
      # Quick / Delayed / Persistent只有三阶段齐全时才能严格定义。
      #
      # 两阶段患者另外标记pairwise response。
      # -----------------------------------------------------------------------
      
      clone_response_type = case_when(
        
        !is_response_clone ~
          "Non-Response Clone",
        
        
        # 三阶段患者
        has_pre & has_on & has_post &
          n_on > n_pre &
          n_post <= n_on ~
          "Quick Response",
        
        has_pre & has_on & has_post &
          n_on <= n_pre &
          n_post > n_on ~
          "Delayed Response",
        
        has_pre & has_on & has_post &
          n_on > n_pre &
          n_post > n_on ~
          "Persistent Response",
        
        
        # 两阶段患者
        has_pre & has_on & !has_post &
          expanded_pre_on ~
          "PRE-ON Response",
        
        !has_pre & has_on & has_post &
          expanded_on_post ~
          "ON-POST Response",
        
        has_pre & !has_on & has_post &
          expanded_pre_post ~
          "PRE-POST Response",
        
        
        # fallback
        TRUE ~
          "Response Clone"
      ),
      
      
      broad_type = if_else(
        is_response_clone,
        "Response Clone",
        "Non-Response Clone"
      )
    )
  
  
  return(
    clone_dynamics
  )
}


calculate_patient_proportions <- function(
    clone_dynamics,
    classified_cells) {
  
  # 每位患者的Response Clone比例
  patient_clone_proportion <- clone_dynamics %>%
    group_by(
      patient_id_analysis,
      Response
    ) %>%
    summarise(
      response_number = sum(
        is_response_clone,
        na.rm = TRUE
      ),
      total_number = n_distinct(clone_key),
      proportion = if_else(
        total_number > 0,
        response_number / total_number,
        NA_real_
      ),
      Metric = "Response clones / All clones",
      .groups = "drop"
    )
  
  # 每位患者的Response Cell比例
  # 分母是该患者三个阶段全部具有TCR信息的CD8细胞
  patient_cell_proportion <- classified_cells %>%
    group_by(
      patient_id_analysis,
      Response
    ) %>%
    summarise(
      response_number = sum(
        is_response_clone,
        na.rm = TRUE
      ),
      total_number = n(),
      proportion = if_else(
        total_number > 0,
        response_number / total_number,
        NA_real_
      ),
      Metric = "Response cells / All TCR cells",
      .groups = "drop"
    )
  
  bind_rows(
    patient_clone_proportion,
    patient_cell_proportion
  ) %>%
    filter(is.finite(proportion)) %>%
    mutate(
      Percent = proportion * 100,
      Response = factor(
        Response,
        levels = c("NR", "R")
      ),
      Metric = factor(
        Metric,
        levels = c(
          "Response clones / All clones",
          "Response cells / All TCR cells"
        )
      )
    )
}


plot_patient_proportions <- function(
    patient_data,
    title,
    output_pdf,
    output_statistics) {
  
  statistics <- patient_data %>%
    group_by(Metric) %>%
    group_modify(
      ~ {
        x_nr <- .x$proportion[
          .x$Response == "NR"
        ]
        
        x_r <- .x$proportion[
          .x$Response == "R"
        ]
        
        p_value <- if (
          length(x_nr) >= 2 &&
          length(x_r) >= 2
        ) {
          wilcox.test(
            x_r,
            x_nr,
            paired = FALSE,
            exact = FALSE
          )$p.value
        } else {
          NA_real_
        }
        
        tibble(
          n_patients_NR = length(x_nr),
          n_patients_R = length(x_r),
          median_NR = if (length(x_nr) > 0) {
            median(x_nr, na.rm = TRUE)
          } else {
            NA_real_
          },
          median_R = if (length(x_r) > 0) {
            median(x_r, na.rm = TRUE)
          } else {
            NA_real_
          },
          p_value = p_value
        )
      }
    ) %>%
    ungroup() %>%
    mutate(
      significance = case_when(
        is.na(p_value) ~ "",
        p_value < 0.001 ~ "***",
        p_value < 0.01 ~ "**",
        p_value < 0.05 ~ "*",
        TRUE ~ "ns"
      ),
      p_label = case_when(
        is.na(p_value) ~ "P = NA",
        p_value < 0.001 ~ paste0(
          "P < 0.001 ",
          significance
        ),
        TRUE ~ paste0(
          "P = ",
          formatC(
            p_value,
            format = "f",
            digits = 3
          ),
          " ",
          significance
        )
      )
    )
  
  write_tsv(
    statistics,
    output_statistics
  )
  
  annotation <- patient_data %>%
    group_by(Metric) %>%
    summarise(
      y_min = min(Percent, na.rm = TRUE),
      y_max = max(Percent, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      y_range = y_max - y_min,
      y_offset = if_else(
        y_range > 0,
        y_range * 0.15,
        5
      ),
      bracket_y = y_max + y_offset,
      label_y = y_max + y_offset * 1.8
    ) %>%
    left_join(
      statistics %>%
        select(Metric, p_value, p_label),
      by = "Metric"
    )
  
  p <- ggplot(
    patient_data,
    aes(
      x = Response,
      y = Percent,
      fill = Response,
      color = Response
    )
  ) +
    geom_boxplot(
      width = 0.58,
      outlier.shape = NA,
      alpha = 0.70,
      linewidth = 0.6
    ) +
    geom_jitter(
      width = 0.12,
      height = 0,
      size = 2.5,
      alpha = 0.85,
      show.legend = FALSE
    ) +
    geom_segment(
      data = annotation,
      aes(
        x = 1,
        xend = 2,
        y = bracket_y,
        yend = bracket_y
      ),
      inherit.aes = FALSE,
      color = "black",
      linewidth = 0.5
    ) +
    geom_segment(
      data = annotation,
      aes(
        x = 1,
        xend = 1,
        y = bracket_y,
        yend = bracket_y - y_offset * 0.2
      ),
      inherit.aes = FALSE,
      color = "black",
      linewidth = 0.5
    ) +
    geom_segment(
      data = annotation,
      aes(
        x = 2,
        xend = 2,
        y = bracket_y,
        yend = bracket_y - y_offset * 0.2
      ),
      inherit.aes = FALSE,
      color = "black",
      linewidth = 0.5
    ) +
    geom_text(
      data = annotation,
      aes(
        x = 1.5,
        y = label_y,
        label = p_label
      ),
      inherit.aes = FALSE,
      color = "black",
      size = 3.8
    ) +
    facet_wrap(
      ~Metric,
      nrow = 1,
      scales = "free_y"
    ) +
    scale_fill_manual(
      values = c(
        "NR" = "#E69F00",
        "R" = "#4C78A8"
      ),
      drop = FALSE
    ) +
    scale_color_manual(
      values = c(
        "NR" = "#E69F00",
        "R" = "#4C78A8"
      ),
      drop = FALSE
    ) +
    scale_y_continuous(
      labels = function(x) {
        paste0(round(x, 1), "%")
      },
      expand = expansion(
        mult = c(0.05, 0.30)
      )
    ) +
    labs(
      title = title,
      subtitle = "Patient-level response clone and response cell proportions",
      x = NULL,
      y = "Proportion"
    ) +
    ggpubr::theme_pubr(
      base_size = 12,
      border = TRUE
    ) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 14
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 10.5,
        color = "grey35"
      ),
      strip.background = element_rect(
        fill = "#F2F2F2",
        color = "black"
      ),
      strip.text = element_text(
        face = "bold",
        size = 10
      ),
      axis.text.x = element_text(
        size = 12,
        face = "bold",
        color = "black"
      ),
      axis.text.y = element_text(
        size = 11,
        color = "black"
      ),
      axis.title.y = element_text(size = 14),
      legend.position = "none",
      panel.grid = element_blank()
    )
  
  ggsave(
    output_pdf,
    p,
    width = 9,
    height = 5.5
  )
  
  return(list(
    plot = p,
    statistics = statistics
  ))
}


make_proportion_data <- function(
    clone_data,
    cell_data,
    group_var,
    category_levels,
    response_levels = c("R", "NR")) {
  
  clone_summary <- clone_data %>%
    transmute(
      Response = as.character(Response),
      clone_key = as.character(clone_key),
      category = as.character(.data[[group_var]])
    ) %>%
    filter(
      Response %in% response_levels,
      category %in% category_levels
    ) %>%
    distinct(Response, clone_key, category) %>%
    count(Response, category, name = "Count") %>%
    complete(
      Response = response_levels,
      category = category_levels,
      fill = list(Count = 0L)
    ) %>%
    group_by(Response) %>%
    mutate(
      Total = sum(Count),
      Percent = if_else(
        Total > 0,
        Count / Total * 100,
        NA_real_
      ),
      Metric = "Clone Proportion"
    ) %>%
    ungroup()
  
  cell_summary <- cell_data %>%
    transmute(
      Response = as.character(Response),
      category = as.character(.data[[group_var]])
    ) %>%
    filter(
      Response %in% response_levels,
      category %in% category_levels
    ) %>%
    count(Response, category, name = "Count") %>%
    complete(
      Response = response_levels,
      category = category_levels,
      fill = list(Count = 0L)
    ) %>%
    group_by(Response) %>%
    mutate(
      Total = sum(Count),
      Percent = if_else(
        Total > 0,
        Count / Total * 100,
        NA_real_
      ),
      Metric = "Cell Proportion"
    ) %>%
    ungroup()
  
  bind_rows(
    clone_summary,
    cell_summary
  ) %>%
    mutate(
      Response = factor(
        Response,
        levels = response_levels
      ),
      category = factor(
        category,
        levels = category_levels
      ),
      Metric = factor(
        Metric,
        levels = c(
          "Clone Proportion",
          "Cell Proportion"
        )
      )
    )
}


plot_stacked_proportion <- function(
    plot_data,
    palette,
    title = NULL,
    subtitle = NULL,
    response_labels = c("R" = "R", "NR" = "NR")) {
  
  plot_data <- plot_data %>%
    mutate(
      plot_label = if_else(
        !is.na(Percent) &
          Percent >= 3 &
          Count > 0,
        sprintf("%d\n(%.1f%%)", Count, Percent),
        ""
      )
    )
  
  ggplot(
    plot_data,
    aes(
      x = Response,
      y = Percent,
      fill = category
    )
  ) +
    geom_col(
      width = 0.62,
      color = "white",
      linewidth = 0.7
    ) +
    geom_text(
      aes(label = plot_label),
      position = position_stack(vjust = 0.5),
      size = 3.2
    ) +
    facet_wrap(~Metric, nrow = 1) +
    scale_fill_manual(
      values = palette,
      drop = FALSE,
      name = NULL
    ) +
    scale_x_discrete(
      labels = response_labels,
      drop = FALSE
    ) +
    scale_y_continuous(
      limits = c(0, 100),
      labels = function(x) paste0(x, "%"),
      expand = expansion(mult = c(0, 0.01))
    ) +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = "Proportion"
    ) +
    ggpubr::theme_pubr(
      base_size = 12,
      border = TRUE
    ) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        hjust = 0.5
      ),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom",
      panel.grid = element_blank()
    )
}


plot_patient_expansion <- function(
    data,
    source_stage,
    target_stage) {
  
  source_stage <- tolower(source_stage)
  target_stage <- tolower(target_stage)
  
  pair_data <- data %>%
    filter(!is.na(clone.id))
  
  eligible <- pair_data %>%
    distinct(
      patient_id_analysis,
      patient_number,
      Response,
      treatment_stage
    ) %>%
    group_by(
      patient_id_analysis,
      patient_number,
      Response
    ) %>%
    summarise(
      pair_complete = all(
        c(source_stage, target_stage) %in%
          treatment_stage
      ),
      .groups = "drop"
    ) %>%
    filter(pair_complete)
  
  if (nrow(eligible) == 0) {
    return(NULL)
  }
  
  clone_metrics <- pair_data %>%
    semi_join(
      eligible,
      by = c(
        "patient_id_analysis",
        "patient_number",
        "Response"
      )
    ) %>%
    group_by(
      patient_id_analysis,
      Response,
      clone.id
    ) %>%
    summarise(
      clone_size = n(),
      n_source = sum(treatment_stage == source_stage),
      n_target = sum(treatment_stage == target_stage),
      .groups = "drop"
    ) %>%
    mutate(
      expanded = n_target > n_source
    )
  
  patient_counts <- clone_metrics %>%
    filter(expanded) %>%
    group_by(
      patient_id_analysis,
      Response
    ) %>%
    summarise(
      size_gt_2 = sum(clone_size > 2),
      size_gt_5 = sum(clone_size > 5),
      .groups = "drop"
    )
  
  patient_summary <- eligible %>%
    left_join(
      patient_counts,
      by = c(
        "patient_id_analysis",
        "Response"
      )
    ) %>%
    mutate(
      size_gt_2 = replace_na(size_gt_2, 0L),
      size_gt_5 = replace_na(size_gt_5, 0L),
      Response = factor(
        Response,
        levels = c("R", "NR")
      )
    ) %>%
    group_by(Response) %>%
    arrange(
      size_gt_2,
      size_gt_5,
      patient_number,
      .by_group = TRUE
    ) %>%
    mutate(
      plot_id = paste(
        Response,
        row_number(),
        patient_id_analysis,
        sep = "___"
      )
    ) %>%
    ungroup()
  
  levels_order <- patient_summary$plot_id
  
  patient_summary <- patient_summary %>%
    mutate(
      plot_id = factor(
        plot_id,
        levels = levels_order
      )
    )
  
  x_labels <- setNames(
    patient_summary$patient_number,
    patient_summary$plot_id
  )
  
  plot_data <- patient_summary %>%
    pivot_longer(
      cols = c(size_gt_2, size_gt_5),
      names_to = "Threshold",
      values_to = "Clone_Count"
    ) %>%
    mutate(
      Threshold = recode(
        Threshold,
        size_gt_2 = "Size > 2",
        size_gt_5 = "Size > 5"
      )
    )
  
  ggplot(
    plot_data,
    aes(
      x = plot_id,
      y = Clone_Count,
      fill = Threshold
    )
  ) +
    geom_col(
      position = position_dodge(width = 0.72),
      width = 0.62
    ) +
    facet_grid(
      . ~ Response,
      scales = "free_x",
      space = "free_x"
    ) +
    scale_x_discrete(labels = x_labels) +
    scale_fill_manual(
      values = c(
        "Size > 2" = "#3A6FA4",
        "Size > 5" = "#4E9669"
      )
    ) +
    labs(
      title = paste0(
        "Clonotype Expansion (",
        toupper(source_stage),
        " \u2192 ",
        toupper(target_stage),
        ")"
      ),
      x = NULL,
      y = "No. of expanded clonotypes",
      fill = "Clone size"
    ) +
    ggpubr::theme_pubr(
      base_size = 12,
      border = TRUE
    ) +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      legend.position = "bottom",
      panel.grid = element_blank()
    )
}

# ==============================================================================
# 3. 读取数据并更新CD8注释
# ==============================================================================

df_gex <- read.delim(
  "input/df_CD8T_225.tsv",
  stringsAsFactors = FALSE
)

df_regression <- read.csv(
  "input/影像缓解率.csv",
  fileEncoding = "GBK",
  stringsAsFactors = FALSE
)

df_regression$住院号[
  df_regression$住院号 == 2306458
] <- 2306548

df_regression$退缩比例 <- as.numeric(
  gsub("%", "", df_regression$退缩比例)
)

gex_tcr_combined <- read.delim(
  "input/gex_tcr_combined_1216.tsv",
  stringsAsFactors = FALSE
)

required_cols <- c(
  "cell_id",
  "patient_id",
  "patient_number",
  "sample",
  "clone.id",
  "response_mpr",
  "minor_celltype",
  "anatomic_site",
  "treatment_stage"
)

missing_cols <- setdiff(
  required_cols,
  colnames(gex_tcr_combined)
)

if (length(missing_cols) > 0) {
  stop(
    "gex_tcr_combined缺少以下列：",
    paste(missing_cols, collapse = ", ")
  )
}

if (anyDuplicated(df_gex$cell_id) > 0) {
  stop("df_gex中存在重复cell_id。")
}

cd8_annotation <- df_gex %>%
  transmute(
    cell_id = trimws(as.character(cell_id)),
    minor_celltype_new = trimws(
      as.character(minor_celltype)
    )
  )

gex_tcr_combined <- gex_tcr_combined %>%
  mutate(
    cell_id = trimws(as.character(cell_id))
  ) %>%
  left_join(
    cd8_annotation,
    by = "cell_id"
  ) %>%
  mutate(
    minor_celltype = if_else(
      !is.na(minor_celltype_new) &
        minor_celltype_new != "",
      minor_celltype_new,
      as.character(minor_celltype)
    )
  ) %>%
  select(-minor_celltype_new)

# ==============================================================================
# 4. 筛选肿瘤CD8细胞及至少两个有效TCR时间点的患者
# ==============================================================================

cd8_tumor_all <- gex_tcr_combined %>%
  mutate(
    patient_id_analysis = trimws(
      as.character(patient_id)
    ),
    patient_number = trimws(
      as.character(patient_number)
    ),
    sample = trimws(as.character(sample)),
    clone.id = trimws(as.character(clone.id)),
    sample = na_if(sample, ""),
    clone.id = na_if(clone.id, ""),
    treatment_stage = tolower(
      trimws(as.character(treatment_stage))
    ),
    anatomic_site = tolower(
      trimws(as.character(anatomic_site))
    ),
    Response = case_when(
      as.character(response_mpr) == "1" ~ "R",
      as.character(response_mpr) == "0" ~ "NR",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    !is.na(patient_id_analysis),
    patient_id_analysis != "",
    !is.na(Response),
    minor_celltype %in% cd8_clts,
    anatomic_site == "tumor",
    treatment_stage %in% c("pre", "on", "post")
  )


# ------------------------------------------------------------------------------
# 注意：
# stage availability 应根据“有TCR信息的细胞”判断，
# 而不仅仅是该阶段有没有GEX细胞
# ------------------------------------------------------------------------------

patient_stage_status <- cd8_tumor_all %>%
  filter(!is.na(clone.id)) %>%
  distinct(
    patient_id_analysis,
    Response,
    treatment_stage
  ) %>%
  group_by(
    patient_id_analysis,
    Response
  ) %>%
  summarise(
    has_pre = "pre" %in% treatment_stage,
    has_on = "on" %in% treatment_stage,
    has_post = "post" %in% treatment_stage,
    
    n_stages = n_distinct(
      treatment_stage
    ),
    
    at_least_two_stages =
      n_stages >= 2,
    
    complete_three_stages =
      n_stages == 3,
    
    .groups = "drop"
  )


# 至少两个时间点即可用于定义 broad Response Clone
eligible_patients <- patient_stage_status %>%
  filter(at_least_two_stages) %>%
  pull(patient_id_analysis)


cd8_tumor_all <- cd8_tumor_all %>%
  filter(
    patient_id_analysis %in%
      eligible_patients
  )

write_tsv(
  patient_stage_status,
  file.path(
    output_dir,
    "CD8T_patient_stage_status.tsv"
  )
)


cat(
  "至少两个TCR时间点的患者数：",
  length(unique(eligible_patients)),
  "\n"
)

cat(
  "三个TCR时间点齐全的患者数：",
  sum(
    patient_stage_status$complete_three_stages
  ),
  "\n"
)

# ==============================================================================
# 5. 定义整体CD8 Response Clone
# ==============================================================================

data_cd8_tcr <- cd8_tumor_all %>%
  filter(!is.na(clone.id)) %>%
  mutate(
    clone_key = paste(
      patient_id_analysis,
      clone.id,
      sep = "___"
    )
  )

clone_dynamics <- classify_response_clones(
  data_cd8_tcr
)

cell_data_classified <- data_cd8_tcr %>%
  left_join(
    clone_dynamics %>%
      select(
        clone_key,
        clone_size,
        n_pre,
        n_on,
        n_post,
        expanded_pre_on,
        expanded_on_post,
        expanded_pre_post,
        is_response_clone,
        clone_response_type,
        broad_type
      ),
    by = "clone_key"
  )

write_tsv(
  clone_dynamics,
  file.path(
    output_dir,
    "CD8T_clone_dynamics.tsv"
  )
)

write_tsv(
  cell_data_classified,
  file.path(
    output_dir,
    "CD8T_classified_TCR_cells.tsv"
  )
)

# ==============================================================================
# 6. 患者水平比例及R/NR箱线图
# ==============================================================================

patient_response_proportion <- calculate_patient_proportions(
  clone_dynamics,
  cell_data_classified
)

write_tsv(
  patient_response_proportion,
  file.path(
    output_dir,
    "CD8T_patient_response_clone_and_cell_proportions.tsv"
  )
)

overall_boxplot_result <- plot_patient_proportions(
  patient_data = patient_response_proportion,
  title = "Overall CD8 T cells",
  output_pdf = file.path(
    output_dir,
    "CD8T_R_vs_NR_patient_response_clone_and_cell_proportions.pdf"
  ),
  output_statistics = file.path(
    output_dir,
    "CD8T_R_vs_NR_patient_response_statistics.tsv"
  )
)

print(overall_boxplot_result$plot)
print(overall_boxplot_result$statistics)

# ==============================================================================
# 7. Response Clone动态亚型组成
# ==============================================================================

subtype_levels <- c(
  "Quick Response",
  "Delayed Response",
  "Persistent Response"
)

subtype_palette <- c(
  "Quick Response" = "#3A6FA4",
  "Delayed Response" = "#E0823A",
  "Persistent Response" = "#4E9669"
)

response_clone_dynamics <- clone_dynamics %>%
  filter(is_response_clone)

response_clone_cells <- cell_data_classified %>%
  filter(is_response_clone)

if (nrow(response_clone_dynamics) > 0) {
  
  data_sub <- make_proportion_data(
    clone_data = response_clone_dynamics,
    cell_data = response_clone_cells,
    group_var = "clone_response_type",
    category_levels = subtype_levels
  )
  
  patient_numbers <- clone_dynamics %>%
    distinct(
      patient_id_analysis,
      Response
    ) %>%
    count(Response, name = "n_patients") %>%
    complete(
      Response = c("R", "NR"),
      fill = list(n_patients = 0L)
    )
  
  n_R <- patient_numbers$n_patients[
    patient_numbers$Response == "R"
  ]
  
  n_NR <- patient_numbers$n_patients[
    patient_numbers$Response == "NR"
  ]
  
  response_labels <- c(
    "R" = paste0("R\n(n = ", n_R, ")"),
    "NR" = paste0("NR\n(n = ", n_NR, ")")
  )
  
  p_subtype <- plot_stacked_proportion(
    plot_data = data_sub,
    palette = subtype_palette,
    title = "Overall CD8 T cells",
    subtitle = "Response clone dynamic subtypes",
    response_labels = response_labels
  )
  
  print(p_subtype)
  
  ggsave(
    file.path(
      output_dir,
      "CD8T_Response_Clone_Subtype_Proportions.pdf"
    ),
    p_subtype,
    width = 8,
    height = 6
  )
  
  write_tsv(
    data_sub,
    file.path(
      output_dir,
      "CD8T_Response_Clone_Subtype_Proportions.tsv"
    )
  )
}

# ==============================================================================
# 8. Response Clone的CD8表型组成
# ==============================================================================

phenotype_data <- cell_data_classified %>%
  filter(
    is_response_clone,
    minor_celltype %in% cd8_clts
  ) %>%
  count(
    Response,
    minor_celltype,
    name = "cell_count"
  ) %>%
  complete(
    Response = c("R", "NR"),
    minor_celltype = cd8_clts,
    fill = list(cell_count = 0L)
  ) %>%
  group_by(Response) %>%
  mutate(
    total_cells = sum(cell_count),
    Percent = if_else(
      total_cells > 0,
      cell_count / total_cells * 100,
      NA_real_
    )
  ) %>%
  ungroup() %>%
  mutate(
    minor_celltype = factor(
      minor_celltype,
      levels = cd8_clts
    )
  )

p_phenotype <- ggplot(
  phenotype_data,
  aes(
    x = Response,
    y = Percent,
    fill = minor_celltype
  )
) +
  geom_col(
    width = 0.62,
    color = "black",
    linewidth = 0.3
  ) +
  geom_text(
    data = phenotype_data %>%
      filter(Percent > 3),
    aes(
      label = sprintf("%.1f%%", Percent)
    ),
    position = position_stack(vjust = 0.5),
    size = 3
  ) +
  scale_fill_manual(
    values = cd8t_subtype_col,
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    labels = function(x) paste0(x, "%")
  ) +
  labs(
    title = "Phenotype Composition of Response Clones",
    x = NULL,
    y = "Percentage of Cells",
    fill = "CD8 subtype"
  ) +
  theme_classic(base_size = 13)

ggsave(
  file.path(
    output_dir,
    "CD8T_Response_Clone_Phenotype_Composition.pdf"
  ),
  p_phenotype,
  width = 9,
  height = 6
)

write_tsv(
  phenotype_data,
  file.path(
    output_dir,
    "CD8T_Response_Clone_Phenotype_Composition.tsv"
  )
)

# ==============================================================================
# 9. PRE→ON、ON→POST、PRE→POST扩增克隆数
# ==============================================================================

stage_pairs <- list(
  c("pre", "on"),
  c("on", "post"),
  c("pre", "post")
)

for (stage_pair in stage_pairs) {
  
  source_stage <- stage_pair[1]
  target_stage <- stage_pair[2]
  
  p_expansion <- plot_patient_expansion(
    cd8_tumor_all,
    source_stage,
    target_stage
  )
  
  if (!is.null(p_expansion)) {
    
    ggsave(
      file.path(
        output_dir,
        paste0(
          "CD8T_Clonotype_expansion_",
          source_stage,
          "_",
          target_stage,
          ".pdf"
        )
      ),
      p_expansion,
      width = 8,
      height = 6
    )
  }
}

message(
  "整体CD8分析完成。输出目录：",
  output_dir
)


#----------------------补充分析 top克隆的占比----------------------------------#
# ==============================================================================
# 8. Response Clone frequency-rank / clonal-space analysis
#    Mimic Figure 1G-H:
#    within each patient × time point, rank Response Clones by cell number
# ==============================================================================

rc_rank_output_dir <- file.path(
  output_dir,
  "RC_frequency_rank_analysis"
)

dir.create(
  rc_rank_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------------------------
# 8.1 参数
# ------------------------------------------------------------------------------

stage_levels <- c(
  "pre",
  "on",
  "post"
)

rank_levels <- c(
  "Top 5",
  "Top 6-10",
  "Top 11-20",
  ">20"
)


# ------------------------------------------------------------------------------
# 8.2 每个 patient × stage 的全部 TCR+ CD8 cell 数
#
# clonal space 的分母：
# 该患者、该时间点所有具有 TCR 信息的 CD8 T cells
# ------------------------------------------------------------------------------

patient_stage_total <- cell_data_classified %>%
  filter(
    treatment_stage %in% stage_levels
  ) %>%
  group_by(
    patient_id_analysis,
    patient_number,
    Response,
    treatment_stage
  ) %>%
  summarise(
    total_tcr_cells = n(),
    .groups = "drop"
  )


# ------------------------------------------------------------------------------
# 8.3 只取 Response Clones
#
# 注意：
# RC 身份已经由 pre/on/post 三阶段整体动态提前定义好。
#
# 这里重新计算的是：
# 某一个具体时间点，该 RC 在该时间点有多少个 cells。
# ------------------------------------------------------------------------------

rc_clone_stage <- cell_data_classified %>%
  filter(
    is_response_clone,
    treatment_stage %in% stage_levels
  ) %>%
  group_by(
    patient_id_analysis,
    patient_number,
    Response,
    treatment_stage,
    clone_key,
    clone.id
  ) %>%
  summarise(
    rc_cell_count = n(),
    .groups = "drop"
  )


# ------------------------------------------------------------------------------
# 8.4 在每个 patient × stage 内，对 RC 按 cell number 降序排名
#
# 固定 rank 分层：
#
# rank 1-2    -> Top 2
# rank 3-5    -> Top 3-5
# rank 6-10   -> Top 6-10
# rank 11-20  -> Top 11-20
# rank >20    -> >20
#
# 排名仅在 Response Clones 内进行
# ------------------------------------------------------------------------------

rc_clone_stage_ranked <- rc_clone_stage %>%
  group_by(
    patient_id_analysis,
    patient_number,
    Response,
    treatment_stage
  ) %>%
  arrange(
    desc(rc_cell_count),
    clone_key,
    .by_group = TRUE
  ) %>%
  mutate(
    n_rc_clonotypes = n(),
    
    rc_rank = row_number(),
    
    rank_group = case_when(
      rc_rank <= 2 ~
        "Top 2",
      
      rc_rank <= 5 ~
        "Top 3-5",
      
      rc_rank <= 10 ~
        "Top 6-10",
      
      rc_rank <= 20 ~
        "Top 11-20",
      
      TRUE ~
        ">20"
    )
  ) %>%
  ungroup() %>%
  mutate(
    rank_group = factor(
      rank_group,
      levels = rank_levels
    ),
    
    treatment_stage = factor(
      treatment_stage,
      levels = stage_levels
    ),
    
    Response = factor(
      Response,
      levels = c("NR", "R")
    )
  )


# ------------------------------------------------------------------------------
# 8.5 QC：每个 patient × stage 有多少 RC clonotypes / RC cells
# ------------------------------------------------------------------------------

rc_stage_qc <- rc_clone_stage_ranked %>%
  group_by(
    patient_id_analysis,
    patient_number,
    Response,
    treatment_stage
  ) %>%
  summarise(
    n_rc_clonotypes_stage = n_distinct(
      clone_key
    ),
    
    total_rc_cells_stage = sum(
      rc_cell_count
    ),
    
    .groups = "drop"
  )


# ------------------------------------------------------------------------------
# 8.6 每个 rank group 中 RC 的总 cell number
# ------------------------------------------------------------------------------

rc_rank_summary <- rc_clone_stage_ranked %>%
  group_by(
    patient_id_analysis,
    patient_number,
    Response,
    treatment_stage,
    rank_group
  ) %>%
  summarise(
    rc_cells_in_rank = sum(
      rc_cell_count
    ),
    
    rc_clonotypes_in_rank = n_distinct(
      clone_key
    ),
    
    .groups = "drop"
  )


# ------------------------------------------------------------------------------
# 8.7 建立完整 patient × stage × rank grid
#
# 即使某一个 rank 没有 RC，也补成 0。
#
# 例如 RC 数量很少时，
# "Top 1-2%" 可能没有任何 clone，
# 此时 clonal space = 0。
# ------------------------------------------------------------------------------

rc_clonal_space <- tidyr::crossing(
  patient_stage_total,
  rank_group = rank_levels
) %>%
  mutate(
    rank_group = factor(
      rank_group,
      levels = rank_levels
    )
  ) %>%
  left_join(
    rc_rank_summary,
    by = c(
      "patient_id_analysis",
      "patient_number",
      "Response",
      "treatment_stage",
      "rank_group"
    )
  ) %>%
  left_join(
    rc_stage_qc,
    by = c(
      "patient_id_analysis",
      "patient_number",
      "Response",
      "treatment_stage"
    )
  ) %>%
  mutate(
    rc_cells_in_rank = replace_na(
      rc_cells_in_rank,
      0L
    ),
    
    rc_clonotypes_in_rank = replace_na(
      rc_clonotypes_in_rank,
      0L
    ),
    
    n_rc_clonotypes_stage = replace_na(
      n_rc_clonotypes_stage,
      0L
    ),
    
    total_rc_cells_stage = replace_na(
      total_rc_cells_stage,
      0L
    ),
    
    # ----------------------------------------------------------
    # 关键定义：
    #
    # clonal space =
    # 某一 rank 的 RC cell 数
    # /
    # 该 patient × stage 全部 TCR+ CD8 cell 数
    # ----------------------------------------------------------
    
    clonal_space = if_else(
      total_tcr_cells > 0,
      rc_cells_in_rank /
        total_tcr_cells,
      NA_real_
    ),
    
    clonal_space_percent =
      clonal_space * 100,
    
    Response = factor(
      Response,
      levels = c("NR", "R")
    ),
    
    treatment_stage = factor(
      treatment_stage,
      levels = stage_levels
    )
  )


write_tsv(
  rc_clonal_space,
  file.path(
    rc_rank_output_dir,
    "CD8T_RC_frequency_rank_clonal_space.tsv"
  )
)


# ==============================================================================
# 9. R vs NR statistics for each stage × rank
# ==============================================================================

rc_rank_statistics <- rc_clonal_space %>%
  group_by(
    treatment_stage,
    rank_group
  ) %>%
  group_modify(
    ~ {
      
      x_nr <- .x$clonal_space[
        .x$Response == "NR"
      ]
      
      x_r <- .x$clonal_space[
        .x$Response == "R"
      ]
      
      x_nr <- x_nr[
        is.finite(x_nr)
      ]
      
      x_r <- x_r[
        is.finite(x_r)
      ]
      
      
      p_value <- if (
        length(x_nr) >= 2 &&
        length(x_r) >= 2
      ) {
        
        wilcox.test(
          x_r,
          x_nr,
          paired = FALSE,
          exact = FALSE
        )$p.value
        
      } else {
        
        NA_real_
        
      }
      
      
      tibble(
        n_NR = length(x_nr),
        n_R = length(x_r),
        
        median_NR = if (
          length(x_nr) > 0
        ) {
          median(
            x_nr,
            na.rm = TRUE
          )
        } else {
          NA_real_
        },
        
        median_R = if (
          length(x_r) > 0
        ) {
          median(
            x_r,
            na.rm = TRUE
          )
        } else {
          NA_real_
        },
        
        mean_NR = if (
          length(x_nr) > 0
        ) {
          mean(
            x_nr,
            na.rm = TRUE
          )
        } else {
          NA_real_
        },
        
        mean_R = if (
          length(x_r) > 0
        ) {
          mean(
            x_r,
            na.rm = TRUE
          )
        } else {
          NA_real_
        },
        
        p_value = p_value
      )
    }
  ) %>%
  ungroup() %>%
  mutate(
    # 全部 stage × rank 共 15 个检验的 BH 校正
    p_adj_BH_global = p.adjust(
      p_value,
      method = "BH"
    )
  ) %>%
  group_by(
    treatment_stage
  ) %>%
  mutate(
    # 每个时间点内部 5 个 rank 的 BH 校正
    p_adj_BH_stage = p.adjust(
      p_value,
      method = "BH"
    )
  ) %>%
  ungroup() %>%
  mutate(
    significance = case_when(
      is.na(p_value) ~ "",
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    
    p_label = case_when(
      is.na(p_value) ~
        "P = NA",
      
      p_value < 0.001 ~
        "P < 0.001",
      
      TRUE ~
        paste0(
          "P = ",
          formatC(
            p_value,
            format = "f",
            digits = 3
          )
        )
    )
  )


write_tsv(
  rc_rank_statistics,
  file.path(
    rc_rank_output_dir,
    "CD8T_RC_frequency_rank_R_vs_NR_statistics.tsv"
  )
)


print(
  rc_rank_statistics
)


# ==============================================================================
# 10. Figure 1H-like:
#     R vs NR comparison across RC frequency ranks
# ==============================================================================

annotation_rank <- rc_clonal_space %>%
  group_by(
    treatment_stage,
    rank_group
  ) %>%
  summarise(
    y_max = max(
      clonal_space_percent,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) %>%
  left_join(
    rc_rank_statistics %>%
      select(
        treatment_stage,
        rank_group,
        p_value,
        p_label
      ),
    by = c(
      "treatment_stage",
      "rank_group"
    )
  ) %>%
  mutate(
    label_y = if_else(
      is.finite(y_max),
      y_max + max(
        rc_clonal_space$clonal_space_percent,
        na.rm = TRUE
      ) * 0.06,
      NA_real_
    )
  )


p_rc_rank <- ggplot(
  rc_clonal_space,
  aes(
    x = rank_group,
    y = clonal_space_percent,
    fill = Response,
    color = Response
  )
) +
  geom_boxplot(
    position = position_dodge(
      width = 0.72
    ),
    width = 0.58,
    outlier.shape = NA,
    alpha = 0.65,
    linewidth = 0.55
  ) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.08,
      dodge.width = 0.72
    ),
    size = 2.2,
    alpha = 0.85
  ) +
  geom_text(
    data = annotation_rank,
    aes(
      x = rank_group,
      y = label_y,
      label = p_label
    ),
    inherit.aes = FALSE,
    size = 3.1,
    color = "black"
  ) +
  facet_wrap(
    ~treatment_stage,
    nrow = 1,
    labeller = as_labeller(
      c(
        "pre" = "Pre-treatment",
        "on" = "On-treatment",
        "post" = "Post-treatment"
      )
    )
  ) +
  scale_fill_manual(
    values = c(
      "NR" = "#E69F00",
      "R" = "#4C78A8"
    ),
    drop = FALSE
  ) +
  scale_color_manual(
    values = c(
      "NR" = "#E69F00",
      "R" = "#4C78A8"
    ),
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = function(x) {
      paste0(
        round(x, 1),
        "%"
      )
    },
    expand = expansion(
      mult = c(
        0.03,
        0.18
      )
    )
  ) +
  labs(
    title = "Clonal space of Response Clones across frequency ranks",
    subtitle = "RC clonotypes ranked independently within each patient and time point",
    x = NULL,
    y = "Clonal space",
    fill = NULL,
    color = NULL
  ) +
  ggpubr::theme_pubr(
    base_size = 12,
    border = TRUE
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 14
    ),
    
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10
    ),
    
    strip.background = element_rect(
      fill = "#F2F2F2",
      color = "black"
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    
    axis.text.x = element_text(
      angle = 35,
      hjust = 1,
      color = "black"
    ),
    
    axis.text.y = element_text(
      color = "black"
    ),
    
    legend.position = "bottom",
    
    panel.grid = element_blank()
  )


ggsave(
  file.path(
    rc_rank_output_dir,
    "CD8T_RC_frequency_rank_clonal_space_R_vs_NR.pdf"
  ),
  p_rc_rank,
  width = 12,
  height = 5.5
)


print(
  p_rc_rank
)


# ==============================================================================
# 11. Top 2 RC analysis:
#     inspect dominant Response Clones across Pre / On / Post
# ==============================================================================

top2_rc_space <- rc_clonal_space %>%
  filter(
    rank_group == "Top 2"
  )


top2_statistics <- top2_rc_space %>%
  group_by(
    treatment_stage
  ) %>%
  group_modify(
    ~ {
      
      x_nr <- .x$clonal_space[
        .x$Response == "NR"
      ]
      
      x_r <- .x$clonal_space[
        .x$Response == "R"
      ]
      
      x_nr <- x_nr[is.finite(x_nr)]
      x_r <- x_r[is.finite(x_r)]
      
      
      p_value <- if (
        length(x_nr) >= 2 &&
        length(x_r) >= 2
      ) {
        
        wilcox.test(
          x_r,
          x_nr,
          paired = FALSE,
          exact = FALSE
        )$p.value
        
      } else {
        
        NA_real_
        
      }
      
      
      tibble(
        n_NR = length(x_nr),
        n_R = length(x_r),
        
        median_NR = if (
          length(x_nr) > 0
        ) {
          median(x_nr)
        } else {
          NA_real_
        },
        
        median_R = if (
          length(x_r) > 0
        ) {
          median(x_r)
        } else {
          NA_real_
        },
        
        p_value = p_value
      )
    }
  ) %>%
  ungroup() %>%
  mutate(
    p_label = case_when(
      is.na(p_value) ~
        "P = NA",
      
      p_value < 0.001 ~
        "P < 0.001",
      
      TRUE ~
        paste0(
          "P = ",
          formatC(
            p_value,
            format = "f",
            digits = 3
          )
        )
    )
  )


write_tsv(
  top2_statistics,
  file.path(
    rc_rank_output_dir,
    "CD8T_Top2_RC_R_vs_NR_statistics.tsv"
  )
)


top2_annotation <- top2_rc_space %>%
  group_by(
    treatment_stage
  ) %>%
  summarise(
    y_max = max(
      clonal_space_percent,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  left_join(
    top2_statistics,
    by = "treatment_stage"
  ) %>%
  mutate(
    label_y =
      y_max +
      max(
        top2_rc_space$clonal_space_percent,
        na.rm = TRUE
      ) * 0.08
  )


p_top2 <- ggplot(
  top2_rc_space,
  aes(
    x = treatment_stage,
    y = clonal_space_percent,
    fill = Response,
    color = Response
  )
) +
  geom_boxplot(
    aes(
      group = interaction(
        treatment_stage,
        Response
      )
    ),
    position = position_dodge(
      width = 0.72
    ),
    width = 0.58,
    outlier.shape = NA,
    alpha = 0.65
  ) +
  geom_point(
    aes(
      group = Response
    ),
    position = position_jitterdodge(
      jitter.width = 0.08,
      dodge.width = 0.72
    ),
    size = 2.4,
    alpha = 0.85
  ) +
  geom_text(
    data = top2_annotation,
    aes(
      x = treatment_stage,
      y = label_y,
      label = p_label
    ),
    inherit.aes = FALSE,
    color = "black",
    size = 3.6
  ) +
  scale_x_discrete(
    labels = c(
      "pre" = "Pre",
      "on" = "On-treatment",
      "post" = "Post"
    )
  ) +
  scale_fill_manual(
    values = c(
      "NR" = "#E69F00",
      "R" = "#4C78A8"
    )
  ) +
  scale_color_manual(
    values = c(
      "NR" = "#E69F00",
      "R" = "#4C78A8"
    )
  ) +
  scale_y_continuous(
    labels = function(x) {
      paste0(
        round(x, 1),
        "%"
      )
    },
    expand = expansion(
      mult = c(
        0.03,
        0.20
      )
    )
  ) +
  labs(
    title = "Clonal space of Top 2 Response Clones",
    subtitle = "R vs NR across treatment stages",
    x = NULL,
    y = "Clonal space",
    fill = NULL,
    color = NULL
  ) +
  ggpubr::theme_pubr(
    base_size = 12,
    border = TRUE
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    
    legend.position = "bottom",
    
    panel.grid = element_blank()
  )


ggsave(
  file.path(
    rc_rank_output_dir,
    "CD8T_Top2_RC_clonal_space_pre_on_post_R_vs_NR.pdf"
  ),
  p_top2,
  width = 7.5,
  height = 5.5
)


print(p_top2)
