#!/usr/bin/env Rscript

# ==============================================================================
# CD8 T-cell subtype clonotype expansion analysis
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
})

# ==============================================================================
# 1. 参数
# ==============================================================================

output_root <- "output/CD8T_expansion_by_subtype_patient_level"

dir.create(
  output_root,
  recursive = TRUE,
  showWarnings = FALSE
)

cd8_clts <- c(
  "CD8_c01_Tem/Teff_CXCR4",
  "CD8_c02_Tem/Teff_CCL5",
  "CD8_c03_Tex_CXCL13",
  "CD8_c04_Tex_GNLY",
  "CD8_c05_Tex_IFNG",
  "CD8_c06_T_IL7R",
  "CD8_c07_Temra_FGFBP2"
)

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

make_safe_name <- function(x) {
  x %>%
    str_replace_all("[^A-Za-z0-9_-]+", "_") %>%
    str_replace_all("_+", "_") %>%
    str_remove("^_") %>%
    str_remove("_$")
}

# ==============================================================================
# 2. 通用函数
# ==============================================================================

classify_response_clones <- function(
    tcr_data,
    patient_stage_status) {
  
  # ---------------------------------------------------------------------------
  # 加入患者真实存在的TCR时间点
  # ---------------------------------------------------------------------------
  
  stage_info <- patient_stage_status %>%
    select(
      patient_id_analysis,
      Response,
      has_pre,
      has_on,
      has_post,
      n_stages,
      complete_three_stages
    )
  
  
  # ---------------------------------------------------------------------------
  # 每个clone在不同时间点的细胞数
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
      stage_info,
      by = c(
        "patient_id_analysis",
        "Response"
      )
    ) %>%
    
    mutate(
      
      # -----------------------------------------------------------------------
      # 只有对应的两个时间点真实存在，才允许进行该比较
      # -----------------------------------------------------------------------
      
      valid_pre_on =
        has_pre & has_on,
      
      valid_on_post =
        has_on & has_post,
      
      valid_pre_post =
        has_pre & has_post,
      
      
      # -----------------------------------------------------------------------
      # Clone expansion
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
      # Response Clone
      #
      # 保持原定义：
      # total clone size >= 3
      # 且至少存在一个有效时间比较出现扩增
      # -----------------------------------------------------------------------
      
      is_response_clone =
        clone_size >= 3 &
        (
          expanded_pre_on |
            expanded_on_post |
            expanded_pre_post
        ),
      
      
      # -----------------------------------------------------------------------
      # 动态亚型
      #
      # Quick / Delayed / Persistent
      # 只对三个时间点齐全的患者定义
      #
      # 两阶段患者虽然可以定义为RC，
      # 但不强行归入这三个轨迹类型
      # -----------------------------------------------------------------------
      
      clone_response_type = case_when(
        
        !is_response_clone ~
          "Non-Response Clone",
        
        complete_three_stages &
          n_on > n_pre &
          n_post <= n_on ~
          "Quick Response",
        
        complete_three_stages &
          n_on <= n_pre &
          n_post > n_on ~
          "Delayed Response",
        
        complete_three_stages &
          n_on > n_pre &
          n_post > n_on ~
          "Persistent Response",
        
        is_response_clone ~
          "Pairwise Response",
        
        TRUE ~
          "Non-Response Clone"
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
  
  clone_prop <- clone_dynamics %>%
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
  
  cell_prop <- classified_cells %>%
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
    clone_prop,
    cell_prop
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
    statistics_file) {
  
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
            median(x_nr)
          } else {
            NA_real_
          },
          median_R = if (length(x_r) > 0) {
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
    statistics_file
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
        select(Metric, p_label),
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
      alpha = 0.7,
      linewidth = 0.6
    ) +
    geom_jitter(
      width = 0.12,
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
      color = "black"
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
      size = 3.7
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
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        color = "grey35"
      ),
      strip.text = element_text(
        face = "bold",
        size = 10
      ),
      axis.text.x = element_text(
        face = "bold",
        color = "black"
      ),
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
    category_levels) {
  
  clone_summary <- clone_data %>%
    distinct(
      Response,
      clone_key,
      clone_response_type
    ) %>%
    count(
      Response,
      clone_response_type,
      name = "Count"
    ) %>%
    complete(
      Response = c("R", "NR"),
      clone_response_type = category_levels,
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
    ungroup() %>%
    rename(category = clone_response_type)
  
  cell_summary <- cell_data %>%
    count(
      Response,
      clone_response_type,
      name = "Count"
    ) %>%
    complete(
      Response = c("R", "NR"),
      clone_response_type = category_levels,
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
    ungroup() %>%
    rename(category = clone_response_type)
  
  bind_rows(
    clone_summary,
    cell_summary
  ) %>%
    mutate(
      Response = factor(
        Response,
        levels = c("R", "NR")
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
    title) {
  
  plot_data <- plot_data %>%
    mutate(
      label = if_else(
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
      color = "white"
    ) +
    geom_text(
      aes(label = label),
      position = position_stack(vjust = 0.5),
      size = 3
    ) +
    facet_wrap(~Metric, nrow = 1) +
    scale_fill_manual(
      values = subtype_palette,
      drop = FALSE,
      name = NULL
    ) +
    scale_y_continuous(
      limits = c(0, 100),
      labels = function(x) paste0(x, "%")
    ) +
    labs(
      title = title,
      subtitle = "Response clone dynamic subtypes",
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
      legend.position = "bottom",
      panel.grid = element_blank()
    )
}


plot_patient_expansion <- function(
    data,
    source_stage,
    target_stage) {
  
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
      complete = all(
        c(source_stage, target_stage) %in%
          treatment_stage
      ),
      .groups = "drop"
    ) %>%
    filter(complete)
  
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
      n_source = sum(
        treatment_stage == source_stage
      ),
      n_target = sum(
        treatment_stage == target_stage
      ),
      .groups = "drop"
    ) %>%
    mutate(
      expanded = n_target > n_source
    )
  
  counts <- clone_metrics %>%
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
      counts,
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
    arrange(
      Response,
      size_gt_2,
      size_gt_5
    ) %>%
    mutate(
      plot_id = paste(
        Response,
        row_number(),
        patient_id_analysis,
        sep = "___"
      ),
      plot_id = factor(
        plot_id,
        levels = plot_id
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
      position = "dodge"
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
      y = "No. of expanded clonotypes"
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
      legend.position = "bottom"
    )
}

## 新增 Top Response Clone clonal-space 函数
# ==============================================================================
# Response Clone rank-based clonal-space analysis
#
# Rank groups:
#   Top 2
#   Top 3-5
#   Top 6-10
#   Top 11-20
#   >20
#
# Clonal space:
#
# RC cells in the rank group
# ----------------------------------------------
# all TCR+ cells of this CD8 subtype at that
# patient × treatment stage
# ==============================================================================

analyze_rc_clonal_space <- function(
    classified_cells,
    subtype_dir,
    safe_subtype,
    current_subtype) {
  
  
  stage_levels <- c(
    "pre",
    "on",
    "post"
  )
  
  
  rank_levels <- c(
    "Top 2",
    "Top 3-5",
    "Top 6-10",
    "Top 11-20",
    ">20"
  )
  
  
  # ---------------------------------------------------------------------------
  # 1. 每个 patient × stage 中
  #    该CD8亚群所有TCR+ cell数
  #
  #    这是clonal space的分母
  # ---------------------------------------------------------------------------
  
  patient_stage_total <- classified_cells %>%
    
    filter(
      treatment_stage %in%
        stage_levels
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
  
  
  # ---------------------------------------------------------------------------
  # 2. 每个RC在每个时间点的cell number
  # ---------------------------------------------------------------------------
  
  rc_clone_stage <- classified_cells %>%
    
    filter(
      is_response_clone,
      
      treatment_stage %in%
        stage_levels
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
  
  
  # 如果该亚群完全没有RC，直接返回
  if (nrow(rc_clone_stage) == 0) {
    
    message(
      current_subtype,
      ": no Response Clones for rank analysis."
    )
    
    return(NULL)
  }
  
  
  # ---------------------------------------------------------------------------
  # 3. 每个 patient × stage 内部按照RC cell number排名
  # ---------------------------------------------------------------------------
  
  rc_clone_stage_ranked <-
    rc_clone_stage %>%
    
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
      
      rc_rank =
        row_number(),
      
      rank_group =
        case_when(
          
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
    
    ungroup()
  
  
  write_tsv(
    rc_clone_stage_ranked,
    
    file.path(
      subtype_dir,
      paste0(
        safe_subtype,
        "_RC_ranked_clonotypes_by_patient_stage.tsv"
      )
    )
  )
  
  
  # ---------------------------------------------------------------------------
  # 4. QC：
  #    每个 patient × stage 有多少RC / RC cells
  # ---------------------------------------------------------------------------
  
  rc_stage_qc <-
    rc_clone_stage_ranked %>%
    
    group_by(
      patient_id_analysis,
      patient_number,
      Response,
      treatment_stage
    ) %>%
    
    summarise(
      
      n_rc_clonotypes_stage =
        n_distinct(
          clone_key
        ),
      
      total_rc_cells_stage =
        sum(
          rc_cell_count
        ),
      
      .groups = "drop"
    )
  
  
  write_tsv(
    rc_stage_qc,
    
    file.path(
      subtype_dir,
      paste0(
        safe_subtype,
        "_RC_rank_analysis_QC.tsv"
      )
    )
  )
  
  
  # ---------------------------------------------------------------------------
  # 5. 每个rank中的RC cell number
  # ---------------------------------------------------------------------------
  
  rc_rank_summary <-
    rc_clone_stage_ranked %>%
    
    group_by(
      patient_id_analysis,
      patient_number,
      Response,
      treatment_stage,
      rank_group
    ) %>%
    
    summarise(
      
      rc_cells_in_rank =
        sum(
          rc_cell_count
        ),
      
      rc_clonotypes_in_rank =
        n_distinct(
          clone_key
        ),
      
      .groups = "drop"
    )
  
  
  # ---------------------------------------------------------------------------
  # 6. 建立完整 patient × stage × rank
  #
  # 某患者没有第11-20名RC时，
  # 该rank的clonal space记为0
  # ---------------------------------------------------------------------------
  
  rc_clonal_space <-
    tidyr::crossing(
      patient_stage_total,
      rank_group = rank_levels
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
      
      rc_cells_in_rank =
        replace_na(
          rc_cells_in_rank,
          0L
        ),
      
      rc_clonotypes_in_rank =
        replace_na(
          rc_clonotypes_in_rank,
          0L
        ),
      
      n_rc_clonotypes_stage =
        replace_na(
          n_rc_clonotypes_stage,
          0L
        ),
      
      total_rc_cells_stage =
        replace_na(
          total_rc_cells_stage,
          0L
        ),
      
      
      # -----------------------------------------------------------------------
      # Clonal space
      #
      # 分子：
      # 某rank中的Response Clone cells
      #
      # 分母：
      # 该患者该时间点该CD8亚群全部TCR+ cells
      # -----------------------------------------------------------------------
      
      clonal_space =
        if_else(
          total_tcr_cells > 0,
          
          rc_cells_in_rank /
            total_tcr_cells,
          
          NA_real_
        ),
      
      clonal_space_percent =
        clonal_space * 100,
      
      
      Response =
        factor(
          Response,
          levels = c(
            "NR",
            "R"
          )
        ),
      
      treatment_stage =
        factor(
          treatment_stage,
          levels = stage_levels
        ),
      
      rank_group =
        factor(
          rank_group,
          levels = rank_levels
        )
    )
  
  
  write_tsv(
    rc_clonal_space,
    
    file.path(
      subtype_dir,
      paste0(
        safe_subtype,
        "_RC_rank_clonal_space.tsv"
      )
    )
  )
  
  
  # ---------------------------------------------------------------------------
  # 7. 每个 stage × rank：
  #    R vs NR
  # ---------------------------------------------------------------------------
  
  rc_rank_statistics <-
    rc_clonal_space %>%
    
    group_by(
      treatment_stage,
      rank_group
    ) %>%
    
    group_modify(
      ~ {
        
        x_nr <-
          .x$clonal_space[
            .x$Response == "NR"
          ]
        
        x_r <-
          .x$clonal_space[
            .x$Response == "R"
          ]
        
        
        x_nr <-
          x_nr[
            is.finite(x_nr)
          ]
        
        x_r <-
          x_r[
            is.finite(x_r)
          ]
        
        
        p_value <-
          if (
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
          
          n_NR =
            length(x_nr),
          
          n_R =
            length(x_r),
          
          median_NR =
            if (
              length(x_nr) > 0
            ) {
              median(
                x_nr,
                na.rm = TRUE
              )
            } else {
              NA_real_
            },
          
          median_R =
            if (
              length(x_r) > 0
            ) {
              median(
                x_r,
                na.rm = TRUE
              )
            } else {
              NA_real_
            },
          
          mean_NR =
            if (
              length(x_nr) > 0
            ) {
              mean(
                x_nr,
                na.rm = TRUE
              )
            } else {
              NA_real_
            },
          
          mean_R =
            if (
              length(x_r) > 0
            ) {
              mean(
                x_r,
                na.rm = TRUE
              )
            } else {
              NA_real_
            },
          
          p_value =
            p_value
        )
      }
    ) %>%
    
    ungroup() %>%
    
    mutate(
      
      # 所有比较整体BH
      p_adj_BH_global =
        p.adjust(
          p_value,
          method = "BH"
        )
    ) %>%
    
    group_by(
      treatment_stage
    ) %>%
    
    mutate(
      
      # 每个时间点内部5个rank做BH
      p_adj_BH_stage =
        p.adjust(
          p_value,
          method = "BH"
        )
    ) %>%
    
    ungroup() %>%
    
    mutate(
      
      p_label =
        case_when(
          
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
      subtype_dir,
      paste0(
        safe_subtype,
        "_RC_rank_R_vs_NR_statistics.tsv"
      )
    )
  )
  
  
  # ---------------------------------------------------------------------------
  # 8. P值标注位置
  # ---------------------------------------------------------------------------
  
  panel_max <-
    rc_clonal_space %>%
    
    group_by(
      treatment_stage
    ) %>%
    
    summarise(
      
      panel_max =
        max(
          clonal_space_percent,
          na.rm = TRUE
        ),
      
      .groups = "drop"
    )
  
  
  annotation <-
    rc_rank_statistics %>%
    
    left_join(
      panel_max,
      by = "treatment_stage"
    ) %>%
    
    mutate(
      
      label_y =
        if_else(
          panel_max > 0,
          panel_max * 1.08,
          1
        )
    )
  
  
  # ---------------------------------------------------------------------------
  # 9. Figure 1H-like plot
  # ---------------------------------------------------------------------------
  
  p_rank <-
    ggplot(
      rc_clonal_space,
      aes(
        x = rank_group,
        y = clonal_space_percent,
        fill = Response,
        color = Response
      )
    ) +
    
    geom_boxplot(
      position =
        position_dodge(
          width = 0.72
        ),
      
      width = 0.58,
      outlier.shape = NA,
      alpha = 0.65,
      linewidth = 0.55
    ) +
    
    geom_point(
      position =
        position_jitterdodge(
          jitter.width = 0.08,
          dodge.width = 0.72,
          seed = 123
        ),
      
      size = 2.0,
      alpha = 0.85
    ) +
    
    geom_text(
      data = annotation,
      
      aes(
        x = rank_group,
        y = label_y,
        label = p_label
      ),
      
      inherit.aes = FALSE,
      size = 3,
      color = "black"
    ) +
    
    facet_wrap(
      ~treatment_stage,
      nrow = 1,
      
      labeller =
        as_labeller(
          c(
            "pre" =
              "Pre-treatment",
            
            "on" =
              "On-treatment",
            
            "post" =
              "Post-treatment"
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
      labels =
        function(x) {
          paste0(
            round(
              x,
              1
            ),
            "%"
          )
        },
      
      expand =
        expansion(
          mult = c(
            0.03,
            0.18
          )
        )
    ) +
    
    labs(
      title =
        paste0(
          current_subtype,
          ": Response Clone clonal space"
        ),
      
      subtitle =
        "Response Clones ranked within each patient and treatment stage",
      
      x = NULL,
      
      y =
        "Clonal space",
      
      fill = NULL,
      color = NULL
    ) +
    
    ggpubr::theme_pubr(
      base_size = 12,
      border = TRUE
    ) +
    
    theme(
      
      plot.title =
        element_text(
          face = "bold",
          hjust = 0.5
        ),
      
      plot.subtitle =
        element_text(
          hjust = 0.5,
          size = 10
        ),
      
      strip.background =
        element_rect(
          fill = "#F2F2F2",
          color = "black"
        ),
      
      strip.text =
        element_text(
          face = "bold"
        ),
      
      axis.text.x =
        element_text(
          angle = 35,
          hjust = 1,
          color = "black"
        ),
      
      legend.position =
        "bottom",
      
      panel.grid =
        element_blank()
    )
  
  
  ggsave(
    file.path(
      subtype_dir,
      paste0(
        safe_subtype,
        "_RC_rank_clonal_space_R_vs_NR.pdf"
      )
    ),
    
    p_rank,
    width = 12,
    height = 5.5
  )
  
  
  return(
    list(
      plot =
        p_rank,
      
      clonal_space =
        rc_clonal_space,
      
      statistics =
        rc_rank_statistics,
      
      qc =
        rc_stage_qc
    )
  )
}

# ==============================================================================
# 3. 读取数据并更新CD8注释
# ==============================================================================

df_gex <- read.delim(
  "input/df_CD8T_225.tsv",
  stringsAsFactors = FALSE
)

gex_tcr_combined <- read.delim(
  "input/gex_tcr_combined_1216.tsv",
  stringsAsFactors = FALSE
)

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
# 4. 整理肿瘤CD8细胞
#    至少有两个有效TCR时间点即可纳入Response Clone分析
# ==============================================================================

cd8_tumor_all <- gex_tcr_combined %>%
  mutate(
    patient_id_analysis = trimws(
      as.character(patient_id)
    ),
    
    patient_number = trimws(
      as.character(patient_number)
    ),
    
    clone.id = trimws(
      as.character(clone.id)
    ),
    
    clone.id = na_if(
      clone.id,
      ""
    ),
    
    treatment_stage = tolower(
      trimws(
        as.character(treatment_stage)
      )
    ),
    
    anatomic_site = tolower(
      trimws(
        as.character(anatomic_site)
      )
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
    treatment_stage %in%
      c("pre", "on", "post")
  )


# ------------------------------------------------------------------------------
# 判断每位患者哪些时间点有真实的TCR数据
#
# 注意：
# 用 !is.na(clone.id) 判断，而不是单纯看有没有GEX细胞
# ------------------------------------------------------------------------------

patient_stage_status <- cd8_tumor_all %>%
  filter(
    !is.na(clone.id)
  ) %>%
  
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
    
    has_pre =
      "pre" %in% treatment_stage,
    
    has_on =
      "on" %in% treatment_stage,
    
    has_post =
      "post" %in% treatment_stage,
    
    n_stages =
      n_distinct(treatment_stage),
    
    at_least_two_stages =
      n_stages >= 2,
    
    complete_three_stages =
      n_stages == 3,
    
    .groups = "drop"
  )


# ------------------------------------------------------------------------------
# 至少两个TCR时间点即可进入主要RC分析
# ------------------------------------------------------------------------------

eligible_patients <- patient_stage_status %>%
  filter(
    at_least_two_stages
  ) %>%
  pull(
    patient_id_analysis
  )


cd8_tumor_all <- cd8_tumor_all %>%
  filter(
    patient_id_analysis %in%
      eligible_patients
  )


write_tsv(
  patient_stage_status,
  file.path(
    output_root,
    "CD8T_patient_stage_status.tsv"
  )
)


cat(
  "至少两个TCR时间点的患者数：",
  length(
    unique(eligible_patients)
  ),
  "\n"
)

cat(
  "三个TCR时间点齐全的患者数：",
  sum(
    patient_stage_status$
      complete_three_stages
  ),
  "\n"
)

# ==============================================================================
# 5. 循环分析每个CD8亚群
# ==============================================================================

analysis_log <- tibble(
  minor_celltype = cd8_clts,
  n_TCR_cells = NA_integer_,
  n_patients = NA_integer_,
  n_clones = NA_integer_,
  status = NA_character_
)

for (i in seq_along(cd8_clts)) {
  
  current_subtype <- cd8_clts[i]
  safe_subtype <- make_safe_name(current_subtype)
  
  message(
    "[",
    i,
    "/",
    length(cd8_clts),
    "] ",
    current_subtype
  )
  
  subtype_dir <- file.path(
    output_root,
    safe_subtype
  )
  
  dir.create(
    subtype_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  subtype_all <- cd8_tumor_all %>%
    filter(
      minor_celltype == current_subtype
    )
  
  subtype_tcr <- subtype_all %>%
    filter(!is.na(clone.id)) %>%
    mutate(
      clone_key = paste(
        patient_id_analysis,
        clone.id,
        sep = "___"
      )
    )
  
  analysis_log$n_TCR_cells[i] <- nrow(subtype_tcr)
  analysis_log$n_patients[i] <- n_distinct(
    subtype_tcr$patient_id_analysis
  )
  analysis_log$n_clones[i] <- n_distinct(
    subtype_tcr$clone_key
  )
  
  if (nrow(subtype_tcr) == 0) {
    analysis_log$status[i] <- "No TCR cells"
    next
  }
  
  result <- tryCatch(
    {
      
      clone_dynamics <- classify_response_clones(
        tcr_data = subtype_tcr,
        patient_stage_status =
          patient_stage_status
      )
  
      
      classified_cells <- subtype_tcr %>%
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
          subtype_dir,
          paste0(
            safe_subtype,
            "_clone_dynamics.tsv"
          )
        )
      )
      
      write_tsv(
        classified_cells,
        file.path(
          subtype_dir,
          paste0(
            safe_subtype,
            "_classified_cells.tsv"
          )
        )
      )
      
      # ------------------------------------------------------------------------
      # 患者水平比例
      # ------------------------------------------------------------------------
      
      patient_data <- calculate_patient_proportions(
        clone_dynamics,
        classified_cells
      )
      
      write_tsv(
        patient_data,
        file.path(
          subtype_dir,
          paste0(
            safe_subtype,
            "_patient_response_clone_and_cell_proportions.tsv"
          )
        )
      )
      
      plot_result <- plot_patient_proportions(
        patient_data = patient_data,
        title = current_subtype,
        output_pdf = file.path(
          subtype_dir,
          paste0(
            safe_subtype,
            "_R_vs_NR_patient_response_clone_and_cell_proportions.pdf"
          )
        ),
        statistics_file = file.path(
          subtype_dir,
          paste0(
            safe_subtype,
            "_R_vs_NR_patient_response_statistics.tsv"
          )
        )
      )
      # ------------------------------------------------------------------------
      # Response Clone rank-based clonal-space analysis
      #
      # Top 2
      # Top 3-5
      # Top 6-10
      # Top 11-20
      # >20
      # ------------------------------------------------------------------------
      
      rc_rank_result <-
        analyze_rc_clonal_space(
          
          classified_cells =
            classified_cells,
          
          subtype_dir =
            subtype_dir,
          
          safe_subtype =
            safe_subtype,
          
          current_subtype =
            current_subtype
        )
      
      
      if (!is.null(rc_rank_result)) {
        
        print(
          rc_rank_result$plot
        )
      }
      print(plot_result$plot)
      
      # ------------------------------------------------------------------------
      # Response Clone三个动态亚型
      # ------------------------------------------------------------------------
      
      # ------------------------------------------------------------------------
      # Response Clone三个动态亚型
      #
      # Quick / Delayed / Persistent
      # 必须要求 PRE + ON + POST 三阶段齐全
      # ------------------------------------------------------------------------
      
      three_stage_patients <-
        patient_stage_status %>%
        filter(
          complete_three_stages
        ) %>%
        pull(
          patient_id_analysis
        )
      
      
      response_clone_dynamics <-
        clone_dynamics %>%
        filter(
          is_response_clone,
          
          patient_id_analysis %in%
            three_stage_patients,
          
          clone_response_type %in%
            subtype_levels
        )
      
      
      response_clone_cells <-
        classified_cells %>%
        filter(
          is_response_clone,
          
          patient_id_analysis %in%
            three_stage_patients,
          
          clone_response_type %in%
            subtype_levels
        )
      
      if (nrow(response_clone_dynamics) > 0) {
        
        subtype_data <- make_proportion_data(
          response_clone_dynamics,
          response_clone_cells,
          subtype_levels
        )
        
        p_subtype <- plot_stacked_proportion(
          subtype_data,
          current_subtype
        )
        
        ggsave(
          file.path(
            subtype_dir,
            paste0(
              safe_subtype,
              "_Response_Clone_Subtype_Proportions.pdf"
            )
          ),
          p_subtype,
          width = 8,
          height = 6
        )
        
        write_tsv(
          subtype_data,
          file.path(
            subtype_dir,
            paste0(
              safe_subtype,
              "_Response_Clone_Subtype_Proportions.tsv"
            )
          )
        )
      }
      
      # ------------------------------------------------------------------------
      # 三个阶段比较的扩增克隆数
      # ------------------------------------------------------------------------
      
      stage_pairs <- list(
        c("pre", "on"),
        c("on", "post"),
        c("pre", "post")
      )
      
      for (stage_pair in stage_pairs) {
        
        p_expansion <- plot_patient_expansion(
          subtype_all,
          stage_pair[1],
          stage_pair[2]
        )
        
        if (!is.null(p_expansion)) {
          ggsave(
            file.path(
              subtype_dir,
              paste0(
                safe_subtype,
                "_Clonotype_expansion_",
                stage_pair[1],
                "_",
                stage_pair[2],
                ".pdf"
              )
            ),
            p_expansion,
            width = 8,
            height = 6
          )
        }
      }
      
      "Success"
    },
    
    error = function(e) {
      warning(
        current_subtype,
        ": ",
        conditionMessage(e)
      )
      
      paste0(
        "Failed: ",
        conditionMessage(e)
      )
    }
  )
  
  analysis_log$status[i] <- result
}

write_tsv(
  analysis_log,
  file.path(
    output_root,
    "CD8T_subtype_patient_level_analysis_log.tsv"
  )
)

print(analysis_log)

message(
  "CD8亚群患者水平分析完成。输出目录：",
  output_root
)

