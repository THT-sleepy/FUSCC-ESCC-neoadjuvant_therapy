#### 分析每个亚群的动态变化情况

##loading pkgs
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(scales)
library(stringr)

##loading data
df <- read.delim("input/gex_tcr_combined_1216.tsv")
cd8_clts <- c(
  'c07_CD8_Tem/Teff_TNFSF9',
  'c08_CD8_Tem/Teff_HSPA1B',
  'c09_CD8_Tem/Teff_GNLY',
  'c10_CD8_Teff_GZMK',
  'c11_CD8_Tex_CXCL13')

## wash data
in.data <- df %>%
  filter(anatomic_site=="tumor") %>%
  filter(!is.na(clone.id),minor_celltype %in% cd8_clts) %>%
  mutate(
    response_group = case_when(
      response_mpr == 1 ~ "R",      # 1 代表 R
      response_mpr == 0 ~ "NR",  # 2 代表 NR (注意这里改成你的实际定义)
      TRUE ~ NA_character_
    ),
    stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.", # 将 On 和 Post 合并
      TRUE ~ NA_character_
    )
  ) %>%
  # 3. 过滤掉无法定义的行
  filter(!is.na(response_group), !is.na(stage_group))

# --- 1. 全局设置 (颜色和主题) ---
my_colors <- c(
  "Post=0"    = "#0073C2FF",
  "Pre<=Post" = "#EFC000FF",
  "Pre>Post"  = "#868686FF",
  "Pre=0"     = "#CD534CFF"
)

# --- 2. 定义分析核心函数 ---
plot_clonal_dynamics <- function(current_ct, data_source) {
  
  message(paste("Processing:", current_ct))
  
  # A. 提取数据
  df_subset <- data_source %>% filter(minor_celltype == current_ct)
  
  # 如果该亚群总体细胞数太少（比如总共不到50个），统计也没意义，可以直接跳过
  # (这一步是可选的，如果你想看所有亚群，可以注释掉)
  if (nrow(df_subset) < 50) return(NULL)
  
  #### MPR point plot
  df_summarized <- df_subset %>%
    filter(minor_celltype %in% cd8_clts) %>%
    mutate(stage_group = case_when(
      treatment_stage == 
        "pre" ~ "Pre."
      ,
      treatment_stage %in% 
        c("on", "post") ~ "On./Post."
      ,
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    group_by(patient_number, stage_group) %>%
    summarise(total_cells_in_stage = n(), .groups = 
                "drop"
    )
  plot_data <- df_subset %>%
    # 仅分析 MPR 患者
    filter(response_mpr==1) %>%
    # 统一阶段分类
    mutate(stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    
    group_by(patient_number, stage_group, clone.id) %>%
    summarise(clone_size = n(), .groups = "drop") %>%
    
    ##去掉前后克隆细胞数均小于3者
    group_by(patient_number, clone.id) %>%
    filter(any(clone_size >= 3)) %>%
    ungroup() %>%
    
    
    # 3. 关联分母：将 df2 的总计数合并过来
    left_join(df_summarized, by = c("patient_number", "stage_group")) %>%
    
    # 4. 计算对数占比
    mutate(proportion_log10 = log10(clone_size / total_cells_in_stage)) %>%
    
    # 5. 转换为宽表格式
    select(patient_number, clone.id, stage_group, clone_size, proportion_log10) %>%
    pivot_wider(
      names_from = stage_group, 
      values_from = c(clone_size, proportion_log10),
      names_glue = "{stage_group}_{.value}"
    ) %>%
    
    # 6. 四分类逻辑判断
    mutate(category = case_when(
      is.na(`On./Post._proportion_log10`) & !is.na(`Pre._proportion_log10`) ~ "Post=0",
      !is.na(`On./Post._proportion_log10`) & is.na(`Pre._proportion_log10`) ~ "Pre=0",
      `Pre._proportion_log10` > `On./Post._proportion_log10`              ~ "Pre>Post",
      `Pre._proportion_log10` <= `On./Post._proportion_log10`             ~ "Pre<=Post",
      TRUE                                                                ~ "Unknown"
    ))
  plot_data <- plot_data %>%
    # 将 NA 替换为 -4
    mutate(
      `Pre._proportion_log10` = replace_na(`Pre._proportion_log10`, -4),
      `On./Post._proportion_log10` = replace_na(`On./Post._proportion_log10`, -4),
      `On./Post._clone_size` = replace_na(`On./Post._clone_size`,0),
      Pre._clone_size =replace_na(Pre._clone_size,0)
    )
  my_colors <- my_colors
  p1 <- ggplot(plot_data, aes(
    x = `Pre._proportion_log10`,        # 横轴：Pre 阶段的对数占比
    y = `On./Post._proportion_log10`,   # 纵轴：On/Post 阶段的对数占比
    size = `Pre._clone_size` + `On./Post._clone_size`, # 点的大小：克隆的总大小
    color = category                    # 点的颜色：分类
  )) +
    geom_point(alpha = 0.6) + # alpha 设置透明度，防止点重叠太多
    scale_x_continuous(limits = c(-4, max(plot_data$`Pre._proportion_log10`, na.rm = TRUE) + 0.5)) + # 调整 x 轴范围
    scale_y_continuous(limits = c(-4, max(plot_data$`On./Post._proportion_log10`, na.rm = TRUE) + 0.5)) + # 调整 y 轴范围
    
    # 添加对角线 y=x，方便判断克隆是否扩张或收缩
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    
    # 添加坐标轴和标题
    labs(
      title = paste(current_ct,"Clonal Dynamics in MPR Patients",sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.CD8+T))"),
      y = expression(Log[10] * "(Proportion(% On./Post CD8+T))"),
      size = "Clone Size", # 图例标题
      color = "Clone Category"  # 图例标题
    ) +
    theme_pubr() + # 简洁主题
    scale_color_manual(values = my_colors)+
    theme(
      plot.title = element_text(hjust = 0.5), # 标题居中
      legend.position = "none", # 图例位置
      title = element_text(size=12),
      axis.title = element_text(size = 12),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
    )
  
  #### MPR  barplot
  # 1. 聚合数据
  # 计算克隆维度的分布
  df_clone <- plot_data %>%
    group_by(category) %>%
    summarise(value = n()) %>%
    mutate(method = "Clone")
  
  # 计算细胞维度的分布 (加权 clone_size)
  df_cell <- plot_data %>%
    group_by(category) %>%
    summarise(value = sum(`On./Post._clone_size`+`Pre._clone_size`)) %>%
    mutate(method = "Cell")
  
  # 2. 合并并设置因子顺序 (确保 Clone 在左边)
  plot_df <- bind_rows(df_clone, df_cell) %>%
    mutate(method = factor(method, levels = c("Clone", "Cell"))) %>%
    mutate(category_ft=factor(category, levels = c("Post=0", "Pre>Post","Pre<=Post","Pre=0")))
  
  # 3. 绘图
  p2 <- ggplot(plot_df, aes(x = method, y = value, fill = category_ft)) +
    geom_bar(stat = "identity", position = "fill", width = 0.7) +
    # 设置 Y 轴为百分比格式
    scale_y_continuous(labels = percent_format()) +
    labs(x = NULL, y = "Percentage", fill = "Category") +
    theme_pubr() + # 简洁主题
    scale_fill_manual(values = my_colors)+
    theme(
      legend.position = "right", # 图例位置
      title = element_text(size=15),
      axis.title = element_text(size = 15),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
    )
  #### Non-MPR point plot
  df_summarized <- df_subset %>%
    filter(minor_celltype %in% cd8_clts) %>%
    mutate(stage_group = case_when(
      treatment_stage == 
        "pre" ~ "Pre."
      ,
      treatment_stage %in% 
        c("on", "post") ~ "On./Post."
      ,
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    group_by(patient_number, stage_group) %>%
    summarise(total_cells_in_stage = n(), .groups = 
                "drop"
    )
  plot_data <- df_subset %>%
    # 仅分析 Non-MPR 患者
    filter(response_mpr==0) %>%
    # 统一阶段分类
    mutate(stage_group = case_when(
      treatment_stage == "pre" ~ "Pre.",
      treatment_stage %in% c("on", "post") ~ "On./Post.",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_group)) %>%
    
    group_by(patient_number, stage_group, clone.id) %>%
    summarise(clone_size = n(), .groups = "drop") %>%
    
    ##去掉前后克隆细胞数均小于3者
    group_by(patient_number, clone.id) %>%
    filter(any(clone_size >= 3)) %>%
    ungroup() %>%
    
    
    # 3. 关联分母：将 df2 的总计数合并过来
    left_join(df_summarized, by = c("patient_number", "stage_group")) %>%
    
    # 4. 计算对数占比
    mutate(proportion_log10 = log10(clone_size / total_cells_in_stage)) %>%
    
    # 5. 转换为宽表格式
    select(patient_number, clone.id, stage_group, clone_size, proportion_log10) %>%
    pivot_wider(
      names_from = stage_group, 
      values_from = c(clone_size, proportion_log10),
      names_glue = "{stage_group}_{.value}"
    ) %>%
    
    # 6. 四分类逻辑判断
    mutate(category = case_when(
      is.na(`On./Post._proportion_log10`) & !is.na(`Pre._proportion_log10`) ~ "Post=0",
      !is.na(`On./Post._proportion_log10`) & is.na(`Pre._proportion_log10`) ~ "Pre=0",
      `Pre._proportion_log10` > `On./Post._proportion_log10`              ~ "Pre>Post",
      `Pre._proportion_log10` <= `On./Post._proportion_log10`             ~ "Pre<=Post",
      TRUE                                                                ~ "Unknown"
    ))
  plot_data <- plot_data %>%
    # 将 NA 替换为 -4
    mutate(
      `Pre._proportion_log10` = replace_na(`Pre._proportion_log10`, -4),
      `On./Post._proportion_log10` = replace_na(`On./Post._proportion_log10`, -4),
      `On./Post._clone_size` = replace_na(`On./Post._clone_size`,0),
      Pre._clone_size =replace_na(Pre._clone_size,0)
    )
  my_colors <- my_colors
  p3 <- ggplot(plot_data, aes(
    x = `Pre._proportion_log10`,        # 横轴：Pre 阶段的对数占比
    y = `On./Post._proportion_log10`,   # 纵轴：On/Post 阶段的对数占比
    size = `Pre._clone_size` + `On./Post._clone_size`, # 点的大小：克隆的总大小
    color = category                    # 点的颜色：分类
  )) +
    geom_point(alpha = 0.6) + # alpha 设置透明度，防止点重叠太多
    scale_x_continuous(limits = c(-4, max(plot_data$`Pre._proportion_log10`, na.rm = TRUE) + 0.5)) + # 调整 x 轴范围
    scale_y_continuous(limits = c(-4, max(plot_data$`On./Post._proportion_log10`, na.rm = TRUE) + 0.5)) + # 调整 y 轴范围
    
    # 添加对角线 y=x，方便判断克隆是否扩张或收缩
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    
    # 添加坐标轴和标题
    labs(
      title = paste(current_ct,"Clonal Dynamics in Non-MPR Patients",sep="\n"),
      x = expression(Log[10] * "(Proportion(% Pre.CD8+T))"),
      y = expression(Log[10] * "(Proportion(% On./Post CD8+T))"),
      size = "Clone Size", # 图例标题
      color = "Clone Category"  # 图例标题
    ) +
    theme_pubr() + # 简洁主题
    scale_color_manual(values = my_colors)+
    theme(
      plot.title = element_text(hjust = 0.5), # 标题居中
      legend.position = "none", # 图例位置
      title = element_text(size=12),
      axis.title = element_text(size = 12),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
    )
  
  #### Non-MPR  barplot
  # 1. 聚合数据
  # 计算克隆维度的分布
  df_clone <- plot_data %>%
    group_by(category) %>%
    summarise(value = n()) %>%
    mutate(method = "Clone")
  
  # 计算细胞维度的分布 (加权 clone_size)
  df_cell <- plot_data %>%
    group_by(category) %>%
    summarise(value = sum(`On./Post._clone_size`+`Pre._clone_size`)) %>%
    mutate(method = "Cell")
  
  # 2. 合并并设置因子顺序 (确保 Clone 在左边)
  plot_df <- bind_rows(df_clone, df_cell) %>%
    mutate(method = factor(method, levels = c("Clone", "Cell"))) %>%
    mutate(category_ft=factor(category, levels = c("Post=0", "Pre>Post","Pre<=Post","Pre=0")))
  
  # 3. 绘图
  p4 <- ggplot(plot_df, aes(x = method, y = value, fill = category_ft)) +
    geom_bar(stat = "identity", position = "fill", width = 0.7) +
    # 设置 Y 轴为百分比格式
    scale_y_continuous(labels = percent_format()) +
    labs(x = NULL, y = "Percentage", fill = "Category") +
    theme_pubr() + # 简洁主题
    scale_fill_manual(values = my_colors)+
    theme(
      legend.position = "right", # 图例位置
      title = element_text(size=15),
      axis.title = element_text(size = 15),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
    )
  final_design <- p1 + p2 + p3 + p4 + plot_layout(ncol=2,guides = "collect")
}

# --- 3. 执行循环并输出 PDF ---
# 打开 PDF 设备
pdf("output/Clonal_Dynamics_Report.pdf", width = 12, height = 10)


for (ct in cd8_clts) {
  # 容错处理：防止某个细胞类型报错中断整个循环
  tryCatch({
    p <- plot_clonal_dynamics(ct, in.data)
    if (!is.null(p)) print(p)
  }, error = function(e) {
    message(paste("Error plotting", ct, ":", e$message))
  })
}

dev.off()
message("PDF 文件已生成！")


