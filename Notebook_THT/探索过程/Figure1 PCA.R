setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")

library(dplyr)
library(ggplot2)
library(ggpubr)
library(tidyr)
library(tibble)
library(ggsci)

my_auto_jto_style <- list(
  # A. 基础主题
  theme_pubr(),
  
  # B. 细节修饰 (保持不变)
  theme(
    axis.text.x      = element_text(size = 15),
    axis.text.y      = element_text(size = 15),
    axis.title       = element_text(size = 15),
    axis.line        = element_line(size = 0.5),
    plot.title       = element_text(hjust = 0.5, size = 20),
    legend.key.size  = unit(1.4, 'line'),
    legend.text      = element_text(size = 13),
    legend.title     = element_text(size = 15),
    plot.margin      = margin(t = 30, l = 10, r = 10, b = 10)
  ),
  
  # C. 【关键】使用 ggsci 自动配色
  # jco 调色盘顺序：蓝色(#0073C2) -> 金色(#EFC000) -> 灰色 -> 红色...
  scale_fill_jco(),
  scale_color_jco()
)
save(my_auto_jto_style,file="RData/jto_style.rda")

###################1 绘制T细胞的pseudo-bulk PC图(CD8T长得是一样的)##############
data <- read.csv("tmp/pca_all_t_with_response.csv")

### response
filename="plots/Tcell_PCA_Response.pdf"
pdf(file = filename,width = 6,height = 6,onefile = F)
# 确保 response 是因子 (CR 在前，NCR 在后)
data$Response <- factor(data$response, levels = c("MPR", "Non-MPR","Unknown"))
# 绘图
p <- ggplot(data, aes(x = PC1, y = PC2, fill = Response)) +
  
  # 2. 画点
  geom_point(size = 4, shape=21,color="black") +
  
  # 4. 配色 
  #scale_fill_manual(values = c("MPR" = "#0073C2FF", "Non-MPR" = "#EFC000FF")) +
  my_auto_jto_style+

  
  # 6. 标题和轴标签
  labs(
    title = "Transcriptional Programs (T Cells)",
    x = "PC1", 
    y = "PC2",
    color = "Response"
  )
print(p)
dev.off()
### tissue
data$Tissue <- ifelse(data$sample_group=="pbmc_op","blood","tumor")
filename="plots/Tcell_PCA_Tissue.pdf"
pdf(file = filename,width = 6,height = 6,onefile = F)
# 绘图
p <- ggplot(data, aes(x = PC1, y = PC2, fill = Tissue)) +
  
  # 2. 画点
  geom_point(size = 4,shape=21,color="black") +
  my_auto_jto_style+
  
  # 6. 标题和轴标签
  labs(
    title = "Transcriptional Programs (T Cells)",
    x = "PC1", 
    y = "PC2",
    color = "Tissue"
  )
print(p)
dev.off()

### 治疗时间(肿瘤和血液)
data$Tissue <- ifelse(data$sample_group=="pbmc_op","blood","tumor")
data1 <- data[data$Tissue=="tumor",]
data1 <- data1 %>%
  mutate(Stage = case_when(
    grepl("preC1", sample_id) ~ "pre",
    grepl("preC2", sample_id) ~ "on",
    grepl("op",    sample_id) ~ "post",
    TRUE ~ NA_character_ # 其他情况设为 NA
  ))
data1$Stage <- factor(data1$Stage, levels = c("pre", "on","post"))
filename="plots/Tcell_PCA_Stage_intumor.pdf"
pdf(file = filename,width = 6,height = 6,onefile = F)
# 绘图
p <- ggplot(data1, aes(x = PC1, y = PC2, fill = Stage)) +
  
  # 2. 画点
  geom_point(size = 4, shape=21,color="black") +
  my_auto_jto_style
  
  # 6. 标题和轴标签
  labs(
    title = "Transcriptional Programs (T Cells)",
    x = "PC1", 
    y = "PC2",
    color = "Stage"
  )
print(p)
dev.off()

##########################2 绘制类似胸科Cancer Cell的动态变化PC图################
df <- read.delim("input/df_1216.tsv")

# 2-1 所有细胞亚群
# 1. 初步过滤：只看肿瘤部位 & 只看 pre/post 时间点
subset_df <- df %>%
  filter(anatomic_site == "tumor") %>%
  filter(treatment_stage %in% c("pre","post")) 

# 2. 核心逻辑：找出“配对”的病人
# 逻辑：按病人分组 -> 检查该病人的 Stage 是否同时包含 Pre 和 post
paired_patients <- subset_df %>%
  group_by(patient_id) %>%
  summarise(
    has_pre = "pre" %in% treatment_stage,
    has_post = "post" %in% treatment_stage
  ) %>%
  filter(has_pre & has_post) %>%
  pull(patient_id)

# 3. 最终提取数据
cleaned_data <- subset_df %>%
  filter(patient_id %in% paired_patients)

# ===================================================
# 1. 设置列名 (请根据你的实际数据修改这里！！！)
# ===================================================
data <- cleaned_data  # 你的数据框名字
patient_col   <- "patient_id"      # 病人ID列
timepoint_col <- "treatment_stage"           # 时间点列 (例如你刚刚生成的 'Pre', 'post')
celltype_col  <- "minor_celltype"  # 细胞类型列
response_col  <- "response_mpr"        # 治疗反应列 (MPR/Non-MPR)

# 定义哪两个时间点做比较 (分母 vs 分子)
t_pre  <- "pre"
t_post <- "post" # 注意大小写要和数据里一致

# ===================================================
# 2. 计算比例 (Proportion)
# ===================================================
# 统计每个样本(Patient + Time)中各细胞类型的数量
counts_df <- data %>%
  group_by(!!sym(patient_col), !!sym(timepoint_col), !!sym(celltype_col)) %>%
  summarise(n = n(), .groups = "drop")

# 补全缺失值 (非常重要：如果某样本没有某种细胞，必须填0，否则比例计算会错)
counts_complete <- counts_df %>%
  complete(
    nesting(!!sym(patient_col), !!sym(timepoint_col)),
    !!sym(celltype_col),
    fill = list(n = 0)
  )

# 计算比例
prop_df <- counts_complete %>%
  group_by(!!sym(patient_col), !!sym(timepoint_col)) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

print("比例计算完成，预览：")
head(prop_df)

# ===================================================
# 3. 计算相对变化 (Ratio = Post / Pre)
# ===================================================
# 转换为宽数据：一行一个病人，列是时间点
ratio_df <- prop_df %>%
  dplyr::select(-n) %>%
  pivot_wider(names_from = all_of(timepoint_col), values_from = freq) %>%
  # 过滤掉没有配对样本(即缺Pre或缺Post)的病人
  filter(!is.na(!!sym(t_pre)) & !is.na(!!sym(t_post)))

# 添加极小值(pseudocount)防止除以0
epsilon <- 1e-4

# 计算 Ratio
ratio_df$ratio <- (ratio_df[[t_post]] + epsilon) / (ratio_df[[t_pre]] + epsilon)

# 再次转换为宽数据矩阵用于 PCA：行=病人，列=细胞类型，值=Ratio
pca_input_long <- ratio_df %>%
  dplyr::select(!!sym(patient_col), !!sym(celltype_col), ratio)

pca_matrix_raw <- pca_input_long %>%
  pivot_wider(names_from = all_of(celltype_col), values_from = ratio) %>%
  column_to_rownames(var = patient_col)

# ===================================================
# 4. CLR 转换 (Centered Log-Ratio)
# ===================================================
# 定义 CLR 函数: log(x) - mean(log(x))
clr <- function(x) {
  log_x <- log(x)
  return(log_x - mean(log_x))
}

# 对每一行(每个病人)的所有细胞类型变化率做 CLR
# 这一步是为了消除成分数据的总和约束带来的统计假象
pca_matrix_clr <- t(apply(pca_matrix_raw, 1, clr))

print("CLR 矩阵准备就绪，可以进行 PCA 了。")

# ===================================================
# 5. 运行 PCA
# ===================================================
pca_res <- prcomp(pca_matrix_clr, center = TRUE, scale. = FALSE)

# 提取坐标
pca_data <- as.data.frame(pca_res$x)
pca_data$patient_id <- rownames(pca_data)

# 计算方差解释度
pc1_var <- round(summary(pca_res)$importance[2, 1] * 100, 1)
pc2_var <- round(summary(pca_res)$importance[2, 2] * 100, 1)

# ===================================================
# 6. 整合临床信息并绘图
# ===================================================
# 我们需要把 response 信息加回来
# 从原始数据中提取每个病人的 response (去重)
meta_info <- data %>%
  dplyr::select(!!sym(patient_col), !!sym(response_col)) %>%
  distinct()

pca_data$patient_id <- as.integer(pca_data$patient_id)
# 合并
plot_data <- left_join(pca_data, meta_info, by = c("patient_id" = patient_col))

plot_data$response_mpr <- ifelse(plot_data$response_mpr==0,"Non-MPR","MPR")
# 绘图
filename="plots/ALLcell_changePCA_Response.pdf"
pdf(file = filename,width = 6,height = 6,onefile = F)

p <- ggplot(plot_data, aes(x = PC1, y = PC2, color = !!sym(response_col), fill = !!sym(response_col))) +
  #stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.95, show.legend = FALSE) +
  # 画点
  geom_point(size = 5, shape = 21, color = "black") + # 黑边圆点
  theme_pubr() +
  labs(
    title = "Dynamics changes in the\n proportion of all cell clusters",
    x = "PC1",
    y = "PC2",
    fill = "Response"
  ) +my_auto_jto_style
print(p)
dev.off()

#2-2 免疫细胞亚群

# 1. 初步过滤：只看肿瘤部位 & 只看 pre/post 时间点
subset_df <- df %>%
  filter(anatomic_site == "tumor") %>%
  filter(treatment_stage %in% c("pre","post")) %>%
  filter(major_celltype %in% c("B cell","Myeloid cell","T&ILC cell"))

# 2. 核心逻辑：找出“配对”的病人
# 逻辑：按病人分组 -> 检查该病人的 Stage 是否同时包含 Pre 和 post
paired_patients <- subset_df %>%
  group_by(patient_id) %>%
  summarise(
    has_pre = "pre" %in% treatment_stage,
    has_post = "post" %in% treatment_stage
  ) %>%
  filter(has_pre & has_post) %>%
  pull(patient_id)

# 3. 最终提取数据
cleaned_data <- subset_df %>%
  filter(patient_id %in% paired_patients)

# ===================================================
# 1. 设置列名 (请根据你的实际数据修改这里！！！)
# ===================================================
data <- cleaned_data  # 你的数据框名字
patient_col   <- "patient_id"      # 病人ID列
timepoint_col <- "treatment_stage"           # 时间点列 (例如你刚刚生成的 'Pre', 'post')
celltype_col  <- "minor_celltype"  # 细胞类型列
response_col  <- "response_mpr"        # 治疗反应列 (MPR/Non-MPR)

# 定义哪两个时间点做比较 (分母 vs 分子)
t_pre  <- "pre"
t_post <- "post" # 注意大小写要和数据里一致

# ===================================================
# 2. 计算比例 (Proportion)
# ===================================================
# 统计每个样本(Patient + Time)中各细胞类型的数量
counts_df <- data %>%
  group_by(!!sym(patient_col), !!sym(timepoint_col), !!sym(celltype_col)) %>%
  summarise(n = n(), .groups = "drop")

# 补全缺失值 (非常重要：如果某样本没有某种细胞，必须填0，否则比例计算会错)
counts_complete <- counts_df %>%
  complete(
    nesting(!!sym(patient_col), !!sym(timepoint_col)),
    !!sym(celltype_col),
    fill = list(n = 0)
  )

# 计算比例
prop_df <- counts_complete %>%
  group_by(!!sym(patient_col), !!sym(timepoint_col)) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

print("比例计算完成，预览：")
head(prop_df)

# ===================================================
# 3. 计算相对变化 (Ratio = Post / Pre)
# ===================================================
# 转换为宽数据：一行一个病人，列是时间点
ratio_df <- prop_df %>%
  dplyr::select(-n) %>%
  pivot_wider(names_from = all_of(timepoint_col), values_from = freq) %>%
  # 过滤掉没有配对样本(即缺Pre或缺Post)的病人
  filter(!is.na(!!sym(t_pre)) & !is.na(!!sym(t_post)))

# 添加极小值(pseudocount)防止除以0
epsilon <- 1e-4

# 计算 Ratio
ratio_df$ratio <- (ratio_df[[t_post]] + epsilon) / (ratio_df[[t_pre]] + epsilon)

# 再次转换为宽数据矩阵用于 PCA：行=病人，列=细胞类型，值=Ratio
pca_input_long <- ratio_df %>%
  dplyr::select(!!sym(patient_col), !!sym(celltype_col), ratio)

pca_matrix_raw <- pca_input_long %>%
  pivot_wider(names_from = all_of(celltype_col), values_from = ratio) %>%
  column_to_rownames(var = patient_col)

# ===================================================
# 4. CLR 转换 (Centered Log-Ratio)
# ===================================================
# 定义 CLR 函数: log(x) - mean(log(x))
clr <- function(x) {
  log_x <- log(x)
  return(log_x - mean(log_x))
}

# 对每一行(每个病人)的所有细胞类型变化率做 CLR
# 这一步是为了消除成分数据的总和约束带来的统计假象
pca_matrix_clr <- t(apply(pca_matrix_raw, 1, clr))

print("CLR 矩阵准备就绪，可以进行 PCA 了。")

# ===================================================
# 5. 运行 PCA
# ===================================================
pca_res <- prcomp(pca_matrix_clr, center = TRUE, scale. = FALSE)

# 提取坐标
pca_data <- as.data.frame(pca_res$x)
pca_data$patient_id <- rownames(pca_data)

# 计算方差解释度
pc1_var <- round(summary(pca_res)$importance[2, 1] * 100, 1)
pc2_var <- round(summary(pca_res)$importance[2, 2] * 100, 1)

# ===================================================
# 6. 整合临床信息并绘图
# ===================================================
# 我们需要把 response 信息加回来
# 从原始数据中提取每个病人的 response (去重)
meta_info <- data %>%
  dplyr::select(!!sym(patient_col), !!sym(response_col)) %>%
  distinct()

pca_data$patient_id <- as.integer(pca_data$patient_id)
# 合并
plot_data <- left_join(pca_data, meta_info, by = c("patient_id" = patient_col))

plot_data$response_mpr <- ifelse(plot_data$response_mpr==0,"Non-MPR","MPR")
# 绘图
filename="plots/IMMUNEcell_changePCA_Response.pdf"
pdf(file = filename,width = 6,height = 6,onefile = F)

p <- ggplot(plot_data, aes(x = PC1, y = PC2, color = !!sym(response_col), fill = !!sym(response_col))) +
  #stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.95, show.legend = FALSE) +
  # 画点
  geom_point(size = 5, shape = 21, color = "black") + # 黑边圆点
  theme_pubr() +
  labs(
    title = "Dynamics changes in the\n proportion of immune cell clusters",
    x = "PC1",
    y = "PC2",
    fill = "Response"
  ) +my_auto_jto_style
print(p)
dev.off()
























