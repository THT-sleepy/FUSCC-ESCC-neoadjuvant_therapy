# tumorTtr-like细胞亚群的相关分析       (What)

* Dec 18, 2025                                 (When)
* liyi /data1/liyi/zhaoyue/FUSCC-ESCC-neoadjuvant_thrapy           (Where)
* 看一下Ttr-like细胞具体包含哪些亚群 (Why)


### 导入模块
```python
import scanpy as sc
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt

sc.settings.set_figure_params(
    dpi=300,
    facecolor="white",
    frameon=False
)
sc.settings.figdir = "plots"

adata = sc.read("RData/1128_final_escc120.h5ad")
```


#### 将clone_id以及是否是Ttr细胞的信息整理进来
```
### 整合clone.id
df_clone_id = pd.read_csv("input/clone_id_1216.csv", sep=",")
clone_map = dict(zip(df_clone_id["cell_id"], df_clone_id["clone.id"]))
adata.obs["clone_id"] = adata.obs.index.map(clone_map)

### 整合Ttr
df_Ttr = pd.read_csv("input/tumorTtr_cellids.csv", sep=",")
ttr_map = dict(zip(df_Ttr["cell_id"], df_Ttr["Ttr"]))
adata.obs["Ttr"] = adata.obs.index.map(ttr_map)
```
#### 对Ttr细胞再做聚类和注释
```
# 1. 取出所有 Ttr 细胞（不再剔除细胞数小于10的样本）
adata_sub = adata[adata.obs["Ttr"]==True].copy()

# 【核心修改】：创建影子批次列用于 Feature Selection
# 统计各样本细胞数
sample_counts = adata_sub.obs['sample'].value_counts()
# 将细胞数少于10个的样本名标记为 "Small_Batch"
small_samples = sample_counts[sample_counts < 10].index
adata_sub.obs['hvgs_batch'] = adata_sub.obs['sample'].astype(str)
adata_sub.obs.loc[adata_sub.obs['hvgs_batch'].isin(small_samples), 'hvgs_batch'] = 'Small_Batch'

# 2. 重新normalize和feature selection
adata_sub.X = adata_sub.layers["soupX_counts"].copy()
scales_counts = sc.pp.normalize_total(adata_sub, target_sum=None, inplace=False)
adata_sub.layers["log1p_norm"] = sc.pp.log1p(scales_counts["X"])

# 使用 hvgs_batch 进行高变基因筛选，保证每个 batch 都有足够细胞
sc.pp.highly_variable_genes(
    adata_sub,
    layer="log1p_norm",
    batch_key="hvgs_batch",  # 关键点：这里用处理过的 batch
    n_top_genes=2000
)

adata_sub.X = adata_sub.layers["log1p_norm"].copy()

# 2.5 regressout mt ribo
sc.pp.regress_out(adata_sub, ['pct_counts_mt', 'pct_counts_ribo'])

# 3. PCA降维
sc.pp.pca(adata_sub, svd_solver="arpack", use_highly_variable=True)

# 4. 循环运行
for min_dist in [0.2, 0.4]:
    adata_md = adata_sub.copy()

    # 【重要】：BBKNN 校正依然使用原始的 "sample"
    # BBKNN 对小样本非常友好，因为它本质是近邻搜索，不会像 HVG 筛选那样报错
    sc.external.pp.bbknn(adata_md, batch_key="sample", n_pcs=30)
    sc.tl.umap(adata_md, min_dist=min_dist, random_state=4)

    # 多分辨率Leiden聚类
    sc.tl.leiden(adata_md, key_added="leiden_res0_6", resolution=0.6)
    sc.tl.leiden(adata_md, key_added="leiden_res0_8", resolution=0.8)
    sc.tl.leiden(adata_md, key_added="leiden_res1", resolution=1.0)

    # 保存UMAP聚类图
    plot_name = f"tTtr_umapmd{min_dist}_cluster" # 去掉.png，sc.pl.umap会自动加
    sc.pl.umap(
        adata_md,
        color=["leiden_res0_6", "leiden_res0_8", "leiden_res1", "sample"],
        legend_loc="on data",
        save=f"_{plot_name}.png",
        show=False
    )

    # 保存AnnData对象
    output_fpath = f"RData/tTtr__umapmd{min_dist}.h5ad"
    # 转换类型避免写入报错
    adata_md.obs["Ttr"] = adata_md.obs["Ttr"].astype(str)
    adata_md.write(output_fpath)

```
### 先要确定用res0.6还是1
<img src="..\figures\umap_tTtr_umapmd0.4_cluster.png"><br>
### 可以先看一下耗竭,CXCL13的表达
```python
adata=sc.read("RData/tTtr__umapmd0.4.h5ad")
### umap
markers = ["HAVCR2","ENTPD1","LAYN","LAG3","CXCL13"]
sc.pl.umap(adata,color=markers,vmin=0,vmax="p99",sort_order=False,cmap="Blues",save="testTtr_exhaustion.png")
###score
exhaustion_geneset=["HAVCR2","ENTPD1","LAYN","LAG3"]
sc.tl.score_genes(
    adata,
    gene_list=exhaustion_geneset,
    score_name='exhaustion_score',
    )
color_map = {
    '0': '#F2D7D0',
    '1': '#E8A7BA',
    '2': '#8A7FA0',
    '3': '#F4EFA9',
    '4': '#E77772',
    '5': '#4D4199',
}
# 1.2 自定义X轴短标签（与分组一一对应）
custom_xticks = ['c0', 'c1', 'c2', 'c3', 'c4', 'c5']
# 1.3 提取分组顺序（确保颜色/标签顺序一致）
group_order = list(color_map.keys())

# ===================== 2. 绘制小提琴图（核心：移除散点） =====================
ax = sc.pl.violin(
    adata,
    keys="exhaustion_score",
    groupby="leiden_res0_6",
    jitter=False,        # 关闭散点抖动（基础）
    stripplot=False,     # 核心：完全移除小提琴上的散点
    log=False,
    cut=0,
    rotation=90,         # 先设90度，后续自定义标签时覆盖
    ylabel="Exhaustion score",
    show=False,
    order=group_order,   # 强制分组顺序与颜色/标签匹配
    palette=color_map,   # 应用自定义填充色
    linewidth=0.5,         # 隐藏小提琴边框
    inner='box',          # 移除内部箱线（可选，如需保留设为'box'）
)

# ===================== 3. 样式调整 =====================
# 3.1 移除Y轴网格线 + 确保小提琴无边框
ax.yaxis.grid(False)  # 移除Y轴网格
for pc in ax.collections:
    pc.set_edgecolor('none')  # 移除填充区边框
    pc.set_linewidth(0)

# 3.2 自定义X轴标签（替换为c07-c13）+ 匹配填充色
# 获取原X轴位置（与分组一一对应）
x_pos = range(len(custom_xticks))
# 设置新标签
ax.set_xticks(x_pos)
ax.set_xticklabels(
    custom_xticks,  # 替换为短标签
    fontsize=12,
    rotation=90,    # 旋转45度更易读
    ha='right',     # 右对齐避免截断
    fontweight='bold'
)

# 3.3 逐个设置X轴标签颜色（与对应小提琴填充色一致）
for i, (tick_label, color) in enumerate(zip(ax.get_xticklabels(), color_map.values())):
    tick_label.set_color(color)  # 标签颜色=对应分组的填充色

# 3.4 Y轴样式（保留原有设置）
ax.set_yticklabels(
    ax.get_yticklabels(),
    fontsize=8,
    fontweight='bold'
)
ax.set_ylabel('Exhaustion score', fontsize=14)

# ===================== 4. 布局与保存/显示 =====================
plt.tight_layout()
plt.savefig("plots/test_tTtr_violin_exhaustion_score.png", dpi=300, bbox_inches='tight')
plt.show()
```
<img src="..\figures\umapTtr_exhaustion.png">
<img src="..\figures\tTtr_violin_exhaustion_score.png">
从UMAP和打分都看不到耗竭的差异

###看一下DEG能不能发现问题
```
sc.tl.rank_genes_groups(
 adata, groupby="leiden_res0_6", method="wilcoxon", key_added="dea_leiden_res0_6"
)
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False,key="dea_leiden_res0_6",save="dea_Ttrres0_6_regressmtribo.png")
sc.tl.filter_rank_genes_groups(
  adata,
  min_in_group_fraction=0.2,
  max_out_group_fraction=0.2,
  key="dea_leiden_res0_6",
  key_added="dea_leiden_res0_6_filtered",
 )
sc.pl.rank_genes_groups_dotplot(
  adata,
  groupby="leiden_res0_6",
  standard_scale="var",
  n_genes=10,
  key="dea_leiden_res0_6_filtered",
  save="regressmtribo_res0_6_Ttr_top10gene.png"
)
```
<img src="..\figures\rank_genes_groups_leiden_res0_6dea_Ttrres0_6_regressmtribo.png">

有一些LINC-RNA,mt,ribo,应激相关基因对结果有影响。参考Caushi et al.2021 Nature的做法可以把这些基因都去掉再重新
聚类试一下
LINCRNA包括MALAT1,LINC开头的所有基因
ENSG开头的所有基因
MT开头的所有基因
以RPS/RPL开头的所有基因
HSP开头的所有基因+FOS,FOSB,ATF3,JUN,JUNB
```python
specific_genes = ['MALAT1', 'FOS', 'FOSB', 'ATF3', 'JUN', 'JUNB']
prefix_pattern = "^(LINC|ENSG|MT|RPS|RPL|HSP)"
mask_specific = adata.var_names.isin(specific_genes)
mask_prefix = adata.var_names.str.contains(prefix_pattern, regex=True)
genes_to_remove = mask_specific | mask_prefix
adata = adata[:, ~genes_to_remove].copy()
```
<img src="..\figures\test_umap_tTtr_umapmd0.4_cluster.png">
<img src="..\figures\umaptestTtr_exhaustion.png">
<img src="..\figures\test_tTtr_violin_exhaustion_score.png">

```
markers = ["HAVCR2","ENTPD1","LAYN","LAG3","CXCL13","PDCD1","TIGIT","CTLA4"]
sc.pl.dotplot(
    adata,
    groupby="leiden_res0_6",
    var_names=markers,
    standard_scale="var",
    save="Ttr_Exhaustion_markers.png"
)
sc.pl.umap(adata,color=markers,vmin=0,vmax="p99",sort_order=False,cmap="Reds",save="Ttr_exhaustion.png")
```
<img src="..\figures\dotplot_testTtr_Exhaustion_markers.png">
第3群应该是tTex,其它群比较像Texp


```
adata.obs['Ttr_cluster'] = "Ttr_c" + adata.obs['leiden_res0_6'].astype(str)
adata.obs['Ttr_UMAP1'] = adata.obsm['X_umap'][:, 0]
adata.obs['Ttr_UMAP2'] = adata.obsm['X_umap'][:, 1]
columns_to_export = ['Ttr_cluster', 'Ttr_UMAP1', 'Ttr_UMAP2']
output_filename = "output/Ttr_cluster_ids.csv"
adata.obs[columns_to_export].to_csv(output_filename, index=True, index_label="cell_id")
```

### 绘制umap
```python
adata=sc.read("RData/tTtr__umapmd0.4.h5ad")
palette = {
'c07_CD8_Tem/Teff_TNFSF9':'#F2D7D0',
'c08_CD8_Tem/Teff_HSPA1B':'#E8A7BA',
'c09_CD8_Tem/Teff_GNLY':'#8A7FA0',
'c10_CD8_Tem/Teff_GZMK':'#F4EFA9',
'c11_CD8_Tex_CXCL13':'#E77772',
}

sc.pl.umap(adata,color="minor_celltype",title="In tumor c07-11 cells \n with TCR determined \n(n=28163)",palette=palette,save="c7_11_tumor_withtcr.png")
adata.obs.loc[adata.obs['celltype_merged'].isin(cells_to_merge), 'celltype_merged'] = 'c7-10_Tem/Teff'
# 将新列转为 category 类型 (优化绘图)
adata.obs['celltype_merged'] = adata.obs['celltype_merged'].astype('category')

# 4. 定义新调色板 (对应新标签)
new_palette = {
    'c7-10_Tem/Teff': '#8A7FA0',    # 合并后的组使用原 c09 的紫色
    'c11_CD8_Tex_CXCL13': '#E77772' # c11 保持原样
}
# 5. 绘图 (注意 color 参数改为新属性名)
with plt.rc_context({'axes.titlesize': 14, 'axes.titleweight': 'bold'}):
    sc.pl.umap(
        adata,
        color="celltype_merged",
        title="In tumor c07-11 cells \n with TCR determined \n(n=28163)",
        palette=new_palette,
        legend_fontsize=12,  # <--- 直接在这里减小图例字体 (默认通常是 10 或 12)
        save="c7_11_tumor_withtcr.pdf"
    )
sc.pl.umap(
        adata,
        color="celltype_merged",
        title="In tumor c07-11 cells \n with TCR determined \n(n=28163)",
        palette=new_palette,
        save="c7_11_tumor_withtcr.pdf"
)
#### 三分类然后UMAP
def get_classification(row):
    if 'Tex' in str(row['minor_celltype']):
        return 'tTex'
    elif row['Ttr'] == 'True':
        return 'Tpex'
    else:
        return 'Tby'
adata.obs['classification'] = adata.obs.apply(get_classification, axis=1)
adata.obs['classification'] = adata.obs['classification'].astype('category')
print(adata.obs['classification'].value_counts())

categories = ['tTex', 'Tpex', 'Tby']
for cat in categories:
    adata.obs[cat] = adata.obs['classification'] == cat
pallete={'True':"#893941",
'False':"grey"}
sc.pl.umap(
        adata,
        color="tTex",
        title="tTex \n(n=5962)",
        palette=pallete,
        save="tTex_withtcr.pdf"
)
pallete={'True':"#BC73A3",
'False':"grey"}
sc.pl.umap(
        adata,
        color="Tpex",
        title="Tpex \n(n=5953)",
        palette=pallete,
        save="Tpex_withtcr.pdf"
)
pallete={'True':"#6A85AC",
'False':"grey"}
sc.pl.umap(
        adata,
        color="Tby",
        title="Tby \n(n=16248)",
        palette=pallete,
        save="Tby_withtcr.pdf"
)


```

### 看下三分类的耗竭评分和CXCL13评分
```python
###score
exhaustion_geneset=["HAVCR2","ENTPD1","LAYN","LAG3"]
sc.tl.score_genes(
    adata,
    gene_list=exhaustion_geneset,
    score_name='exhaustion_score',
    )
color_map = {
    'tTex': '#F2D7D0',
    'Tpex': '#E8A7BA',
    'Tby': '#8A7FA0',
}
# 1.2 自定义X轴短标签（与分组一一对应）
custom_xticks = ['tTex', 'Tpex', 'Tby']
# 1.3 提取分组顺序（确保颜色/标签顺序一致）
group_order = list(color_map.keys())

# ===================== 2. 绘制小提琴图（核心：移除散点） =====================
ax = sc.pl.violin(
    adata,
    keys="exhaustion_score",
    groupby="classification",
    jitter=False,        # 关闭散点抖动（基础）
    stripplot=False,     # 核心：完全移除小提琴上的散点
    log=False,
    cut=0,
    rotation=90,         # 先设90度，后续自定义标签时覆盖
    ylabel="Exhaustion score",
    show=False,
    order=group_order,   # 强制分组顺序与颜色/标签匹配
    palette=color_map,   # 应用自定义填充色
    linewidth=0.5,         # 隐藏小提琴边框
    inner='box',          # 移除内部箱线（可选，如需保留设为'box'）
)

# ===================== 3. 样式调整 =====================
# 3.1 移除Y轴网格线 + 确保小提琴无边框
ax.yaxis.grid(False)  # 移除Y轴网格
for pc in ax.collections:
    pc.set_edgecolor('none')  # 移除填充区边框
    pc.set_linewidth(0)

# 3.2 自定义X轴标签（替换为c07-c13）+ 匹配填充色
# 获取原X轴位置（与分组一一对应）
x_pos = range(len(custom_xticks))
# 设置新标签
ax.set_xticks(x_pos)
ax.set_xticklabels(
    custom_xticks,  # 替换为短标签
    fontsize=12,
    rotation=90,    # 旋转45度更易读
    ha='right',     # 右对齐避免截断
    fontweight='bold'
)

# 3.3 逐个设置X轴标签颜色（与对应小提琴填充色一致）
for i, (tick_label, color) in enumerate(zip(ax.get_xticklabels(), color_map.values())):
    tick_label.set_color(color)  # 标签颜色=对应分组的填充色

# 3.4 Y轴样式（保留原有设置）
ax.set_yticklabels(
    ax.get_yticklabels(),
    fontsize=8,
    fontweight='bold'
)
ax.set_ylabel('Exhaustion score', fontsize=14)

# ===================== 4. 布局与保存/显示 =====================
plt.tight_layout()
plt.savefig("plots/dongchen_tTtr_violin_exhaustion_score.png", dpi=300, bbox_inches='tight')
plt.show()

sc.pl.violin(
    adata,
    keys=['CXCL13'],              # 要查看的基因
    groupby='classification',     # 分组依据
    jitter=0,                   # 控制数据点的抖动散布程度 (0为不显示点)
    rotation=0,
    inner='box',                  # x轴标签旋转角度 (分类少时设为0即可)
    save='_CXCL13_by_class.png'   # 保存文件名
)


```

Similarity analysis via GSEA-耗竭相关
```
import scanpy as sc
import gseapy as gp
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import matplotlib.colors as mcolors


adata=sc.read("RData/Tcell_1128.h5ad")

# ==========================================
# 1. 准备你的“外部基因集” (别人的高表达基因)
# ==========================================

#### Hudson immunity 2019
#### 这是一个老鼠慢性病毒感染的数据，包含CD101-TIM3-(stem-like)
#### CD101-TIM3+(transition)和CD101+TIM3+(Tex)三个数据集
####得到这三个细胞群的signture基因集
csv_path = "input/CD101+Tim3+vsCD101-Tim3+.csv"
csv_path1 = "input/Cd101-Tim3-vsCD101-Tim3+.csv"
df = pd.read_csv(csv_path)
df = df.dropna(subset=['external_gene_name', 'padj', 'log2FoldChange'])
df1 = pd.read_csv(csv_path1)
df1 = df1.dropna(subset=['external_gene_name', 'padj', 'log2FoldChange'])
PADJ_CUTOFF = 0.05
LOGFC_CUTOFF = 0.25  # 可以根据需要调整，比如 0.5 或 1.0
TOP_N = 100           # 每个群取前 50 个最显著的基因作为 Signature
def mouse_to_human_simple(gene_list):
    return [g.upper() for g in gene_list]

# ==========================================
# 提取 Group A (CD101+Tim3+) 的 Signature
# 逻辑：LogFC 为正，且显著
# ==========================================
group_a_df = df[
    (df['padj'] < PADJ_CUTOFF) &
    (df['log2FoldChange'] > LOGFC_CUTOFF)].copy()
# 按 log2FoldChange 从大到小排序 (越高越特异)
group_a_df = group_a_df.sort_values(by='log2FoldChange', ascending=False)
# 取 Top N 基因名
sig_genes_a_mouse = group_a_df['external_gene_name'].head(TOP_N).tolist()
# 转成人名
sig_genes_a_human = mouse_to_human_simple(sig_genes_a_mouse)
# ==========================================
# 提取 Group B (CD101-Tim3+) 的 Signature
# 逻辑：LogFC 为负，且显著
# ==========================================
group_b_df = df[
    (df['padj'] < PADJ_CUTOFF) &
    (df['log2FoldChange'] < -LOGFC_CUTOFF)].copy()
# 按 log2FoldChange 从小到大排序 (越负代表在 Group B 越高)
group_b_df = group_b_df.sort_values(by='log2FoldChange', ascending=True)
# 取 Top N 基因名
sig_genes_b_mouse = group_b_df['external_gene_name'].head(TOP_N).tolist()
# 转成人名
sig_genes_b_human = mouse_to_human_simple(sig_genes_b_mouse)
# ==========================================
# 提取 Group C (CD101-Tim3-) 的 Signature
# 逻辑：LogFC 为正，且显著
# ==========================================
group_c_df = df1[
    (df1['padj'] < PADJ_CUTOFF) &
    (df1['log2FoldChange'] > LOGFC_CUTOFF)].copy()
# 按 log2FoldChange 从大到小排序 (越正代表在 Group C 越高)
group_c_df = group_c_df.sort_values(by='log2FoldChange', ascending=False)
# 取 Top N 基因名
sig_genes_c_mouse = group_c_df['external_gene_name'].head(TOP_N).tolist()
# 转成人名
sig_genes_c_human = mouse_to_human_simple(sig_genes_c_mouse)

# ==========================================
# 构建最终的字典供 GSEA 使用
# ==========================================
signature_gene_sets = {
    'Hudson_LCMV_CD101+_Tim3+(Texterm)': sig_genes_a_human,
    'Hudson_LCMV_CD101-_Tim3+(Ttran)': sig_genes_b_human,
    'Hudson_LCMV_CD101-_Tim3-(stem like)': sig_genes_c_human,
}

# 打印预览
print("--- 结果预览 ---")
print(f"CD101+Tim3+ Signature (Top 5): {sig_genes_a_human[:5]}")
print(f"CD101-Tim3+ Signature (Top 5): {sig_genes_b_human[:5]}")

#### Beltra 2020,这也是一个LCMV感染的小鼠RNA-Seq数据集
csv_path1 = "input/DEGs_Beltra_Texprog1.csv"
csv_path2 = "input/DEGs_Beltra_Texprog2.csv"
csv_path3 = "input/DEGs_Beltra_Texint.csv"
csv_path4 = "input/DEGs_Beltra_Texterm.csv"
df1 = pd.read_csv(csv_path1)
df2 = pd.read_csv(csv_path2)
df3 = pd.read_csv(csv_path3)
df4 = pd.read_csv(csv_path4)
def mouse_to_human_simple(gene_list):
    return [g.upper() for g in gene_list]

data_map = {
        "Beltra_LCMV_Texprog1": df1,
        "Beltra_LCMV_Texprog2": df2,
        "Beltra_LCMV_Texint":   df3,
        "Beltra_LCMV_Texterm":  df4
}
for group_name, df in data_map.items():
        # 假设结构：
        # 第 1 列 (index=0): Gene Name
        # 第 2,3,4 列 (index=1,2,3): 差异分析结果 (1, 0, -1)
        # 提取用于判断的列（第2到第4列，即索引1到3）
        # 注意：iloc[:, 1:4] 会提取索引为 1, 2, 3 的列
        comparison_cols = df.iloc[:, 1:4]
        # 计算每一行的和 (axis=1 表示按行求和)
        row_sums = comparison_cols.sum(axis=1)
        # 筛选：和 > 1 的行
        # sum > 1 意味着该基因至少在两个对比中是上调的(1+1+0=2)，或者三个都是(3)
        # 这就是你定义的高表达基因
        high_expr_df = df[row_sums > 1].copy()
        # 提取基因名 (第1列, index=0)
        mouse_genes = high_expr_df.iloc[:, 0].tolist()
        # 转换为人基因名 (全大写)
        human_genes = mouse_to_human_simple(mouse_genes)
        # 存入结果字典
        signature_gene_sets[group_name] = human_genes
        print(f"[{group_name}] 提取到 {len(human_genes)} 个特征基因")

#### Miller 2019 小鼠Tumor
csv_path = "input/DEGs_Miller_TexpvstTex.csv"
df = pd.read_csv(csv_path)
df = df.dropna(subset=['Gene', 'padj', 'log2FoldChange'])
PADJ_CUTOFF = 0.05
LOGFC_CUTOFF = 0.25  # 可以根据需要调整，比如 0.5 或 1.0
TOP_N = 100           # 每个群取前 50 个最显著的基因作为 Signature
def mouse_to_human_simple(gene_list):
    return [g.upper() for g in gene_list]


# ==========================================
# 提取 Group A (Texp) 的 Signature
# 逻辑：LogFC 为正，且显著
# ==========================================
group_a_df = df[
    (df['padj'] < PADJ_CUTOFF) &
    (df['log2FoldChange'] > LOGFC_CUTOFF)].copy()
# 按 log2FoldChange 从大到小排序 (越高越特异)
group_a_df = group_a_df.sort_values(by='log2FoldChange', ascending=False)
# 取 Top N 基因名
sig_genes_a_mouse = group_a_df['Gene'].head(TOP_N).tolist()
# 转成人名
sig_genes_a_human = mouse_to_human_simple(sig_genes_a_mouse)
signature_gene_sets["Miller_Tumor_Texp"] = sig_genes_a_human
# ==========================================
# 提取 Group B (tTex) 的 Signature
# 逻辑：LogFC 为负，且显著
# ==========================================
group_b_df = df[
    (df['padj'] < PADJ_CUTOFF) &
    (df['log2FoldChange'] < -LOGFC_CUTOFF)].copy()
# 按 log2FoldChange 从小到大排序 (越负代表在 Group B 越高)
group_b_df = group_b_df.sort_values(by='log2FoldChange', ascending=True)
# 取 Top N 基因名
sig_genes_b_mouse = group_b_df['Gene'].head(TOP_N).tolist()
# 转成人名
sig_genes_b_human = mouse_to_human_simple(sig_genes_b_mouse)
signature_gene_sets["Miller_Tumor_tTex"] = sig_genes_b_human
# 4. 查看结果预览
print("\n--- 结果预览 (前5个) ---")
for key, val in signature_gene_sets.items():
    print(f"{key}: {val[:5]}")


# ==========================================
# 2. 对你的 Cluster 进行差异分析并排序
# ==========================================
# 这一步是为了得到每个 Cluster 的基因排名列表
# method='wilcoxon' 是标准做法
# n_genes=None 必选！因为 GSEA 需要所有基因参与排名，不仅是显著的
sc.tl.rank_genes_groups(adata,
                        groupby='minor_celltype',
                        method='wilcoxon',
                        reference='rest',  # 关键：每个 Cluster 对比其余所有细胞
                        n_genes=None)


# ==========================================
# 3. 循环对每个 Cluster 跑 GSEA
# ==========================================
clusters = adata.obs['minor_celltype'].unique()
results_list = []

print("开始计算相似度 (GSEA)...")

for cluster in clusters:
    df = sc.get.rank_genes_groups_df(adata, group=cluster)
    rnk = df[['names', 'scores']].sort_values(by='scores', ascending=False)
    rnk = rnk.set_index('names')
    try:
        pre_res = gp.prerank(rnk=rnk,
                             gene_sets=signature_gene_sets, # 传入你的自定义集
                             threads=4,
                             min_size=5,    # 最小匹配基因数，如果别人的基因在你这里很少，就忽略
                             max_size=1000,
                             seed=42)
        res_entry = pre_res.res2d.copy()
        res_entry['My_Cluster'] = cluster # 记录这是哪个 Cluster 的结果
        results_list.append(res_entry)
    except Exception as e:
        print(f"Cluster {cluster} 运行失败 (可能是匹配到的基因太少): {e}")

# ==========================================
# 4. 结果汇总与可视化

# 1. 数据合并与预处理
# ==========================================
# 检查是否有结果
if not results_list:
    print("Error: results_list 为空，无法绘图。请检查 GSEA 计算步骤。")
else:
    final_df = pd.concat(results_list).reset_index(drop=True)
    final_df['FDR q-val'] = pd.to_numeric(final_df['FDR q-val'], errors='coerce')
    final_df['FDR q-val'] = final_df['FDR q-val'].fillna(1.0)
    final_df['size_metric'] = -np.log10(final_df['FDR q-val'] + 1e-50)
    final_df['size_metric'] = final_df['size_metric'].clip(upper=20)
    print("数据合并完成，准备绘图...")
    # 为了防止修改原始数据，拷贝一份
    plot_df = final_df.copy()
    # --- Y轴排序: 参考基因集 (从下到上) ---
    # 逻辑: Terminal (底) -> Intermediate (中) -> Progenitor/Stem (顶)
    y_order_list = [
        # === Bottom: Terminal / Exhausted ===
        'Hudson_LCMV_CD101+_Tim3+(Texterm)',
        'Beltra_LCMV_Texterm',
        'Miller_Tumor_tTex',
        # === Middle: Transitional / Intermediate ===
        'Hudson_LCMV_CD101-_Tim3+(Ttran)',
        'Beltra_LCMV_Texint',
        # === Top: Stem-like / Progenitor ===
        'Beltra_LCMV_Texprog2',
        'Beltra_LCMV_Texprog1',
        'Miller_Tumor_Texp',
        'Hudson_LCMV_CD101-_Tim3-(stem like)'
    ]
    # --- X轴排序: 你的 Cluster (c01 - c14) ---
    # 直接获取唯一的 cluster 名字并排序
    # 因为你的命名规范是 c01, c02... 所以默认的字符串排序就能完美实现 c01-c14
    x_order_list = sorted(plot_df['My_Cluster'].unique())
    # ==========================================
    # 2. 应用排序到 DataFrame
    # ==========================================
    # 使用 pd.Categorical 强制指定顺序
    # 注意：这会过滤掉不在 list 里的数据，所以确保 list 写全了
    plot_df['Term'] = pd.Categorical(plot_df['Term'], categories=y_order_list, ordered=True)
    plot_df['My_Cluster'] = pd.Categorical(plot_df['My_Cluster'], categories=x_order_list, ordered=True)
    # ==========================================
    # 3. 修改图例标题 (重命名列)
    # ==========================================
    # 将原本的 size_metric 列名改为你想要的显示名称
    plot_df = plot_df.rename(columns={'size_metric': '-log10(P value)'})
    # ==========================================
    # 4. 绘图
    # ==========================================
    # 设置颜色映射 (NES: 蓝-白-红)
    norm = mcolors.TwoSlopeNorm(vmin=plot_df['NES'].min(), vcenter=0, vmax=plot_df['NES'].max())
    # 动态调整画布大小
    plt.figure(figsize=(12, 8))
    scatter = sns.scatterplot(
        data=plot_df,
        x='My_Cluster',
        y='Term',
        hue='NES',
        size='-log10(P value)', # 这里使用了重命名后的列名
        sizes=(50, 400),        # 气泡大小范围
        palette='RdBu_r',       # 红蓝配色
        hue_norm=norm,
        edgecolor='black',
        linewidth=0.5,
        alpha=0.9
    )
    # ==========================================
    # 5. 美化与图例调整
    # ==========================================
    plt.title("GSEA Similarity Analysis", fontsize=15, fontweight='bold')
    plt.xlabel("", fontsize=12)
    plt.ylabel("", fontsize=12)
    # X轴标签旋转
    plt.xticks(rotation=45, ha='right')
    # 把图例移到外面
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0, frameon=False)
    # 添加虚线，视觉上区分 Terminal 和 Stem-like (可选)
    # 在 y_order_list 中，Terminal 占了前3个，所以在索引 2.5 的位置画线
    plt.axhline(y=2.5, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
    # 在 Transitional 占了中间2个 (总索引3,4)，所以在 4.5 位置画线
    plt.axhline(y=4.5, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
    plt.grid(True, linestyle=':', alpha=0.3)
    plt.tight_layout()
    # 保存或显示
    plt.savefig("GSEA_Bubble_Sorted_exsausted.pdf", bbox_inches='tight')
    plt.show()
```
```python
#### 把肿瘤中T细胞提取出来看下是否一致
adata_t = adata[adata.obs["sample_group"].isin(['pre','op'])]
sc.tl.rank_genes_groups(adata_t,
                        groupby='minor_celltype',
                        method='wilcoxon',
                        reference='rest',  # 关键：每个 Cluster 对比其余所有细胞
                        n_genes=None)

# ==========================================
# 3. 循环对每个 Cluster 跑 GSEA
# ==========================================
clusters = adata_t.obs['minor_celltype'].unique()
results_list = []

print("开始计算相似度 (GSEA)...")

for cluster in clusters:
    df = sc.get.rank_genes_groups_df(adata_t, group=cluster)
    rnk = df[['names', 'scores']].sort_values(by='scores', ascending=False)
    rnk = rnk.set_index('names')
    try:
        pre_res = gp.prerank(rnk=rnk,
                             gene_sets=signature_gene_sets, # 传入你的自定义集
                             threads=4,
                             min_size=5,    # 最小匹配基因数，如果别人的基因在你这里很少，就忽略
                             max_size=1000,
                             seed=42)
        res_entry = pre_res.res2d.copy()
        res_entry['My_Cluster'] = cluster # 记录这是哪个 Cluster 的结果
        results_list.append(res_entry)
    except Exception as e:
        print(f"Cluster {cluster} 运行失败 (可能是匹配到的基因太少): {e}")

# ==========================================
# 4. 结果汇总与可视化

# 1. 数据合并与预处理
# ==========================================
# 检查是否有结果
if not results_list:
    print("Error: results_list 为空，无法绘图。请检查 GSEA 计算步骤。")
else:
    final_df = pd.concat(results_list).reset_index(drop=True)
    final_df['FDR q-val'] = pd.to_numeric(final_df['FDR q-val'], errors='coerce')
    final_df['FDR q-val'] = final_df['FDR q-val'].fillna(1.0)
    final_df['size_metric'] = -np.log10(final_df['FDR q-val'] + 1e-50)
    final_df['size_metric'] = final_df['size_metric'].clip(upper=20)
    print("数据合并完成，准备绘图...")
    # 为了防止修改原始数据，拷贝一份
    plot_df = final_df.copy()
    # --- Y轴排序: 参考基因集 (从下到上) ---
    # 逻辑: Terminal (底) -> Intermediate (中) -> Progenitor/Stem (顶)
    y_order_list = [
        # === Bottom: Terminal / Exhausted ===
        'Hudson_LCMV_CD101+_Tim3+(Texterm)',
        'Beltra_LCMV_Texterm',
        'Miller_Tumor_tTex',
        # === Middle: Transitional / Intermediate ===
        'Hudson_LCMV_CD101-_Tim3+(Ttran)',
        'Beltra_LCMV_Texint',
        # === Top: Stem-like / Progenitor ===
        'Beltra_LCMV_Texprog2',
        'Beltra_LCMV_Texprog1',
        'Miller_Tumor_Texp',
        'Hudson_LCMV_CD101-_Tim3-(stem like)'
    ]
    # --- X轴排序: 你的 Cluster (c01 - c14) ---
    # 直接获取唯一的 cluster 名字并排序
    # 因为你的命名规范是 c01, c02... 所以默认的字符串排序就能完美实现 c01-c14
    x_order_list = sorted(plot_df['My_Cluster'].unique())
    # ==========================================
    # 2. 应用排序到 DataFrame
    # ==========================================
    # 使用 pd.Categorical 强制指定顺序
    # 注意：这会过滤掉不在 list 里的数据，所以确保 list 写全了
    plot_df['Term'] = pd.Categorical(plot_df['Term'], categories=y_order_list, ordered=True)
    plot_df['My_Cluster'] = pd.Categorical(plot_df['My_Cluster'], categories=x_order_list, ordered=True)
    # ==========================================
    # 3. 修改图例标题 (重命名列)
    # ==========================================
    # 将原本的 size_metric 列名改为你想要的显示名称
    plot_df = plot_df.rename(columns={'size_metric': '-log10(P value)'})
    # ==========================================
    # 4. 绘图
    # ==========================================
    # 设置颜色映射 (NES: 蓝-白-红)
    norm = mcolors.TwoSlopeNorm(vmin=plot_df['NES'].min(), vcenter=0, vmax=plot_df['NES'].max())
    # 动态调整画布大小
    plt.figure(figsize=(12, 8))
    scatter = sns.scatterplot(
        data=plot_df,
        x='My_Cluster',
        y='Term',
        hue='NES',
        size='-log10(P value)', # 这里使用了重命名后的列名
        sizes=(50, 400),        # 气泡大小范围
        palette='RdBu_r',       # 红蓝配色
        hue_norm=norm,
        edgecolor='black',
        linewidth=0.5,
        alpha=0.9
    )
    # ==========================================
    # 5. 美化与图例调整
    # ==========================================
    plt.title("GSEA Similarity Analysis in Tumor", fontsize=15, fontweight='bold')
    plt.xlabel("", fontsize=12)
    plt.ylabel("", fontsize=12)
    # X轴标签旋转
    plt.xticks(rotation=45, ha='right')
    # 把图例移到外面
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0, frameon=False)
    # 添加虚线，视觉上区分 Terminal 和 Stem-like (可选)
    # 在 y_order_list 中，Terminal 占了前3个，所以在索引 2.5 的位置画线
    plt.axhline(y=2.5, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
    # 在 Transitional 占了中间2个 (总索引3,4)，所以在 4.5 位置画线
    plt.axhline(y=4.5, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
    plt.grid(True, linestyle=':', alpha=0.3)
    plt.tight_layout()
    # 保存或显示
    plt.savefig("GSEA_Bubble_Sorted_exsausted_intumor.pdf", bbox_inches='tight')
    plt.show()
```

Similarity analysis via GSEA-杀伤相关
```python
import scanpy as sc
import gseapy as gp
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import matplotlib.colors as mcolors


adata=sc.read("RData/Tcell_1128.h5ad")

# ==========================================
# 1. 准备你的“外部基因集” (别人的高表达基因)
# ==========================================
# Baitsch et al. (Nature 2011/2018 context) Tumor-specific CD8+ TILs signature
# Source: Table S2 (vs EBV) and Table S3 (vs CMV) - Upregulated Genes
tumor_specific_genes = [
    'ACTR1A', 'ACYP2', 'ADI1', 'AGA', 'AGER', 'AMIGO2', 'ANAPC1', 'ANKMY1',
    'ANKRD28', 'ANXA2P3', 'AP1S1', 'APH1A', 'APP', 'ARFIP1', 'ARHGEF6', 'ARMCX3',
    'ATG4C', 'ATP11B', 'ATP2B1', 'BAG3', 'BCL2L11', 'BECN1', 'BLCAP', 'BLMH',
    'BRCC3', 'BRP44', 'BRWD2', 'C10orf164', 'C16orf80', 'C17orf67', 'C1orf142',
    'C1orf58', 'C22orf13', 'C6orf115', 'C6orf134', 'C6orf35', 'CARS', 'CASP10',
    'CBR4', 'CCDC107', 'CCDC12', 'CCDC16', 'CCDC6', 'CD226', 'CDC2L2', 'CDC2L5',
    'CEP78', 'CHAF1A', 'ChGn', 'CLK3', 'CLPX', 'COG2', 'COG3', 'CPSF3', 'CRKL',
    'CSNK1G1', 'CTLA4', 'CX3CR1', 'CXorf10', 'CYB5B', 'D4S234E', 'DBI', 'DC2',
    'DDX46', 'DERL1', 'DERL2', 'DNAJC19', 'DNASE2', 'DTWD1', 'DUSP10', 'DUSP18',
    'DYNLL1', 'ECD', 'EIF2B4', 'EIF4E2', 'ELAC2', 'ELF4', 'ERH', 'FBXO3',
    'FBXW11', 'FCGR3A', 'FCGR3B', 'FGFBP2', 'FKBP3', 'FLJ11151', 'FOXRED1',
    'GALM', 'GCH1', 'GINS4', 'GNA15', 'GNLY', 'GNPNAT1', 'GNPTAB', 'GPR56',
    'GRAMD1B', 'GTF2H2', 'GUSB', 'GZMB', 'HAVCR2', 'HLA-DQA1', 'HSPA1A',
    'IARS2', 'IER3IP1', 'IL6R', 'INPP4A', 'INPP5D', 'IQWD1', 'ITGAM', 'ITGB1',
    'JARID1A', 'JHDM1D', 'KCNN1', 'KIAA0157', 'KIAA1632', 'KIR2DL2', 'KIR2DS4',
    'KIR3DX1', 'KLHDC3', 'KLRC1', 'KLRC3', 'LIN54', 'LNPEP', 'LPAL2', 'LRP5L',
    'LRRC47', 'LYCAT', 'M6PR', 'MAP3K2', 'MAPKAPK2', 'MEGF9', 'MIA3', 'MIB1',
    'MIR16', 'MOCS2', 'MRPL51', 'MRPS27', 'MSH3', 'MTERFD3', 'MTPN', 'NBR1',
    'NDUFA9', 'NDUFS8', 'NIPA1', 'NOB1', 'NR3C1', 'OGDH', 'PAICS', 'PCGF6',
    'PDCD2', 'PDCD6IP', 'PDZD4', 'PFDN1', 'PHKB', 'PIP5K2B', 'PLEKHA5',
    'PLEKHG3', 'POGZ', 'POLR1D', 'POLR1E', 'PPME1', 'PPP2R2D', 'PRKAR2A',
    'PRPF18', 'PRPF4B', 'PRS23', 'PSMA2', 'PSMD3', 'PTPN18', 'PYCR2', 'QARS',
    'QKI', 'RAB11B', 'RAB24', 'RANBP5', 'RBPJ', 'RCSD1', 'RDH10', 'RFX5',
    'RGS9', 'RNASEH2B', 'RNF34', 'RNF8', 'RPL13', 'RPL31', 'RPS19BP1', 'RUNX1',
    'RUNX2', 'S100A11', 'S100A4', 'SDHC', 'SENP3', 'SERBP1', 'SIGLEC10',
    'SLAMF1', 'SLC25A5', 'SLC27A2', 'SLC35A1', 'SMC4', 'SMURF2', 'SOX13',
    'SPRY1', 'ST3GAL4', 'STARD3', 'STX6', 'SUV420H1', 'TAGAP', 'TATDN2',
    'TBCA', 'TBL1XR1', 'THRAP4', 'TLN1', 'TM2D2', 'TMEM111', 'TMEM129',
    'TMEM173', 'TMEM185A', 'TMEM66', 'TOB1', 'TOR3A', 'TRAF3IP3', 'TXN',
    'UBE2B', 'UQCRQ', 'USP5', 'WDR26'
]

# ==========================================
# 构建最终的字典供 GSEA 使用
# ==========================================
signature_gene_sets = {
    'Baitsch_Melan-A/MART-1-specific T': tumor_specific_genes,
}


# ==========================================
# 2. 对你的 Cluster 进行差异分析并排序
# ==========================================
# 这一步是为了得到每个 Cluster 的基因排名列表
# method='wilcoxon' 是标准做法
# n_genes=None 必选！因为 GSEA 需要所有基因参与排名，不仅是显著的
#### 把肿瘤中T细胞提取出来看下是否一致
adata_t = adata[adata.obs["sample_group"].isin(['pre','op'])].copy()
clts=[
'c07_CD8_Tem/Teff_TNFSF9',
'c08_CD8_Tem/Teff_HSPA1B',
'c09_CD8_Tem/Teff_GNLY',
'c10_CD8_Tem/Teff_GZMK',
'c11_CD8_Tex_CXCL13',
'c12_CD8_Temra_FGFBP2',
'c13_CD8_IL7R',
'c14_Tprf_MKI67',]
adata_t = adata_t[adata_t.obs["minor_celltype"].isin(clts)].copy()
sc.tl.rank_genes_groups(adata_t,
                        groupby='minor_celltype',
                        method='wilcoxon',
                        reference='rest',  # 关键：每个 Cluster 对比其余所有细胞
                        n_genes=None)

# ==========================================
# 3. 循环对每个 Cluster 跑 GSEA
# ==========================================
clusters = adata_t.obs['minor_celltype'].unique()
results_list = []

print("开始计算相似度 (GSEA)...")

for cluster in clusters:
    df = sc.get.rank_genes_groups_df(adata_t, group=cluster)
    rnk = df[['names', 'scores']].sort_values(by='scores', ascending=False)
    rnk = rnk.set_index('names')
    try:
        pre_res = gp.prerank(rnk=rnk,
                             gene_sets=signature_gene_sets, # 传入你的自定义集
                             threads=4,
                             min_size=5,    # 最小匹配基因数，如果别人的基因在你这里很少，就忽略
                             max_size=1000,
                             seed=42)
        res_entry = pre_res.res2d.copy()
        res_entry['My_Cluster'] = cluster # 记录这是哪个 Cluster 的结果
        results_list.append(res_entry)
    except Exception as e:
        print(f"Cluster {cluster} 运行失败 (可能是匹配到的基因太少): {e}")

# ==========================================
# 4. 结果汇总与可视化

# 1. 数据合并与预处理
# ==========================================
# 检查是否有结果
if not results_list:
    print("Error: results_list 为空，无法绘图。请检查 GSEA 计算步骤。")
else:
    final_df = pd.concat(results_list).reset_index(drop=True)
    final_df['FDR q-val'] = pd.to_numeric(final_df['FDR q-val'], errors='coerce')
    final_df['FDR q-val'] = final_df['FDR q-val'].fillna(1.0)
    final_df['size_metric'] = -np.log10(final_df['FDR q-val'] + 1e-50)
    final_df['size_metric'] = final_df['size_metric'].clip(upper=20)
    print("数据合并完成，准备绘图...")
    # 为了防止修改原始数据，拷贝一份
    plot_df = final_df.copy()
    # --- Y轴排序: 参考基因集 (从下到上) ---
    # 逻辑: Terminal (底) -> Intermediate (中) -> Progenitor/Stem (顶)
    y_order_list = [
    'Baitsch_Melan-A/MART-1-specific T'
    ]
    # --- X轴排序: 你的 Cluster (c01 - c14) ---
    # 直接获取唯一的 cluster 名字并排序
    # 因为你的命名规范是 c01, c02... 所以默认的字符串排序就能完美实现 c01-c14
    x_order_list = sorted(plot_df['My_Cluster'].unique())
    # ==========================================
    # 2. 应用排序到 DataFrame
    # ==========================================
    # 使用 pd.Categorical 强制指定顺序
    # 注意：这会过滤掉不在 list 里的数据，所以确保 list 写全了
    plot_df['Term'] = pd.Categorical(plot_df['Term'], categories=y_order_list, ordered=True)
    plot_df['My_Cluster'] = pd.Categorical(plot_df['My_Cluster'], categories=x_order_list, ordered=True)
    # ==========================================
    # 3. 修改图例标题 (重命名列)
    # ==========================================
    # 将原本的 size_metric 列名改为你想要的显示名称
    plot_df = plot_df.rename(columns={'size_metric': '-log10(P value)'})
    # ==========================================
    # 4. 绘图
    # ==========================================
    # 设置颜色映射 (NES: 蓝-白-红)
    norm = mcolors.TwoSlopeNorm(vmin=plot_df['NES'].min(), vcenter=0, vmax=plot_df['NES'].max())
    # 动态调整画布大小
    plt.figure(figsize=(12, 4))
    scatter = sns.scatterplot(
        data=plot_df,
        x='My_Cluster',
        y='Term',
        hue='NES',
        size='-log10(P value)', # 这里使用了重命名后的列名
        sizes=(50, 400),        # 气泡大小范围
        palette='RdBu_r',       # 红蓝配色
        hue_norm=norm,
        edgecolor='black',
        linewidth=0.5,
        alpha=0.9
    )
    # ==========================================
    # 5. 美化与图例调整
    # ==========================================
    plt.title("GSEA Similarity Analysis in Tumor", fontsize=15, fontweight='bold')
    plt.xlabel("", fontsize=12)
    plt.ylabel("", fontsize=12)
    # X轴标签旋转
    plt.xticks(rotation=45, ha='right')
    # 把图例移到外面
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0, frameon=False)
    # 添加虚线，视觉上区分 Terminal 和 Stem-like (可选)
    # 在 y_order_list 中，Terminal 占了前3个，所以在索引 2.5 的位置画线
    #plt.axhline(y=2.5, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
    # 在 Transitional 占了中间2个 (总索引3,4)，所以在 4.5 位置画线
    #plt.axhline(y=4.5, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
    plt.grid(True, linestyle=':', alpha=0.3)
    plt.tight_layout()
    # 保存或显示
    plt.savefig("GSEA_Bubble_Sorted_cytoxity.pdf", bbox_inches='tight')
    plt.show()
```
