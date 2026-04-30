import scanpy as sc
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt

# 0. 绘图设置
sc.settings.set_figure_params(
    dpi=300,
    facecolor="white",
    frameon=False
)
sc.settings.figdir = "plots"

# 1. 读取数据
print("Loading H5AD data...")
adata = sc.read("RData/Tcell.h5ad")

# 【新增步骤】：读取包含 TCR 和部位信息的 TSV 文件
print("Loading metadata...")
df_meta = pd.read_csv("input/gex_tcr_combined_1216.tsv", sep='\t')

# 确保 cell_id 是索引，以便准确映射
# 假设 TSV 第一列或者名为 'cell_id' 的列是细胞ID
if 'cell_id' in df_meta.columns:
    df_meta.set_index('cell_id', inplace=True)

# 将外部信息映射到 adata.obs 中
print("Mapping metadata to adata...")
adata.obs['clone_id'] = adata.obs_names.map(df_meta['clone.id'])
adata.obs['anatomic_site'] = adata.obs_names.map(df_meta['anatomic_site'])

# 2. 筛选目标细胞
# 条件1: CD8 T细胞 (minor_celltype)
# 条件2: 位于瘤内 (anatomic_site == 'tumor')
# 条件3: 拥有 TCR 克隆信息 (clone_id 不为空)
print("Filtering cells...")
adata_subset = adata[
    (adata.obs['minor_celltype'].str.contains('CD8', na=False)) & 
    (adata.obs['anatomic_site'] == 'tumor') & 
    (adata.obs['clone_id'].notna()) &       # 剔除 clone_id 为 NaN 的细胞
    (adata.obs['clone_id'] != '')           # 剔除空字符串
].copy()

print(f"Filtered dataset shape: {adata_subset.shape}")

# 【修复 KeyError 的关键步骤】
# 在过滤基因之前，必须先计算线粒体和核糖体比例
# 如果直接先运行 genes_to_keep 删掉了 MT 基因，后面就算不了比例了
print("Calculating QC metrics (MT/Ribo)...")

# 定义线粒体和核糖体基因
adata_subset.var['mt'] = adata_subset.var_names.str.startswith('MT-')
adata_subset.var['ribo'] = adata_subset.var_names.str.startswith(('RPS', 'RPL'))

# 计算 QC 指标，生成 'pct_counts_mt' 和 'pct_counts_ribo'
sc.pp.calculate_qc_metrics(
    adata_subset, 
    qc_vars=['mt', 'ribo'], 
    percent_top=None, 
    log1p=False, 
    inplace=True
)

# 3. 去掉不相关基因
# (注意：现在 QC 指标已经算好保存在 obs 里了，可以放心删基因了)
print("Filtering genes...")
prefix_pattern = "^(LINC|ENSG|MT-|RPS|RPL|HB)" # 加上HB去除血红蛋白
genes_to_keep = ~adata_subset.var_names.str.match(prefix_pattern)
adata_sub = adata_subset[:, genes_to_keep].copy()

# 【核心逻辑】：创建影子批次列用于 Feature Selection
sample_counts = adata_sub.obs['sample'].value_counts()
small_samples = sample_counts[sample_counts < 10].index
adata_sub.obs['hvgs_batch'] = adata_sub.obs['sample'].astype(str)
adata_sub.obs.loc[adata_sub.obs['hvgs_batch'].isin(small_samples), 'hvgs_batch'] = 'Small_Batch'

# 4. 重新 normalize 和 feature selection
# 如果原始 adata.X 已经是处理过的，建议回退到 counts 层
if "counts" in adata_sub.layers:
    adata_sub.X = adata_sub.layers["counts"].copy()
elif sc.sparse.issparse(adata_sub.X):
    # 如果没有 layers['counts'] 但 X 是稀疏矩阵且看起来像整数，假设它是 counts
    # 这里为了保险，通常建议确认数据源
    pass

print("Normalizing and finding HVGs...")
scales_counts = sc.pp.normalize_total(adata_sub, target_sum=None, inplace=False)
adata_sub.layers["log1p_norm"] = sc.pp.log1p(scales_counts["X"])

# 使用 hvgs_batch 进行高变基因筛选
sc.pp.highly_variable_genes(
    adata_sub,
    layer="log1p_norm",
    batch_key="hvgs_batch", 
    n_top_genes=2000
)

# 将主矩阵替换为 log1p 后的数据
adata_sub.X = adata_sub.layers["log1p_norm"].copy()

# 5. Regress out & Scale
# 现在 obs 里肯定有 pct_counts_mt 了，不会报错
print("Regressing out MT/Ribo effects...")
sc.pp.regress_out(adata_sub, ['pct_counts_mt', 'pct_counts_ribo'])

# 6. PCA 降维
sc.pp.pca(adata_sub, svd_solver="arpack", use_highly_variable=True)

# 7. 循环运行聚类
for min_dist in [0.4]:
    print(f"Processing min_dist={min_dist}...")
    adata_md = adata_sub.copy()

    # BBKNN 校正
    sc.external.pp.bbknn(adata_md, batch_key="sample", n_pcs=30)
    
    # UMAP
    sc.tl.umap(adata_md, min_dist=min_dist, random_state=4)

    # 多分辨率 Leiden 聚类
    sc.tl.leiden(adata_md, key_added="leiden_res0_6", resolution=0.6)
    sc.tl.leiden(adata_md, key_added="leiden_res0_8", resolution=0.8)
    sc.tl.leiden(adata_md, key_added="leiden_res1", resolution=1.0)

    # 保存 UMAP 聚类图
    plot_name = f"tCD8T_TCR_umapmd{min_dist}_cluster" 
    sc.pl.umap(
        adata_md,
        color=["leiden_res0_6", "leiden_res0_8", "leiden_res1", "sample"],
        legend_loc="on data",
        save=f"_{plot_name}.png",
        show=False
    )

    # 保存 AnnData 对象
    output_fpath = f"RData/tCD8T_TCR_umapmd{min_dist}.h5ad"
    adata_md.write(output_fpath)
    print(f"Saved: {output_fpath}")

print("Analysis Complete.")
