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

# 【步骤 A】：读取 Ttr 细胞 ID 列表
print("Loading Ttr cell IDs...")
try:
    # 确保读取的是 cell_id 列
    ttr_df = pd.read_csv("output/tumor_CXCL13Ttr_cellids.csv")
    ttr_ids = ttr_df['cell_id'].values
except FileNotFoundError:
    print("Error: Ttr cell ID file not found!")
    raise

# 【步骤 B】：读取 Metadata (为了获取 Clone ID)
print("Loading metadata for TCR info...")
df_meta = pd.read_csv("input/gex_tcr_combined_1216.tsv", sep='\t')

if 'cell_id' in df_meta.columns:
    df_meta.set_index('cell_id', inplace=True)

# 映射 Clone ID 到 adata
adata.obs['clone_id'] = adata.obs_names.map(df_meta['clone.id'])

# 2. 筛选目标细胞 (Ttr 且有 TCR 信息)
print("Filtering for Ttr cells with Clone IDs...")
adata_subset = adata[
    (adata.obs_names.isin(ttr_ids)) &       # 必须在 Ttr 列表中
    (adata.obs['clone_id'].notna()) &       # 必须有 Clone ID
    (adata.obs['clone_id'] != '')
].copy()

print(f"Filtered Ttr dataset shape: {adata_subset.shape}")

# 如果细胞太少，可能会导致后续报错，加个简单的检查
if adata_subset.n_obs < 50:
    print("Warning: Cell count is very low (<50). Clustering might be unstable.")

# 3. 计算 QC 指标 (解决 KeyError 问题)
# 必须在删除基因之前计算
print("Calculating QC metrics...")
adata_subset.var['mt'] = adata_subset.var_names.str.startswith('MT-')
adata_subset.var['ribo'] = adata_subset.var_names.str.startswith(('RPS', 'RPL'))

sc.pp.calculate_qc_metrics(
    adata_subset, 
    qc_vars=['mt', 'ribo'], 
    percent_top=None, 
    log1p=False, 
    inplace=True
)

# 4. 去掉不相关基因
print("Filtering genes...")
prefix_pattern = "^(LINC|ENSG|MT-|RPS|RPL|HB)" 
genes_to_keep = ~adata_subset.var_names.str.match(prefix_pattern)
adata_sub = adata_subset[:, genes_to_keep].copy()

# 5. 创建影子批次列 (Small Batch Handling)
sample_counts = adata_sub.obs['sample'].value_counts()
small_samples = sample_counts[sample_counts < 10].index # Ttr细胞较少，阈值可能需要根据实际情况调整
adata_sub.obs['hvgs_batch'] = adata_sub.obs['sample'].astype(str)
adata_sub.obs.loc[adata_sub.obs['hvgs_batch'].isin(small_samples), 'hvgs_batch'] = 'Small_Batch'

# 6. Normalize & Log1p
if "counts" in adata_sub.layers:
    adata_sub.X = adata_sub.layers["counts"].copy()

print("Normalizing...")
scales_counts = sc.pp.normalize_total(adata_sub, target_sum=None, inplace=False)
adata_sub.layers["log1p_norm"] = sc.pp.log1p(scales_counts["X"])

# 7. HVG (针对 Ttr 亚群)
# Ttr 本身就是一个亚群，生物学变异可能较小，2000个基因足够
sc.pp.highly_variable_genes(
    adata_sub,
    layer="log1p_norm",
    batch_key="hvgs_batch", 
    n_top_genes=2000
)

adata_sub.X = adata_sub.layers["log1p_norm"].copy()

# 8. Regress out & Scale
print("Regressing out MT/Ribo...")
sc.pp.regress_out(adata_sub, ['pct_counts_mt', 'pct_counts_ribo'])

# 9. PCA
sc.pp.pca(adata_sub, svd_solver="arpack", use_highly_variable=True)

# 10. Clustering Loop
# 对于 Ttr 这种特定亚群，min_dist 可以设得小一点以观察精细结构
for min_dist in [0.4]:
    print(f"Running clustering with min_dist={min_dist}...")
    adata_md = adata_sub.copy()

    # BBKNN
    # 注意：如果 Ttr 细胞数非常少（例如几百个），n_pcs=30 可能太多，可以尝试 n_pcs=15 或 20
    n_pcs_val = 30 if adata_md.n_obs > 500 else 15
    sc.external.pp.bbknn(adata_md, batch_key="hvgs_batch", n_pcs=n_pcs_val)
    
    # UMAP
    sc.tl.umap(adata_md, min_dist=min_dist, random_state=4)

    # Leiden
    # Ttr 亚群内部异质性可能不高，分辨率不需要太高
    sc.tl.leiden(adata_md, key_added="leiden_res0_6", resolution=0.6)
    sc.tl.leiden(adata_md, key_added="leiden_res0_8", resolution=0.8)
    sc.tl.leiden(adata_md, key_added="leiden_res1", resolution=1.0)

    # Plotting
    plot_name = f"Ttr_Clonal_umapmd{min_dist}_cluster" 
    
    # 可以在图上把 clone_id 加上去看看（如果克隆不多的话），或者只看 sample
    sc.pl.umap(
        adata_md,
        color=["leiden_res0_6", "leiden_res0_8", "leiden_res1", "sample"],
        legend_loc="on data",
        save=f"_{plot_name}.png",
        show=False
    )

    # Saving
    output_fpath = f"RData/CXCL13Ttr_umapmd{min_dist}.h5ad"
    adata_md.write(output_fpath)
    print(f"Saved: {output_fpath}")

print("Ttr Clustering Analysis Complete.")
