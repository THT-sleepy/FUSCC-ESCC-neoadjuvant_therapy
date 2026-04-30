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

adata = sc.read("RData/1128_final_escc120_slim.h5ad")


# 1. 取出所有瘤内CD8T 细胞（不再剔除细胞数小于10的样本）
adata_subset = adata[
    (adata.obs['minor_celltype'].str.contains('CD8')) & 
    (adata.obs['sample_group'].isin(['pre', 'op']))
].copy()
# 去掉不相关基因
prefix_pattern = "^(LINC|ENSG|MT|RPS|RPL)"
genes_to_keep = ~adata_subset.var_names.str.match(prefix_pattern)
adata_sub = adata_subset[:, genes_to_keep].copy()

# 【核心修改】：创建影子批次列用于 Feature Selection
# 统计各样本细胞数
sample_counts = adata_sub.obs['sample'].value_counts()
# 将细胞数少于10个的样本名标记为 "Small_Batch"
small_samples = sample_counts[sample_counts < 10].index
adata_sub.obs['hvgs_batch'] = adata_sub.obs['sample'].astype(str)
adata_sub.obs.loc[adata_sub.obs['hvgs_batch'].isin(small_samples), 'hvgs_batch'] = 'Small_Batch'

# 2. 重新normalize和feature selection
adata_sub.X = adata_sub.layers["counts"].copy()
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
    plot_name = f"tCD8T_umapmd{min_dist}_cluster" # 去掉.png，sc.pl.umap会自动加
    sc.pl.umap(
        adata_md,
        color=["leiden_res0_6", "leiden_res0_8", "leiden_res1", "sample"],
        legend_loc="on data",
        save=f"_{plot_name}.png",
        show=False
    )

    # 保存AnnData对象
    output_fpath = f"RData/tCD8T__umapmd{min_dist}.h5ad"
    adata_md.write(output_fpath)
