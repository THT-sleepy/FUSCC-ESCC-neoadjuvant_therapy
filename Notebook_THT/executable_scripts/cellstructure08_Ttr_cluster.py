import scanpy as sc
import pandas as pd
import numpy as np

sc.settings.verbosity = 0
sc.settings.set_figure_params(dpi=300, facecolor="white", frameon=False)
sc.settings.figdir = "plots"
sc.settings.autoshow = False

adata = sc.read("RData/1128_final_escc120.h5ad") 
df_Ttr = pd.read_csv("input/tumorTtr_cellids.csv", sep=",")
ttr_map = dict(zip(df_Ttr["cell_id"], df_Ttr["Ttr"]))
adata.obs["Ttr"] = adata.obs.index.map(ttr_map)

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

# 3
specific_genes = ['MALAT1', 'FOS', 'FOSB', 'ATF3', 'JUN', 'JUNB']
prefix_pattern = "^(LINC|ENSG|RPS|RPL|HSP)"
mask_specific = adata_sub.var_names.isin(specific_genes)
mask_prefix = adata_sub.var_names.str.contains(prefix_pattern, regex=True)
genes_to_remove = mask_specific | mask_prefix
adata_sub = adata_sub[:, ~genes_to_remove].copy()

# 使用 hvgs_batch 进行高变基因筛选，保证每个 batch 都有足够细胞
sc.pp.highly_variable_genes(
    adata_sub, 
    layer="log1p_norm",
    batch_key="hvgs_batch",  # 关键点：这里用处理过的 batch
    n_top_genes=2000
)

# 手动设置耗竭基因为高变基因集
manual_genes = ["HAVCR2","ENTPD1","LAYN","LAG3","PDCD1","TIGIT","CTLA4"]

exist_genes = [g for g in manual_genes if g in adata_sub.var_names]

not_hvg_before = adata_sub.var.loc[exist_genes, 'highly_variable'] == False
print(f"原本未被选为高变，现在强制加入的基因: {not_hvg_before[not_hvg_before].index.tolist()}")

adata_sub.var.loc[exist_genes, 'highly_variable'] = True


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
    sc.external.pp.bbknn(adata_md, batch_key="hvgs_batch", n_pcs=30)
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
