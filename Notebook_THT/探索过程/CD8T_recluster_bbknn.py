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


# 1. 取出所有CD8T 细胞（不再剔除细胞数小于10的样本）
adata_subset = adata[
    (adata.obs['minor_celltype'].str.contains('CD8'))
].copy()
# 2. 去掉不相关基因
prefix_pattern = "^(LINC|ENSG|HSP)"
stress_genes = [
    "FOS", "CXCL2", "ZFP36", "FOSB", "DUSP1", "ATF3", "CXCL8", "NR4A1", 
    "CXCL3", "PPP1R15A", "JUNB", "EGR1", "HSPA1A", "HSPA1B", "SOCS3", 
    "KLF6", "JUN", "IER2", "CXCL1", "NFKBIA", "HSPA6", "DNAJB1", "IER3", 
    "CCNL1", "MTRNR2L2", "IER5", "ID1", "CEBPD", "KRT16A", "CYR61", 
    "DEPP1", "CLDN4", "IRF1", "DUSP2", "BTG2", "PLAUR", "MAFF", "KLF4", 
    "PHLDA2", "TNFAIP3","DNAJA1","HIKESHI","P4HB","UBA52","MAPK1","RPA2","RPA3","TNRC6A","TNRC6B","TNRC6C","NUP210","RBX1","UBB","UBC","CREBBP","ETS1","LAMTOR1","EED","LAMTOR2","HSP90AA1","RBBP4","LAMTOR4","LAMTOR5","PSMB10","CDKN1A","ANAPC11","PSMA1","ATG4D","PSMA2","WIPI2","PSMA3","TFDP2","PSMA4","ATM","CYCS","PSMA5","WDR45","ANAPC16","PSMA6","EHMT1","PSMA7","EHMT2","TERF1","PSMC1","ATR","PSMC3","SOD1","PSMC4","PSMC5","PSMC6","PSME1","ATG3","NCF1","PSME2","ATG5","CHMP2A","CHMP2B","GSK3B","RPS19BP1","TPR","MDM4","ELOB","CDC26","ELOC","ST13","RPS6KA1","EEF1A1","RPS6KA3","CHMP4A","DNAJB1","CAMK2G","RPS27A","TXN2","PRDX1","PRDX2","DNAJB6","FKBP4","PRDX3","MAP2K3","MTMR14","ATG12","PRDX5","RHEB","PRDX6","GSTP1","ATG14","RELA","GPX1","VHL","HSPA1A","UBE2D1","TERF2IP","HSPA1B","UBE2D2","TXN","UBE2D3","HSPH1","CYBA","CDK4","HSF1","CDK6","MAPKAPK3","CITED2","MAP1LC3B","PSMD12","HIF1A","HMGA1","PSMD13","MINK1","PSMD14","HSP90AB1","PTGES3","CXCL8","HSBP1","NFKB1","UVRAG","CAT","PSMB1","CDKN2C","PSMB2","CDKN2D","FOS","PSMB3","CCS","JUN","GABARAPL1","GABARAPL2","PSMB6","KDM6B","PSMB8","PSMD2","TNIK","PSMB9","PSMD3","RANBP2","ATOX1","SEM1","PSMD6","GABARAP","PSMD7","PSMF1","CHMP3","STAT3","PSMD8","TINF2","PSMD9","CHMP7","CCAR2","HSPA4","YWHAE","BAG1","HSPA5","HSPA6","BAG3","DYNLL1","HSPA8","RB1CC1","BAG5","ANAPC5","DYNLL2","VCP","DNAJC2","CABIN1","CEBPB"
]

# 3. 分别判断基因是否符合上述两个条件
is_prefix_match = adata_subset.var_names.str.match(prefix_pattern)
is_stress_gene = adata_subset.var_names.isin(stress_genes)

# 4. 我们要保留的基因，必须是“既不符合前缀规则，又不在应激列表里”的基因
# 此时 MT、RPS、RPL 开头的基因因为没有被匹配到，就会被安全地保留下来
genes_to_keep = ~(is_prefix_match | is_stress_gene)

# 5. 过滤并生成新的子集
adata_sub = adata_subset[:, genes_to_keep].copy()
# 【核心修改】：创建影子批次列用于 Feature Selection
# 统计各样本细胞数
sample_counts = adata_sub.obs['sample'].value_counts()
# 将细胞数少于10个的样本名标记为 "Small_Batch"
small_samples = sample_counts[sample_counts < 10].index
adata_sub.obs['hvgs_batch'] = adata_sub.obs['sample'].astype(str)
adata_sub.obs.loc[adata_sub.obs['hvgs_batch'].isin(small_samples), 'hvgs_batch'] = 'Small_Batch'

# 重新normalize和feature selection
adata_sub.X = adata_sub.layers["counts"].copy()
scales_counts = sc.pp.normalize_total(adata_sub, target_sum=None, inplace=False)
adata_sub.layers["log1p_norm"] = sc.pp.log1p(scales_counts["X"])

## 计算质控参数
# mitochondrial genes
adata_sub.var["mt"] = adata_sub.var_names.str.startswith("MT-")
# ribosomal genes
adata_sub.var["ribo"] = adata_sub.var_names.str.startswith(("RPS", "RPL"))
# hemoglobin genes.
adata_sub.var["hb"] = adata_sub.var_names.str.contains("^HB[^(P)]")

sc.pp.calculate_qc_metrics(
    adata_sub, qc_vars=["mt", "ribo", "hb"], inplace=True, percent_top=[20], log1p=True
)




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
for min_dist in [0.4]:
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
    plot_name = f"CD8T_umapmd{min_dist}_cluster" # 去掉.png，sc.pl.umap会自动加
    sc.pl.umap(
        adata_md,
        color=["leiden_res0_6", "leiden_res0_8", "leiden_res1", "sample"],
        legend_loc="on data",
        save=f"_{plot_name}.png",
        show=False
    )

    # 保存AnnData对象
    output_fpath = f"RData/CD8T__umapmd{min_dist}.h5ad"
    adata_md.write(output_fpath)
