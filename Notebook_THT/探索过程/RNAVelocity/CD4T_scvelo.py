import scvelo as scv
import scanpy as sc
import anndata as ad
import numpy as np
import os
import matplotlib.pyplot as plt
import glob
ad.settings.allow_write_nullable_strings = True

# ============================================================
# 1. 读取每个样本的 loom 并清理 barcode
# ============================================================
sample_names = ["PDD_op_2284071",
"ZHM_op_2301356",
"MHY_pbmc_op_2268689",
"QBG_preC2_2300416",
"LGZ_op_2300309",
"WJJ_pbmc_op_2285056",
"ZHM_preC1_2301356",
"YXY_preC2_2282374",
"CDZ_preC2_2282421",
"XJZ_preC1_2296878",
"XZM_pbmc_op_2285332",
"GZP_preC2_2271757",
"YLB_preC2_2277686",
"HJJ_preC1_2297052",
"HJJ_op_2297052",
"ZMZ_preC2_2267536",
"WYH_preC2_2296283",
"WJJ_preC2_2285056",
"LGZ_pbmc_op_2300309",
"MHY_preC2_2268689",
"WJJ_op_2285056",
"WJJ_preC1_2285056",
"DJZ_preC1_2301100",
"XDQ_preC1_2286869",
"HLN_preC1_2295618",
"WKD_op_2274363",
"XSY_op_2308306",
"LDS_preC2_2304172",
"GHC_preC1_2297515",
"YXY_pbmc_op_2282374",
"TWH_op_2280553",
"ZJM_op_2306458",
"WXY_preC1_2295902",
"CJC_op_2274041",
"LEG_pbmc_op_2282331",
"WDY_preC2_2302792",
"WXY_preC2_2295902",
"CJC_preC1_2274041",
"GHC_op_2297515",
"LDS_op_2304172",
"PDD_preC1_2284071",
"WDY_pbmc_op_2302792",
"SZR_preC1_2279307",
"OBC_op_2292682",
"LDL_preC1_2266790",
"LGZ_preC1_2300309",
"WDY_op_2302792",
"YLB_op_2277686",
"YLY_op_2282682",
"LYG_preC2_2290266",
"XZM_preC2_2285332",
"YXY_op_2282374",
"SML_pbmc_op_2290669",
"GHC_pbmc_op_2297515",
"LCL_preC1_2284745",
"ZHM_preC2_2301356",
"PLR_pbmc_op_2269964",
"CJC_pbmc_op_2274041",
"SML_preC2_2290669",
"PLR_preC2_2269964",
"DJZ_op_2301100",
"GZP_op_2271757",
"HLN_op_2295618",
"ZJM_preC2_2306458",
"WXY_op_2295902",
"DJZ_pbmc_op_2301100",
"YLB_pbmc_op_2277686",
"XDQ_op_2286869",
"ZJM_pbmc_op_2306458",
"XZM_op_2285332",
"PDD_pbmc_op_2284071",
"preC1_2291490",
"CDZ_pbmc_op_2282421",
"YXY_preC1_2282374",
"LYG_preC1_2290266",
"CDZ_op_2282421",
"OBC_pbmc_op_2292682",
"ZMZ_op_2267536",
"THX_op_2293786",
"XSY_preC1_2308306",
"WXY_pbmc_op_2295902",
"LDS_preC1_2304172",
"ZJM_preC1_2306458",
"DJZ_preC2_2301100",
"ZMZ_pbmc_op_2267536",
"THX_preC2_2293786",
"PLR_preC1_2269964",
"WKD_preC1_2274363",
"HLC_op_2306665",
"SML_op_2290669",
"SZR_pbmc_op_2279307",
"LGZ_preC2_2300309",
"GZP_preC1_2271757",
"MHY_preC1_2268689",
"XDQ_preC2_2286869",
"LDS_pbmc_op_2304172",
"YLY_pbmc_op_2282682",
"THX_pbmc_op_2293786",
"OBC_preC2_2292682",
"XZM_preC1_2285332",
"LEG_preC2_2282331",
"WYH_preC1_2296283",
"LCL_preC2_2284745",
"PDD_preC2_2284071",
"THX_preC1_2293786",
"GHC_preC2_2297515",
"ZMZ_preC1_2267536",
"HLN_preC2_2295618",
"LEG_op_2282331",
"GZP_pbmc_op_2271757",
"QBG_preC1_2300416",
"YLB_preC1_2277686",
"XSY_preC2_2308306",
"XDQ_pbmc_op_2286869",
"MQW_preC1_2268090",
"XSY_pbmc_op_2308306",
"WDY_preC1_2302792",
"SML_preC1_2290669",
"LYG_op_2290266",
"MHY_op_2268689",
]  # 你的样本名
loom_dir = "velocyto_output/"

adatas = []
for sample in sample_names:
    ## 读取loom文件
    loom_files = glob.glob(os.path.join("velocyto_output", sample, "*.loom"))

    if len(loom_files) == 0:
        print(f"⚠️ 跳过 {sample}：未找到 .loom 文件")
        continue
    elif len(loom_files) > 1:
        print(f"⚠️ {sample} 有多个 loom 文件，使用第一个: {loom_files[0]}")

    ldata = sc.read(loom_files[0], cache=True)

    # 清理 barcode：去掉 loom 特有的前后缀
    # loom 格式通常是 "samplename:ACGTACGTACGTACGT x"
    ldata.obs_names = [
        bc.split(":")[1].replace("x", "") for bc in ldata.obs_names
    ]

    # 【关键】加上样本前缀，与你整合 adata 的命名规则保持一致
    # 假设你整合后的 barcode 是 "sample1_ACGTACGT-1"
    ldata.obs_names = [f"{sample}_{bc}-1" for bc in ldata.obs_names]

    # 去重基因名（loom 偶尔有重复基因）
    ldata.var_names_make_unique()

    adatas.append(ldata)

# ============================================================
# 2. 合并所有样本的 loom
# ============================================================
ldata_merged = ad.concat(adatas, join="outer", index_unique=None)
print(f"合并后 loom 细胞数: {ldata_merged.n_obs}")

# ============================================================
# 3. 读取你已经注释好的整合 adata
# ============================================================
adata = sc.read_h5ad("1128_final_escc120_slim.h5ad")
print(f"注释 adata 细胞数: {adata.n_obs}")

# 先看看原始 barcode 和 sample 列长什么样
print("原始 barcode 示例:", adata.obs_names[:5].tolist())
print("sample 列示例:", adata.obs['sample'][:5].tolist())

# ============================================================
# 改造 barcode：sample_核苷酸序列-1
# ============================================================
# 备份原始 barcode（以防需要追溯）
adata.obs['original_barcode'] = adata.obs_names

# 取核苷酸部分（split('-')[0] 自动去掉 -1 及之后的去重后缀 -1-1）
nucleotide = [bc.split('-')[0] for bc in adata.obs_names]

# sample 列的值
samples = adata.obs['sample'].astype(str).values

# 拼接成 sample_ACGTACGT-1
new_names = [f"{s}_{bc}-1" for s, bc in zip(samples, nucleotide)]

adata.obs_names = new_names

# ============================================================
# 验证
# ============================================================
print("\n改造后 barcode 示例:", adata.obs_names[:5].tolist())
print(f"是否全部唯一: {adata.obs_names.is_unique}")
print(f"唯一 barcode 数 / 总细胞数: {adata.obs_names.nunique()} / {adata.n_obs}")

# ============================================================
# 4. 检查 barcode 是否匹配（最重要的一步！）
# ============================================================
common = set(adata.obs_names) & set(ldata_merged.obs_names)
print(f"匹配上的细胞数: {len(common)}")
# 如果这里是 0 或很少，说明 barcode 格式没对齐，回到第 1 步调整

# ============================================================
# 5. 用 scv.utils.merge 合并（会自动按 barcode 取交集）
# ============================================================
adata = scv.utils.merge(adata, ldata_merged)
print(f"合并后用于 velocity 的细胞数: {adata.n_obs}")

adata.write_h5ad("120sample_gex_velocity_merged.h5ad", compression="gzip")

# ============================================================
# 1. 从整合好 spliced/unspliced 的 adata 中取出 CD4T
#    （注意：这个 adata 必须已经 merge 了 loom 信息）
# ============================================================
adata_cd4 = adata[adata.obs['minor_celltype'].str.contains('CD4',na=False)].copy()
print(f"CD4T 细胞数: {adata_cd4.n_obs}")

# CD4 亚群重命名映射
cd4_rename = {
    "c01_CD4_Tn_TCF7":    "CD4_c01_Tn_TCF7",
    "c02_CD4_Tcm_S1PR1":  "CD4_c02_Tcm_S1PR1",
    "c03_CD4_Tcm_ANXA1":  "CD4_c03_Tcm_ANXA1",
    "c04_CD4_Tem_NR4A1":  "CD4_c04_Tem_NR4A1",
    "c05_CD4_Treg_FOXP3": "CD4_c05_Treg_FOXP3",
    "c06_CD4_TOX":        "CD4_c06_T_TOX",
}

# 执行亚群名称替换（没在映射里的值保持不变）
adata_cd4.obs['minor_celltype'] = (
    adata_cd4.obs['minor_celltype'].astype(str).replace(cd4_rename).astype('category')
)

# ============================================================
# 2. 【关键】在子集上重新跑完整流程
# ============================================================
# 重新归一化和筛 HVG（基于 CD4T 自己的变异）
scv.pp.filter_and_normalize(adata_cd4, min_shared_counts=20, n_top_genes=2000)

# 重新算 PCA 和邻居（基于 CD4T 自己的结构）
scv.pp.moments(adata_cd4, n_pcs=30, n_neighbors=30)

# 重新算 velocity
scv.tl.recover_dynamics(adata_cd4, n_jobs=8)   #先用stochastic快速跑，没问题再换成 dynamical model
scv.tl.velocity(adata_cd4, mode='dynamical')
scv.tl.velocity_graph(adata_cd4)

# ============================================================
# 3'. 用已有的 minor_umap 坐标，不重新算 UMAP
# ============================================================
# 把 minor_umap1 / minor_umap2 组装成 obsm（scvelo 要求 X_<basis> 格式）
adata_cd4.obsm['X_minorumap'] = adata_cd4.obs[['minor_UMAP1', 'minor_UMAP2']].values.astype(float)

# ============================================================
# 4. 画箭头图
# ============================================================
scv.pl.velocity_embedding_stream(
    adata_cd4,
    basis='minorumap',
    color='minor_celltype',
    save='plots/velocity_CD4T_stream.png'
)