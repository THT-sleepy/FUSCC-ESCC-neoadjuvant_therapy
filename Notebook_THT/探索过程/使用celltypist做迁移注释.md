# CellTypist迁移注释       (What)

* Dec 21, 2025                                 (When)
* liyi /data1/liyi/zhaoyue/FUSCC-ESCC-neoadjuvant_thrapy           (Where)
* 对T/CD8T做一下迁移注释 (Why)

### 导入模块
```python
import scanpy as sc
import celltypist
import time
import numpy as np
```

### 1 ref使用#1,是一个CD8T的单细胞数据

#### 导入我们的CD8T并进行标化
```python
#先把CD8T细胞都提取出来
adata=sc.read("RData/1128_final_escc120.h5ad")
t_cls=[
'c07_CD8_Tem/Teff_TNFSF9',
'c08_CD8_Tem/Teff_HSPA1B',
'c09_CD8_Tem/Teff_GNLY',
'c10_CD8_Tem/Teff_GZMK',
'c11_CD8_Tex_CXCL13',
'c12_CD8_Temra_FGFBP2',
'c13_CD8_IL7R',
'c14_Tprf_MKI67',]
adata_t=adata[adata.obs['minor_celltype'].isin(t_cls)].copy()
adata_t.X = adata_t.layers["soupX_counts"] # set adata.X to raw counts
sc.pp.normalize_total(adata_t, target_sum=10**4 ) # normalize to 10,000 counts per cell
sc.pp.log1p(adata_t) # log-transform
# make .X dense instead of sparse, for compatibility with celltypist:
adata_t.X = adata_t.X.toarray()
```

#### 导入参考数据集并进行标化
```python
adata_andreatta=sc.read("input/ref_TILAtlas_human_cd8t.h5ad") #一共是16k细胞,不用downsample
sc.pp.normalize_total(adata_andreatta, target_sum = 1e4)
sc.pp.log1p(adata_andreatta)
# adata_andreatta.obs['functional.cluster'].unique()
#Categories (9, object): ['CD8_Tex', 'CD8_Tpex', 'CD8_EffectorMemory', 'CD8_EarlyActiv', ...,
#                         'CD4_NaiveLike', 'Tfh', 'Th1', 'Treg']

```
#### 先快速得到一个粗糙的模型
```python
t_start = time.time()
model_fs = celltypist.train(adata_andreatta, 'functional.cluster', n_jobs = 10, max_iter = 5, use_SGD = True)
t_end = time.time()
print(f"Time elapsed: {t_end - t_start} seconds")
```

#### 用这个模型的前300基因作为特征基因(因为一共只有16k细胞，所以设高一点)
```python
gene_index = np.argpartition(np.abs(model_fs.classifier.coef_), -300, axis = 1)[:, -300:]
gene_index = np.unique(gene_index)
```

#### 得到最终的模型并保存
```python
t_start = time.time()
model = celltypist.train(adata_andreatta[:,gene_index], 'functional.cluster', check_expression = False, n_jobs = 10, max_iter = 100)
t_end = time.time()
print(f"Time elapsed: {(t_end - t_start)/60} minutes")
model.write('/home/liyi301/.celltypist/data/models/model_from_Andreatta_2021.pkl')
```

#### 做预测
```python
t_start = time.time()
predictions = celltypist.annotate(adata_t, model = '/home/liyi301/.celltypist/data/models/model_from_Andreatta_2021.pkl', majority_voting = True)
t_end = time.time()
print(f"Time elapsed: {t_end - t_start} seconds")
celltypist.dotplot(predictions, use_as_reference = 'minor_celltype', use_as_prediction = 'majority_voting',save="Andreatta_TA.png")
```
<img src="..\figures\CellTypist_dotplot_Andreatta_TA.png"><br>
结果还挺不错的,但就是说我们是否应该考虑把c10换成Tem/Teff呢？要的(我注释的时候以为KLRG1表达就不能定义为Tem,但实际上不是的)

* #1 Andreatta, M., Corria-Osorio, J., Müller, S. et al. Interpretation of T cell states from single-cell transcriptomics data using reference atlases. Nat Commun 12, 2965 (2021). https://doi.org/10.1038/s41467-021-23324-4

adata = sc.read_10x_mtx(
            "input/MD01-004_MANA0_4/filtered_feature_bc_matrix/",
            var_names='gene_symbols'
        )


df = pd.read_csv(csv_path)
target_barcodes = df['barcode'].astype(str).values
mask = adata.obs_names.isin(target_barcodes)
match_count = mask.sum()
print(f"CSV 中提供的 Barcode 数量: {len(target_barcodes)}")
print(f"在 adata 中成功匹配到的数量: {match_count}")

output_path = "RData/merged_mana_CD8T.h5ad"
os.makedirs(os.path.dirname(output_path), exist_ok=True)
print(f"\n正在保存至: {output_path} ...")
adata_cd8.write(output_path, compression="gzip")

selected_t_cell_genes = [
    # --- 核心身份与受体 (Identity & Receptors) ---
    'PDCD1',       # PD-1 (关键耗竭/激活标志)
    'CD58',        # LFA-3 (共刺激分子，CD2的配体)
    'CD151',       # Tetraspanin (调节T细胞活化)
    'CD302',       # C-type lectin receptor
    'TRGV4',       # TCR Gamma链
    'TRBJ1-1', 'TRBJ2-1', 'TRBJ2-6', # TCR Beta链连接区 (提示克隆扩增)
    'FCRLB',       # Fc Receptor-like
    'IFNLR1',      # 干扰素 Lambda 受体
    'TREM2',       # 触发受体 (通常在髓系，但在某些肿瘤T细胞中可见)
    'TLR9',        # Toll-like Receptor 9

    # --- 趋化因子与细胞因子 (Chemokines & Cytokines) ---
    'CXCR4',       # 关键趋化因子受体 (骨髓/淋巴归巢)
    'CCR4',        # 趋化因子受体 (常见于 Th2/Treg/皮肤归巢)
    'CCR9',        # 趋化因子受体 (肠道归巢)
    'CXCL2',       # 趋化因子 (招募中性粒细胞，但T细胞也可分泌)
    'IL36RN',      # 白介素36受体拮抗剂
    'RELT',        # TNFRSF19L (TNF受体家族)
    'TNFRSF14',    # (注：列表中未见，但有相关家族成员需留意)

    # --- 转录因子与表观遗传 (Transcription Factors & Epigenetics) ---
    'LEF1',        # 关键 TCF/LEF 家族 (标志 Naive/Stem-like 状态)
    'RUNX2',       # 参与 CD8+ T 细胞分化与效应功能
    'ZBTB20',      # 锌指蛋白转录因子
    'TET2',        # DNA 去甲基化酶 (T细胞克隆造血/突变热点)
    'SMYD3', 'SMYD1', # 组蛋白甲基转移酶
    'KDM5B',       # 组蛋白去甲基化酶 (需警惕可能是肿瘤来源，但也可调控免疫)
    'ELL2',        # 转录延伸因子 (浆细胞/T细胞分化)
    'TWIST1',      # 转录因子 (参与 Th1 细胞分化)
    'LMO2', 'LMO1',# 淋巴细胞发育相关转录调节因子

    # --- 信号转导与激酶 (Signaling & Kinases) ---
    'BTK',         # 布鲁顿酪氨酸激酶 (通常B细胞，但在某些T细胞亚群表达)
    'MAP3K1',      # MEKK1 (JNK/ERK 通路)
    'DUSP22',      # JNK 途径磷酸酶 (负调控T细胞活化)
    'DUSP8',       # 双特异性磷酸酶
    'RGS8',        # G蛋白信号调节因子
    'RHEX',        # 调节造血细胞表达蛋白
    'SKAP2',       # Src 激酶相关适配蛋白 (整合素信号)
    'STIM1',       # 钙离子通道调节 (T细胞活化关键)
    'PRKCZ',       # 蛋白激酶 C Zeta

    # --- 细胞周期与增殖 (Cell Cycle - 提示扩增状态) ---
    'KIF4A',       # 驱动蛋白 (常见于增殖 T 细胞)
    'CDC25C',      # 细胞周期调节
    'CDK9',        # 细胞周期依赖性激酶 (转录延伸)
    'CDK16',       # 细胞周期激酶
    'CDC14B',      # 磷酸酶
    'SPICE1',      # 有丝分裂/纺锤体相关
    'CCDC28B',     # 纤毛/中心体/周期相关
    'HUS1',        # DNA 损伤检查点
    'MDC1',        # DNA 损伤修复
    'PARP9', 'PARP15', # ADP-核糖聚合酶 (干扰素应答/DNA修复)

    # --- 干扰素应答与应激 (Interferon & Stress) ---
    'GBP4',        # 鸟苷酸结合蛋白 (干扰素诱导)
    'NCF2',        # NADPH 氧化酶复合物 (通常髓系，但涉及活性氧)
    'HSPA1A',      # 热休克蛋白 70
    'HSPE1',       # 热休克蛋白 10

    # --- 代谢与转运 (Metabolism) ---
    'SLC2A14',     # 葡萄糖转运蛋白 (GLUT14)
    'SLC25A4',     # 线粒体载体
    'SLC25A20',    # 肉碱/酰基肉碱转运
    'KHK',         # 酮己糖激酶 (果糖代谢)
    'NAMPT'        # (注：列表中看似无，但有类似代谢酶需留意)
]
