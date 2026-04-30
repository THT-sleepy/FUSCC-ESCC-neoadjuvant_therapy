# CellTypist迁移注释       (What)

### 导入模块
import scanpy as sc
import celltypist
import time
import numpy as np

#### 导入我们的CD8T并进行标化
#先把CD8T细胞都提取出来
adata_t=sc.read("RData/CD8T__umapmd0.4.h5ad")
adata_t.X = adata_t.layers["counts"] # set adata.X to raw counts
sc.pp.normalize_total(adata_t, target_sum=10**4 ) # normalize to 10,000 counts per cell
sc.pp.log1p(adata_t) # log-transform
# make .X dense instead of sparse, for compatibility with celltypist:
adata_t.X = adata_t.X.toarray()

#### 用Andreatta做预测
#t_start = time.time()
#predictions = celltypist.annotate(adata_t, model = '/home/data/t190513/.celltypist/data/models/model_from_Andreatta_2021.pkl', majority_voting = True)
#t_end = time.time()
#print(f"Time elapsed: {t_end - t_start} seconds")
#celltypist.dotplot(predictions, use_as_reference = 'leiden_res0_8', use_as_prediction = 'majority_voting',save="CD8Treanno_Andreatta_TA.png")

#### 用celltypits自带模型做预测
t_start = time.time()
predictions = celltypist.annotate(adata_t, model = '/home/data/t190513/.celltypist/data/models/Immune_All_Low.pkl', majority_voting = True)
t_end = time.time()
print(f"Time elapsed: {t_end - t_start} seconds")
celltypist.dotplot(predictions, use_as_reference = 'leiden_res0_8', use_as_prediction = 'majority_voting',save="CD8Treanno_ImmuneHighres_TA.png")

predictions_low_adata = predictions.to_adata()
adata_t.obs["celltypist_cell_label_fine"] = predictions_low_adata.obs.loc[ adata_t.obs.index, "majority_voting"]
adata_t.obs["celltypist_conf_score_fine"] = predictions_low_adata.obs.loc[adata_t.obs.index, "conf_score"]
sc.pl.umap(adata_t, color=["celltypist_cell_label_fine", "celltypist_conf_score_fine"], frameon=False, sort_order=False, wspace=1,save="celltypist_fine_CD8Treanno.png")
