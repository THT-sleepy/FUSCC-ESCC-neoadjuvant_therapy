#######
##这个脚本主要是用slingshot确定CD8T最可能的几条分化轨迹
##2026/2/24 THT
#######

## loading pkgs
suppressPackageStartupMessages({
  library(slingshot)
  library(SingleCellExperiment)
  library(qs)
  library(tidyverse)
  library(RColorBrewer)
  library(Seurat)
})

## loading data
data <- readRDS("RData/Tcell.rds")

## slingshot的输入是sce对象，因此需要先转成sce对象
# 在这里为了减少计算压力，我们把高变基因提取出来
data <- UpdateSeuratObject(data)
data <- NormalizeData(object = data, normalization.method = "LogNormalize", scale.factor = 10000)
data <- FindVariableFeatures(object = data, selection.method = "vst", nfeatures = 2000)
hvf_genes <- VariableFeatures(object = data)

counts <- data@assays$RNA@counts
counts <- counts[hvf_genes,]

sim <- SingleCellExperiment(assays = List(counts = counts)) 

# 将降维的结果添加到SingleCellExperiment对象中
umap <- as.matrix(data@meta.data[, c("minor_UMAP1", "minor_UMAP2")])
colnames(umap) <- c('UMAP-1', 'UMAP-2')
reducedDims(sim) <- SimpleList(UMAP = umap)

# metadata
meta = data@meta.data
# colData(sim)相当于meta.data，但他不是data.frame格式
# 所以需要分步赋予
colData(sim)$sampleId = meta$sample
colData(sim)$celltype = meta$minor_celltype

#可以先看一下
rd = umap
plot(rd, col = rgb(0,0,0,.5), pch=16, asp = 1)

### 以c08为起点
if(0){
## run 大概5-10min
sim <- slingshot(sim, 
                 clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                 reducedDim = 'UMAP',  
                 start.clus= "c08_CD8_Tem/Teff_HSPA1B",  # 选择起点
                 end.clus = NULL     # 这里我们不指定终点
)     
#colnames(colData(sim))
# [1] "sampleId"          "celltype"          "slingshot"        
# [4] "slingPseudotime_1" 

#head(colData(sim)[,3])

plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
legend("right",
       legend = "lineage1",
       col = unique(brewer.pal(6,"Set1")),
       inset=0.8,
       pch = 16)

summary(sim$slingPseudotime_2)
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
#  0.000   2.207   4.050   6.339  10.041  18.065    9446 

# 我们做一个绚丽的渐变色彩虹色
colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100) # 我们把这些颜色变成100个梯度，模拟渐变色
plotcol <- colors[cut(sim$slingPseudotime_1, breaks=100)] # 这里我们用cut函数把 lineage2 分割成100个区间，同一区间的细胞给与同一个颜色
plotcol[is.na(plotcol)] <- "lightgrey" # 不属于 lineage3 的点为NA，我们把他们变成灰色
plotcol

plot(reducedDims(sim)$UMAP, col = plotcol, pch=16, asp = 1)
lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
legend("right",
       legend = "lineage1",
       col = unique(brewer.pal(6,"Set1")),
       inset=0.8,
       pch = 16)
}

### 以c07为起点
if(0){
  ## run 大概5-10min
  sim <- slingshot(sim, 
                   clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                   reducedDim = 'UMAP',  
                   start.clus= "c07_CD8_Tem/Teff_TNFSF9",  # 选择起点
                   end.clus = NULL     # 这里我们不指定终点
  )     
  #colnames(colData(sim))
  
  #head(colData(sim)[,3])
  
  plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = paste0("lineage",1:2),
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
  
  summary(sim$slingPseudotime_2)
  #   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
  #  0.000   2.207   4.050   6.339  10.041  18.065    9446 
  
  # 我们做一个绚丽的渐变色彩虹色
  colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100) # 我们把这些颜色变成100个梯度，模拟渐变色
  plotcol <- colors[cut(sim$slingPseudotime_2, breaks=100)] # 这里我们用cut函数把 lineage2 分割成100个区间，同一区间的细胞给与同一个颜色
  plotcol[is.na(plotcol)] <- "lightgrey" # 不属于 lineage3 的点为NA，我们把他们变成灰色
  plotcol
  
  plot(reducedDims(sim)$UMAP, col = plotcol, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = paste0("lineage",1:2),
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
}

### 以c08为起点，c11为终点
if(0){
  ## run 大概5-10min
  sim <- slingshot(sim, 
                   clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                   reducedDim = 'UMAP',  
                   start.clus= "c08_CD8_Tem/Teff_HSPA1B",  # 选择起点
                   end.clus = 'c11_CD8_Tex_CXCL13'     # 这里我们不指定终点
  )     
  #colnames(colData(sim))
  
  #head(colData(sim)[,3])
  
  plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = paste0("lineage",1:3),
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
  
  summary(sim$slingPseudotime_2)
  #   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
  #  0.000   2.207   4.050   6.339  10.041  18.065    9446 
  
  # 我们做一个绚丽的渐变色彩虹色
  colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100) # 我们把这些颜色变成100个梯度，模拟渐变色
  plotcol <- colors[cut(sim$slingPseudotime_3, breaks=100)] # 这里我们用cut函数把 lineage2 分割成100个区间，同一区间的细胞给与同一个颜色
  plotcol[is.na(plotcol)] <- "lightgrey" # 不属于 lineage3 的点为NA，我们把他们变成灰色
  plotcol
  
  plot(reducedDims(sim)$UMAP, col = plotcol, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = paste0("lineage",1:3),
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
}

### 以c07为起点，c11为终点
if(0){
  ## run 大概5-10min
  sim <- slingshot(sim, 
                   clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                   reducedDim = 'UMAP',  
                   start.clus= "c07_CD8_Tem/Teff_TNFSF9",  # 选择起点
                   end.clus = 'c11_CD8_Tex_CXCL13'
  )     
  #colnames(colData(sim))
  
  #head(colData(sim)[,3])
  
  plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = paste0("lineage",1:3),
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
  
  summary(sim$slingPseudotime_2)
  #   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
  #  0.000   2.207   4.050   6.339  10.041  18.065    9446 
  
  # 我们做一个绚丽的渐变色彩虹色
  colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100) # 我们把这些颜色变成100个梯度，模拟渐变色
  plotcol <- colors[cut(sim$slingPseudotime_3, breaks=100)] # 这里我们用cut函数把 lineage2 分割成100个区间，同一区间的细胞给与同一个颜色
  plotcol[is.na(plotcol)] <- "lightgrey" # 不属于 lineage3 的点为NA，我们把他们变成灰色
  plotcol
  
  plot(reducedDims(sim)$UMAP, col = plotcol, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = paste0("lineage",1:3),
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
}
















### 前面结果不太理想，把tumor中的T细胞单独分析试一下
data_intumor <- subset(
  x = data,
  subset = sample_group != "pbmc_op"
)
## slingshot的输入是sce对象，因此需要先转成sce对象
# 在这里为了减少计算压力，我们把高变基因提取出来
data_intumor <- UpdateSeuratObject(data_intumor)
data_intumor <- NormalizeData(object = data_intumor, normalization.method = "LogNormalize", scale.factor = 10000)
data_intumor <- FindVariableFeatures(object = data_intumor, selection.method = "vst", nfeatures = 2000)
hvf_genes <- VariableFeatures(object = data_intumor)

counts <- data_intumor@assays$RNA@counts
counts <- counts[hvf_genes,]

sim <- SingleCellExperiment(assays = List(counts = counts)) 

# 将降维的结果添加到SingleCellExperiment对象中
umap <- as.matrix(data_intumor@meta.data[, c("minor_UMAP1", "minor_UMAP2")])
colnames(umap) <- c('UMAP-1', 'UMAP-2')
reducedDims(sim) <- SimpleList(UMAP = umap)

# metadata
meta = data_intumor@meta.data
# colData(sim)相当于meta.data，但他不是data.frame格式
# 所以需要分步赋予
colData(sim)$sampleId = meta$sample
colData(sim)$celltype = meta$minor_celltype

#可以先看一下
rd = umap
plot(rd, col = rgb(0,0,0,.5), pch=16, asp = 1)

### 以c08为起点
if(0){
  ## run 大概5-10min
  sim <- slingshot(sim, 
                   clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                   reducedDim = 'UMAP',  
                   start.clus= "c08_CD8_Tem/Teff_HSPA1B",  # 选择起点
                   end.clus = NULL     # 这里我们不指定终点
  )     
  #colnames(colData(sim))
  # [1] "sampleId"          "celltype"          "slingshot"        
  # [4] "slingPseudotime_1" 
  
  #head(colData(sim)[,3])
  
  plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = "lineage1",
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
  
  summary(sim$slingPseudotime_2)
  #   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
  #  0.000   2.207   4.050   6.339  10.041  18.065    9446 
  
  # 我们做一个绚丽的渐变色彩虹色
  colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100) # 我们把这些颜色变成100个梯度，模拟渐变色
  plotcol <- colors[cut(sim$slingPseudotime_1, breaks=100)] # 这里我们用cut函数把 lineage2 分割成100个区间，同一区间的细胞给与同一个颜色
  plotcol[is.na(plotcol)] <- "lightgrey" # 不属于 lineage3 的点为NA，我们把他们变成灰色
  plotcol
  
  plot(reducedDims(sim)$UMAP, col = plotcol, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = "lineage1",
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
}

### 以c08为起点,c11为终点
if(0){
  ## run 大概5-10min
  sim <- slingshot(sim, 
                   clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                   reducedDim = 'UMAP',  
                   start.clus= "c11_CD8_Tex_CXCL13",  # 选择起点
                   end.clus = NULL     # 这里我们不指定终点
  )     
  #colnames(colData(sim))
  # [1] "sampleId"          "celltype"          "slingshot"        
  # [4] "slingPseudotime_1" 
  
  #head(colData(sim)[,3])
  
  plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = "lineage1",
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
  
  summary(sim$slingPseudotime_2)
  #   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
  #  0.000   2.207   4.050   6.339  10.041  18.065    9446 
  
  # 我们做一个绚丽的渐变色彩虹色
  colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100) # 我们把这些颜色变成100个梯度，模拟渐变色
  plotcol <- colors[cut(sim$slingPseudotime_1, breaks=100)] # 这里我们用cut函数把 lineage2 分割成100个区间，同一区间的细胞给与同一个颜色
  plotcol[is.na(plotcol)] <- "lightgrey" # 不属于 lineage3 的点为NA，我们把他们变成灰色
  plotcol
  
  plot(reducedDims(sim)$UMAP, col = plotcol, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = "lineage1",
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
}

### 以c07为起点
if(0){
  ## run 大概5-10min
  sim <- slingshot(sim, 
                   clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                   reducedDim = 'UMAP',  
                   start.clus= "c07_CD8_Tem/Teff_TNFSF9",  # 选择起点
                   end.clus = NULL     # 这里我们不指定终点
  )     
  #colnames(colData(sim))
  # [1] "sampleId"          "celltype"          "slingshot"        
  # [4] "slingPseudotime_1" 
  
  #head(colData(sim)[,3])
  
  plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = "lineage1",
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
  
  summary(sim$slingPseudotime_2)
  #   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
  #  0.000   2.207   4.050   6.339  10.041  18.065    9446 
  
  # 我们做一个绚丽的渐变色彩虹色
  colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100) # 我们把这些颜色变成100个梯度，模拟渐变色
  plotcol <- colors[cut(sim$slingPseudotime_1, breaks=100)] # 这里我们用cut函数把 lineage2 分割成100个区间，同一区间的细胞给与同一个颜色
  plotcol[is.na(plotcol)] <- "lightgrey" # 不属于 lineage3 的点为NA，我们把他们变成灰色
  plotcol
  
  plot(reducedDims(sim)$UMAP, col = plotcol, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = "lineage1",
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
}

### 以c07为起点,c11为终点
if(0){
  ## run 大概5-10min
  sim <- slingshot(sim, 
                   clusterLabels = 'celltype',  # 选择colData中细胞注释的列名
                   reducedDim = 'UMAP',  
                   start.clus= "c07_CD8_Tem/Teff_TNFSF9",  # 选择起点
                   end.clus = "c11_CD8_Tex_CXCL13"     # 这里我们不指定终点
  )     
  #colnames(colData(sim))
  # [1] "sampleId"          "celltype"          "slingshot"        
  # [4] "slingPseudotime_1" 
  
  #head(colData(sim)[,3])
  
  plot(reducedDims(sim)$UMAP, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = "lineage1",
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
  
  summary(sim$slingPseudotime_2)
  #   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
  #  0.000   2.207   4.050   6.339  10.041  18.065    9446 
  
  # 我们做一个绚丽的渐变色彩虹色
  colors <- colorRampPalette(brewer.pal(11,'Spectral')[-6])(100) # 我们把这些颜色变成100个梯度，模拟渐变色
  plotcol <- colors[cut(sim$slingPseudotime_1, breaks=100)] # 这里我们用cut函数把 lineage2 分割成100个区间，同一区间的细胞给与同一个颜色
  plotcol[is.na(plotcol)] <- "lightgrey" # 不属于 lineage3 的点为NA，我们把他们变成灰色
  plotcol
  
  plot(reducedDims(sim)$UMAP, col = plotcol, pch=16, asp = 1)
  lines(SlingshotDataSet(sim), lwd=2, col=brewer.pal(9,"Set1"))
  legend("right",
         legend = "lineage1",
         col = unique(brewer.pal(6,"Set1")),
         inset=0.8,
         pch = 16)
}
