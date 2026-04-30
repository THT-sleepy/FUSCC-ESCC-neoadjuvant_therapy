######
#这个脚本主要就是用cytotrace2计算各亚群的绝对分化潜能(最小者可用于slingshot的最小值)
######

setwd("~/FUSCC-ESCC-neoadjuvant_thrapy/")
.libPaths(c('~/R/x86_64-pc-linux-gnu-library/4.4',
            '/refdir/Rlib',
            '/usr/local/lib/R/library',
            '~/R/x86_64-pc-linux-gnu-library/4.4'))

### loading pkgs
library(CytoTRACE2)

# load rds
data <- readRDS("RData/Tcell.rds") #这里实际上是CD8+T

# extract expression data
counts <- loadData_fromSeurat(data, 'counts') #这个函数是CytoTRACE2的函数
#expression_data <- data@assays$RNA@counts

# running CytoTRACE 2 main function - cytotrace2 - with default parameters
options(datatable.nomatch = NULL)
cytotrace2_result <- cytotrace2(counts, species = "human")
##save
write.table(cytotrace2_result,file = "RData/CD8T_cytotrace2_result.tsv",sep = "\t",row.names = F,quote = F)


# extract annotation data
annotation <- data@meta.data['minor_celltype']

# generate prediction and phenotype association plots with plotData function
plots <- plotData(cytotrace2_result = cytotrace2_result, 
                  annotation = annotation,
                  expression_data = counts
)


max_val <- max(counts)
