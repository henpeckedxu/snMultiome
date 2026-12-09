library(clustree)
library(RColorBrewer)
gex.combined.hicat <- readRDS('./processed_data/gex.combined.hicat.rds')
#test <- FindNeighbors(test, assay="RNA", reduction = "harmony", dims = 1:100)
gex.combined.hicat <- FindClusters(gex.combined.hicat, assay="RNA", graph.name= 'RNA_snn',resolution = seq(1,2,0.2),verbose=FALSE)

p1 <- clustree(gex.combined.hicat)
p1
