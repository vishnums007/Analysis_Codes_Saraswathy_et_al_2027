library(dplyr)
library(Seurat)
library(ggplot2)
library(patchwork)
library(sctransform)
library(harmony)
library(SeuratWrappers)
library(batchelor)
library(clustree)
plan("sequential")
options(future.globals.maxSize = 1000 * 1024^3)
options(java.parameters = "-Xmx24000m")


zebra<-readRDS("zebrafish_ES_complete_081826.rds")

reduction_meth<-"cca"
select_dims<- 50

reslist <- seq(0.1,2,by=0.1)
dir.create("cluster_res")

for (i in reslist){
  zebra<- FindClusters(zebra, resolution = i)
  path <- file.path("cluster_res",paste0("graph_resol_",i,".png"))
  DimPlot(zebra, reduction = paste0("umap.",reduction_meth), label=TRUE, pt.size = 1, repel = T)
  print(paste0("graph_resol_",i,".png"," plotted"))
  ggsave(path, width = 8, height =6,  dpi = 300)
}

clustree(zebra, prefix = "SCT_snn_res.")
ggsave("clustree_graph.pdf", width = 15, height =15,  dpi = 300)
