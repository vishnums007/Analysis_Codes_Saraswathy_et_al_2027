library(dplyr)
library(Seurat)
library(ggplot2)
library(patchwork)
library(sctransform)
library(harmony)
library(SeuratWrappers)
library(batchelor)
library(future)
plan("sequential")
options(future.globals.maxSize = 1000 * 1024^3)
options(java.parameters = "-Xmx24000m")

data_list<-readRDS("zebrafish_SC_ES_Doublet_Removed_datatsets_s3.rds")
#preprocessing each dataset before integration. We will perform SCTransform

data_list<-lapply(data_list, function(x){
  x<-NormalizeData(x)
  x<-FindVariableFeatures(x,nfeatures = 4000)
  return(x)
})

data_list<-lapply(data_list, function(x){
  x<-SCTransform(x)
  x<-RunPCA(x,npcs=50)
  return(x)
})

###In seurat V5, the integration happens between layers. So,we first have to merge dataset and proceed with
### different methods of integration
zebra.combined <- merge(x = data_list[[1]], y = data_list[2:length(data_list)])
zebra.combined <- SCTransform(zebra.combined, vst.flavor = "v2")
zebra.combined <- RunPCA(zebra.combined, npcs = 50, verbose = TRUE)

##Now we will try different integration methods and save those inside the object itself.
##Thereby, you can run clusteres, umap in each integration method and check which method has the 
##best overlap between datasets and replications

zebra.combined<- IntegrateLayers(object = zebra.combined, method = CCAIntegration, orig.reduction = "pca",
                       new.reduction = "integrated.cca", normalization.method = "SCT",verbose = FALSE)

zebra.combined<- IntegrateLayers(object = zebra.combined, method = RPCAIntegration, orig.reduction = "pca",
                                 new.reduction = "integrated.rpca", normalization.method = "SCT",verbose = FALSE)

zebra.combined<- IntegrateLayers(object = zebra.combined, method = HarmonyIntegration, orig.reduction = "pca",
                                 new.reduction = "harmony", normalization.method = "SCT",verbose = FALSE)

###Add the variables Condition, Timepoint and Replicate to the metadata
metad<- zebra.combined@meta.data
origid<-metad$orig.ident
split_list <- strsplit(origid, "_")
metad$Condition <- sapply(split_list, function(x) x[1])
metad$Timepoint <- sapply(split_list, function(x) x[2])
metad$Replicate <- sapply(split_list, function(x) x[3])
zebra.combined@meta.data<-metad
write.csv(zebra.combined@meta.data,"metadata.csv")

##Now to test which integration works best in our case, we will make several umap plots and compare 
## their integration efficiency. For that we will just use a standard cluster resolution of 0.8

##CCAIntegration
zebra.combined<-FindNeighbors(zebra.combined, reduction = "integrated.cca", dims = 1:50)
zebra.combined<-FindClusters(zebra.combined, resolution = 0.8, cluster.name = "cca_clusters")
zebra.combined<-RunUMAP(zebra.combined, reduction = "integrated.cca",dims = 1:50, reduction.name = "umap.cca")
p1 <- DimPlot(zebra.combined, reduction = "umap.cca", group.by = c("orig.ident", "Timepoint",
                                                          "Condition","Replicate","cca_clusters"), combine = FALSE, label.size = 2)

##RPCAIntegration
zebra.combined<-FindNeighbors(zebra.combined, reduction = "integrated.rpca", dims = 1:50)
zebra.combined<-FindClusters(zebra.combined, resolution = 0.8, cluster.name = "rpca_clusters")
zebra.combined<-RunUMAP(zebra.combined, reduction = "integrated.rpca",dims = 1:50, reduction.name = "umap.rpca")
p2 <- DimPlot(zebra.combined, reduction = "umap.rpca", group.by = c("orig.ident", "Timepoint",
                                                           "Condition","Replicate","rpca_clusters"), combine = FALSE, label.size = 2)

##Harmony
zebra.combined<-FindNeighbors(zebra.combined, reduction = "harmony", dims = 1:50)
zebra.combined<-FindClusters(zebra.combined, resolution = 0.8, cluster.name = "harmony_clusters")
zebra.combined<-RunUMAP(zebra.combined, reduction = "harmony",dims = 1:50, reduction.name = "umap.harmony")
p3 <- DimPlot(zebra.combined, reduction = "umap.harmony", group.by = c("orig.ident", "Timepoint",
                                                              "Condition","Replicate","harmony_clusters"), combine = FALSE, label.size = 2)

wrap_plots(c(p1, p2,p3), ncol = 3, byrow = F)
ggsave("umap_integration_comparison.pdf", width = 20, height = 20)


p1 <- DimPlot(zebra.combined, reduction = "umap.cca", group.by = c("cca_clusters"),split.by = "Timepoint", combine = FALSE, label.size = 2)
p2 <- DimPlot(zebra.combined, reduction = "umap.rpca", group.by = c("rpca_clusters"),split.by = "Timepoint", combine = FALSE, label.size = 2)
p3 <- DimPlot(zebra.combined, reduction = "umap.harmony", group.by = c("harmony_clusters"),split.by = "Timepoint", combine = FALSE, label.size = 2)
wrap_plots(c(p1, p2,p3), ncol = 1, byrow = T)
ggsave("umap_integration_comparison_clusters_timepoint.pdf", width = 15, height = 20)


p1 <- DimPlot(zebra.combined, reduction = "umap.cca", group.by = c("Condition"),split.by = "Timepoint", combine = FALSE, label.size = 2)
p2 <- DimPlot(zebra.combined, reduction = "umap.rpca", group.by = c("Condition"),split.by = "Timepoint", combine = FALSE, label.size = 2)
p3 <- DimPlot(zebra.combined, reduction = "umap.harmony", group.by = c("Condition"),split.by = "Timepoint", combine = FALSE, label.size = 2)
wrap_plots(c(p1, p2,p3), ncol = 1, byrow = T)
ggsave("umap_integration_comparison_condition_timepoint.pdf", width = 15, height = 20)

p1 <- DimPlot(zebra.combined, reduction = "umap.cca", group.by = c("Replicate"),split.by = "Timepoint", combine = FALSE, label.size = 2)
p2 <- DimPlot(zebra.combined, reduction = "umap.rpca", group.by = c("Replicate"),split.by = "Timepoint", combine = FALSE, label.size = 2)
p3 <- DimPlot(zebra.combined, reduction = "umap.harmony", group.by = c("Replicate"),split.by = "Timepoint", combine = FALSE, label.size = 2)
wrap_plots(c(p1, p2,p3), ncol = 1, byrow = T)
ggsave("umap_integration_comparison_replicate_timepoint.pdf", width = 15, height = 20)



saveRDS(zebra.combined, file="zebrafish_ES_complete_081826.rds")
