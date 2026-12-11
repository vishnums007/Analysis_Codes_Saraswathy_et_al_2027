library(dplyr)
library(Seurat)
library(ggplot2)
library(patchwork)
library(scCustomize)
library(Signac)
library(GenomicRanges)
library(AnnotationHub)
library(GenomeInfoDb)
library(reticulate)
library(harmony)

options(future.globals.maxSize = 16000 * 1024^2)
options(java.parameters = "-Xmx24000m")
multiome.combined<-readRDS(file = "Neuron_Zebrafish_Multiome_complete_080826.rds")

#merging two objects into single seurat object

#multiome.combined <- merge(x = object_list[[1]], y = object_list[2:length(object_list)])
table(multiome.combined$orig.ident)

#Normalizing RNA and ATAC assay data 


DefaultAssay(multiome.combined) <- "RNA"
multiome.combined <- NormalizeData(multiome.combined)
multiome.combined <- FindVariableFeatures(multiome.combined,nfeatures = 4000)
multiome.combined <- ScaleData(multiome.combined)
multiome.combined <- RunPCA(multiome.combined, npcs = 50, reduction.name = "pca")



#Normalizing the ATAC signals

DefaultAssay(multiome.combined) <- "ATAC"
multiome.combined <- RunTFIDF(multiome.combined) #kind of log normalization
multiome.combined <- FindTopFeatures(multiome.combined, min.cutoff = 5) #top variable peaks
multiome.combined <- RunSVD(multiome.combined) #similar to PCA analysis
DepthCor(multiome.combined)
ggsave("ATAC_correlation.pdf",width = 8, height = 5)

#Batch correction
multiome.combined <- RunHarmony(
  object = multiome.combined, 
  group.by.vars = "orig.ident", 
  reduction = "pca", 
  project.dim = FALSE,
  reduction.save = "harmony_rna"
)


multiome.combined <- RunHarmony(
  object = multiome.combined, 
  group.by.vars = "orig.ident", 
  reduction = "lsi", 
  project.dim = FALSE,
  reduction.save = "harmony_atac"
)


##WNN multimodal integration of the data
multiome.combined <- FindMultiModalNeighbors(
  object = multiome.combined,
  reduction.list = list("harmony_rna", "harmony_atac"),
  dims.list = list(1:50, 2:50) 
) #we can also use harmony_rna for finding the neighbors

multiome.combined <- RunUMAP(
  object = multiome.combined, 
  nn.name = "weighted.nn", 
  reduction.name = "wnn.umap", 
  reduction.key = "wnnUMAP_"
)


multiome.combined <- RunUMAP(multiome.combined, reduction = 'lsi', dims = c(2:50), assay = 'ATAC', 
                        reduction.name = 'atac.umap')

multiome.combined <- RunUMAP(multiome.combined, reduction = 'pca', dims = c(1:50), assay = 'RNA', 
                        reduction.name = 'rna.umap')

saveRDS(multiome.combined,"Neuron_Zebrafish_Multiome_complete_080826.rds")
