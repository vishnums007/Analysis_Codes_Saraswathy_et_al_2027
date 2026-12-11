library(Signac)
library(Seurat)
library(ggplot2)
library(patchwork)
library(harmony)
library(clustree)
options(future.globals.maxSize = 24000 * 1024^2)

zebra <- readRDS("Neuron_Zebrafish_Multiome_complete_080826.rds")
colnames(zebra@meta.data)


reslist <- seq(0.1,2,by=0.1)
dir.create("multicluster_res")
for (i in reslist){
  path <- file.path("multicluster_res",paste0("graph_resol_",i,".pdf"))
  zebra <- FindClusters(zebra, random.seed = 1,
                           graph.name = "wsnn", 
                           algorithm = 4,
                           resolution = i,
                           verbose = FALSE)
  DimPlot(zebra, reduction = "wnn.umap", 
          group.by = "seurat_clusters",label = T, 
          pt.size = 1, repel = T, raster = F)
  
  print(paste0("graph_resol_",i,".pdf"," plotted"))
  ggsave(path, width = 8, height =6,  dpi = 300)
}


# Clustree

clustree(zebra, prefix = "wsnn_res.")
ggsave("clustree_multiome.pdf", width = 15, height =15,  dpi = 300)

# 1.5 looks good to me. I am selecting 1.5
zebra <- readRDS("Neuron_Zebrafish_Multiome_complete_080826.rds")
zebra <- FindClusters(zebra, random.seed = 1,
                      graph.name = "wsnn", 
                      algorithm = 4,
                      resolution = 1.5,
                      verbose = FALSE)
DotPlot(zebra, features=c("atf3","gap43","sox11b"),assay = "RNA")
DimPlot(zebra, reduction = "wnn.umap", 
        group.by = "seurat_clusters",label = T, 
        pt.size = 1, repel = T, raster = F)
ggsave("umap_neuron_multiome_res1.5.pdf", width = 8, height =6,  dpi = 300)

###Add the variables Condition, Timepoint and Replicate to the metadata
metad<- zebra@meta.data
origid<-as.character(metad$orig.ident)
split_list <- strsplit(origid, "_")
#metad$Condition <- sapply(split_list, function(x) x[1])
metad$Timepoint <- sapply(split_list, function(x) x[2])
metad$Replicate <- sapply(split_list, function(x) x[3])
zebra@meta.data<-metad
write.csv(zebra@meta.data,"metadata.csv")

zebra$Timepoint<-factor(zebra$Timepoint, levels = c("Uninj","3dpi","7dpi"))

c <- DimPlot(zebra, label = T, repel = TRUE, reduction = "wnn.umap",split.by = "Timepoint" ) + NoLegend() 
a <- DimPlot(zebra, label = T, repel = TRUE, reduction = "atac.umap",split.by = "Timepoint") + NoLegend()
b <- DimPlot(zebra, label = T, repel = TRUE, reduction = "rna.umap",split.by = "Timepoint") + NoLegend()
a+b+c
wrap_plots(c(a,b,c), nrow = 3, ncol = 1, byrow = T)
ggsave("umap_reductions_split.pdf",width = 15, height = 20)

saveRDS(zebra, "Neuron_Zebrafish_Multiome_complete_080826.rds")
