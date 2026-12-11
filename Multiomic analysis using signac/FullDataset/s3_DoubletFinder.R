library(dplyr)
library(Seurat)
library(Signac)
library(ggplot2)
library(DoubletFinder)
library(future)
plan("sequential")
options(future.globals.maxSize = 1000 * 1024^3)

object_list<- readRDS(file = "zebrafish_multiome_QC_Checked_datatsets_s2.rds")

#preprocessing each dataset before running the doublet finder
doublet_rate <- 0.075
for (i in 1:length(object_list)) {
  
  obj <- object_list[[i]]
  DefaultAssay(obj)<-"RNA"
  print(paste0("Processing the dataset for doublets: ", names(object_list[i])))
  print("_______________________________________________________________________")
  # 1. DoubletFinder requires a basic pre-processing on the individual object first
  obj <- NormalizeData(obj)
  obj <- SCTransform(obj,method="glmGamPoi", variable.features.n=4000)
  obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
  obj <- FindNeighbors(obj, dims = 1:50)
  obj <- FindClusters(obj, resolution = 0.8)
  obj <- RunUMAP(obj, dims = 1:50, verbose = FALSE)
  
  # 2. Run paramSweep on the single sample
  sweep.res.list <- paramSweep(obj, PCs = 1:50, sct = TRUE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  
  # Extract the optimal pK value
  optimal_pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
  print(paste0("Optimat pK is: ", optimal_pK))
  
  # 3. Calculate expected number of doublets
  annotations <- obj@meta.data$seurat_clusters 
  homotypic.prop <- modelHomotypic(annotations)
  nExp_poi <- round(doublet_rate * nrow(obj@meta.data))
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))
  
  # 4. Run DoubletFinder
  obj <- doubletFinder(obj, PCs = 1:50, pN = 0.25, pK = optimal_pK, nExp = nExp_poi.adj, reuse.pANN = NULL, sct = TRUE)
  
  # The output column name is dynamic, so we find it dynamically
  df_col <- grep("DF.classifications", colnames(obj@meta.data), value = TRUE)
  
  # 5. Filter the object to keep only Singlets
  obj <- subset(obj, cells = rownames(obj@meta.data)[obj@meta.data[[df_col]] == "Singlet"])
  
  # Save the clean object back to the list
  object_list[[i]] <- obj
  
  message(paste0("Finished removing doublets for: ", names(object_list)[i]))
}

data<- matrix(nrow = 8, ncol = length(object_list))
rownames(data)<-c("Dataset", "No. of cells", "Average no. of UMIs/cell",  "Average no. of genes/cell",
                  "Average mito percent/cell","Average no. of ATAC reads/cell","Average no. of TSS/cell", "Average no. of nucleosome_signal/cell")
for (i in 1:length(object_list)) {
  
  # Extract the current name and object
  current_name <- names(object_list)[i]
  current_obj <- object_list[[i]]
  metadata<-current_obj@meta.data
  
  
  ncells<-length(rownames(metadata))
  avg_nUMI<-mean(metadata$nCount_RNA)
  avg_nGenes<-mean(metadata$nFeature_RNA)
  avg_nMitoper<-mean(metadata$percent.mt)
  avg_ATACcounts<-mean(metadata$nCount_ATAC)
  avg_TSS<-mean(metadata$TSS.enrichment)
  avg_nucleosome<-mean(metadata$nucleosome_signal)
  
  
  data[1,i]<-levels(metadata$orig.ident)
  data[2,i]<-ncells
  data[3,i]<-avg_nUMI
  data[4,i]<-avg_nGenes
  data[5,i]<-avg_nMitoper
  data[6,i]<-avg_ATACcounts
  data[7,i]<-avg_TSS
  data[8,i]<-avg_nucleosome
  

}

seqdata<-paste0("RNAseqFeatures_doubletfiltered.csv")
write.csv(data,file=seqdata)
print("saving data")
saveRDS(object_list, file = "zebrafish_multiome_Doublet_Removed_datatsets_s3.rds")

