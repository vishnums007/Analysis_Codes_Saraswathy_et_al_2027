library(dplyr)
library(Seurat)
library(ggplot2)
library(patchwork)
library(scCustomize)


options(future.globals.maxSize = 16000 * 1024^2)
options(java.parameters = "-Xmx24000m")

#Loading cellbender files
counts_sox2_uninj1<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/sox2_uninj_rep1/sox2_uninjured_rep1_cellbender_filtered.h5")
counts_sox2_uninj2<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/sox2_uninj_rep2/sox2_uninjured_rep2_cellbender_filtered.h5")
counts_sox2_1wpi1<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/sox2_1wpi_rep1/sox2_1wpi_rep1_cellbender_filtered.h5")
counts_sox2_1wpi2<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/sox2_1wpi_rep2/sox2_1wpi_rep2_cellbender_filtered.h5")
counts_sox2_2wpi1<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/sox2_2wpi_rep1/sox2_2wpi_rep1_cellbender_filtered.h5")
counts_sox2_2wpi2<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/sox2_2wpi_rep2/sox2_2wpi_rep2_cellbender_filtered.h5")


counts_es_uninj1<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/2wES_Uninj_Rep1_20260611/ES_Uninj_rep1_cellbender_filtered.h5")
counts_es_uninj2<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/2wES_Uninj_Rep2_20260623/ES_Uninj_rep2_cellbender_filtered.h5")
counts_es_1wpi1<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/1wES_1wpi_Rep1_20260811/ES_1wpi_rep1_cellbender_filtered.h5")
counts_es_1wpi2<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/1wES_1wpi_Rep2_20260811/ES_1wpi_rep2_cellbender_filtered.h5")
counts_es_2wpi1<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/2wES_2wpi_Rep1_20260611/ES_2wpi_rep1_cellbender_filtered.h5")
counts_es_2wpi2<-Read_CellBender_h5_Mat("/path/to/snRNAseq_data/Raw_data/2wES_2wpi_Rep2_20260623/ES_2wpi_rep2_cellbender_filtered.h5")


#Creating seurat object

sox2_uninj1<-CreateSeuratObject(counts=counts_sox2_uninj1, project="Sox2_Uninj_Rep1", min.cells=3, min.features=200,assay = "RNA")
sox2_uninj2<-CreateSeuratObject(counts=counts_sox2_uninj2, project="Sox2_Uninj_Rep2", min.cells=3, min.features=200,assay = "RNA")
sox2_1wpi1<-CreateSeuratObject(counts=counts_sox2_1wpi1, project="Sox2_1wpi_Rep1", min.cells=3, min.features=200,assay = "RNA")
sox2_1wpi2<-CreateSeuratObject(counts=counts_sox2_1wpi2, project="Sox2_1wpi_Rep2", min.cells=3, min.features=200,assay = "RNA")
sox2_2wpi1<-CreateSeuratObject(counts=counts_sox2_2wpi1, project="Sox2_2wpi_Rep1", min.cells=3, min.features=200,assay = "RNA")
sox2_2wpi2<-CreateSeuratObject(counts=counts_sox2_2wpi2, project="Sox2_2wpi_Rep2", min.cells=3, min.features=200,assay = "RNA")


es_uninj1<-CreateSeuratObject(counts=counts_es_uninj1, project="ES_Uninj_Rep1", min.cells=3, min.features=200,assay = "RNA")
es_uninj2<-CreateSeuratObject(counts=counts_es_uninj2, project="ES_Uninj_Rep2", min.cells=3, min.features=200,assay = "RNA")
es_1wpi1<-CreateSeuratObject(counts=counts_es_1wpi1, project="ES_1wpi_Rep1", min.cells=3, min.features=200,assay = "RNA")
es_1wpi2<-CreateSeuratObject(counts=counts_es_1wpi2, project="ES_1wpi_Rep2", min.cells=3, min.features=200,assay = "RNA")
es_2wpi1<-CreateSeuratObject(counts=counts_es_2wpi1, project="ES_2wpi_Rep1", min.cells=3, min.features=200,assay = "RNA")
es_2wpi2<-CreateSeuratObject(counts=counts_es_2wpi2, project="ES_2wpi_Rep2", min.cells=3, min.features=200,assay = "RNA")



object_names <- c("sox2_uninj1", "sox2_uninj2", "sox2_1wpi1", "sox2_1wpi2","sox2_2wpi1", "sox2_2wpi2", 
                  "es_uninj1", "es_uninj2", "es_1wpi1", "es_1wpi2","es_2wpi1", "es_2wpi2")
object_list<-list(sox2_uninj1,sox2_uninj2,sox2_1wpi1,sox2_1wpi2,sox2_2wpi1,sox2_2wpi2,
                  es_uninj1,es_uninj2,es_1wpi1,es_1wpi2,es_2wpi1,es_2wpi2)
names(object_list) <- object_names

###Since sox2 dataset was alignment using a reference genome containing both gfp and sox2, we named the counts sox2-2a-GFP.
## Since I am integrating this witht ES dataset which only contains sox2. I have to change everything to sox2

# Run this to rename the gene across your entire list
object_list <- lapply(object_list, function(obj) {
  
  # 1. Extract the underlying sparse count matrix
  counts_mat <- GetAssayData(obj, layer = "counts")
  
  # 2. Check if the GFP gene actually exists in this specific dataset
  if ("sox2-2a-GFP" %in% rownames(counts_mat)) {
    
    # 3. Find that specific name and replace it with "sox2"
    rownames(counts_mat)[rownames(counts_mat) == "sox2-2a-GFP"] <- "sox2"
    
    # 4. Overwrite the old RNA assay with a fresh one containing the new names
    obj[["RNA"]] <- CreateAssay5Object(counts = counts_mat)
  }
  
  return(obj)
})

#double checking if everything changed to sox2
for (name in names(object_list)) {
  
  # Extract the underlying sparse count matrix for the current object
  counts_mat <- GetAssayData(object_list[[name]], layer = "counts")
  
  # Check if the GFP gene exists in the rownames
  if ("sox2" %in% rownames(counts_mat)) {
    
    # Print a clear message to the console
    message(paste0(name, ": present"))
    
  }
}



###Plotting the QC matrix for each object

for (i in 1:length(object_list)) {
  
  # Extract the current name and object
  current_name <- names(object_list)[i]
  current_obj <- object_list[[i]]
  
  # Calculate mitochondrial percentage (lowercase ^mt- for zebrafish)
  current_obj[["percent.mt"]] <- PercentageFeatureSet(current_obj, pattern="^mt-")
  
  # Generate and save the plot with dots
  g1<-VlnPlot(current_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
  g2<- VlnPlot(current_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0)
  g1|g2
  ggsave(paste0(current_name,"_prefilter_QC.pdf"),width = 12,height = 6)

  
  # Save the updated object (now containing percent.mt) back into the list
  object_list[[i]] <- current_obj
}

#Now filter the object based on nFeature RNA and percent.mt. After evaluating all the QC matrices. nFeature RNA <4000
#seems to be good paraments. we will stick with standard percent.mt<5


object_list<-lapply(object_list, function(x){
  subset(x, subset = nFeature_RNA > 200 & nFeature_RNA<4000 & percent.mt < 5 & nCount_RNA < 20000)
})


###Now we will check the qc plots after filtering


for (i in 1:length(object_list)) {
  
  # Extract the current name and object
  current_name <- names(object_list)[i]
  current_obj <- object_list[[i]]
  
  
  # Generate and save the plot with dots
  g1<-VlnPlot(current_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
  g2<- VlnPlot(current_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0)
  g1|g2
  ggsave(paste0(current_name,"_postfilter_QC.pdf"),width = 12,height = 6)
  
  
  # Save the updated object (now containing percent.mt) back into the list
  object_list[[i]] <- current_obj
}

## Extracting the QC values and saving in csv file

for (i in 1:length(object_list)) {
  
  # Extract the current name and object
  current_name <- names(object_list)[i]
  current_obj <- object_list[[i]]
  metadata<-current_obj@meta.data
  

  ncells<-length(rownames(metadata))
  avg_nUMI<-mean(metadata$nCount_RNA)
  avg_nGenes<-mean(metadata$nFeature_RNA)
  avg_nMitoper<-mean(metadata$percent.mt)
  
  data<- matrix(nrow = 5, ncol = 1)
  rownames(data)<-c("Dataset", "No. of cells", "Average no. of UMIs/cell",  "Average no. of genes/cell",
                    "Average mito percent/cell")
  data[1,1]<-levels(metadata$orig.ident)
  data[2,1]<-ncells
  data[3,1]<-avg_nUMI
  data[4,1]<-avg_nGenes
  data[5,1]<-avg_nMitoper
  
  seqdata<-paste0("RNAseqFeatures_",current_name,".csv")
  write.csv(data,file=seqdata)
}


saveRDS(object_list, file = "zebrafish_SC_ES_QC_Checked_datatsets_s2.rds")
