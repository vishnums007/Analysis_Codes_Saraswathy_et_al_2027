library(dplyr)
library(Seurat)
library(ggplot2)
library(patchwork)
library(scCustomize)
library(Signac)
library(GenomicRanges)
library(AnnotationHub)
library(GenomeInfoDb)


options(future.globals.maxSize = 16000 * 1024^2)
options(java.parameters = "-Xmx24000m")

#Loading cellbender files
counts_uninj1<-Read_CellBender_h5_Mat("/path/to/multiomics_data/uninjured_rep1_260607/multiome_uninjured_rep1_cellbender_filtered.h5")
counts_uninj2<-Read_CellBender_h5_Mat("/path/to/multiomics_data/Uninjured_rep2_20260626/multiome_uninjured_rep2_cellbender_filtered.h5")
counts_3dpi1<-Read_CellBender_h5_Mat("/path/to/multiomics_data/3dpi_rep1_260608/multiome_3dpi_rep1_cellbender_filtered.h5")
counts_7wpi1<-Read_CellBender_h5_Mat("/path/to/multiomics_data/7dpi_rep1_20260626/multiome_7dpi_rep1_cellbender_filtered.h5")
counts_3dpi2<-Read_CellBender_h5_Mat("/path/to/multiomics_data/3dpi_rep2_20260713/multiome_3dpi_rep2_cellbender_filtered.h5")
counts_7wpi2<-Read_CellBender_h5_Mat("/path/to/multiomics_data/7dpi_rep2_20260713/multiome_7dpi_rep2_cellbender_filtered.h5")

#Fragment&annotation path sfor atac objects
fragpath_uninj1<-"/path/to/multiomics_data/uninjured_rep1_260607/atac_fragments.tsv.gz"
fragpath_uninj2<-"/path/to/multiomics_data/Uninjured_rep2_20260626/atac_fragments.tsv.gz"
fragpath_3dpi1<-"/path/to/multiomics_data/3dpi_rep1_260608/atac_fragments.tsv.gz"
fragpath_7dpi1<-"/path/to/multiomics_data/7dpi_rep1_20260626/atac_fragments.tsv.gz"
fragpath_3dpi2<-"/path/to/multiomics_data/3dpi_rep2_20260713/atac_fragments.tsv.gz"
fragpath_7dpi2<-"/path/to/multiomics_data/7dpi_rep2_20260713/atac_fragments.tsv.gz"

#getting annotations
ah <- AnnotationHub()
ens_db <- ah[["AH119289"]] 
annotations <- GetGRangesFromEnsDb(ensdb = ens_db)
seqlevels(annotations) <- paste0('chr', seqlevels(annotations))
genome(annotations) <- "GRCz11"

#Creating seurat object, here we need to split the RNA and ATAC features because cellbender merged both peaks and RNA slots in the cellranger .h5 output
#so I am creating a function to properly split it and create a seurat object with two assays. 

cellbender_so<-function(counts_ob, fragpath, annotations, project_name,genome_name){
  atac_idx <- grepl("^[a-zA-Z0-9_\\.]+:[0-9]+-[0-9]+$", rownames(counts_ob))
  rna_idx <- !atac_idx
  rna_counts <- counts_ob[rna_idx, ]
  atac_counts <- counts_ob[atac_idx, ]
  multiome_ob<-CreateSeuratObject(counts=rna_counts, project=project_name, min.cells=3, min.features=200,assay = "RNA")
  valid_rna_cells <- colnames(multiome_ob)
  atac_assay <- CreateChromatinAssay(counts = atac_counts,sep = c(":", "-"), fragments = fragpath,annotation = annotations, genome = genome_name)
  atac_assay_clean <- subset(atac_assay, cells = valid_rna_cells)
  multiome_ob[["ATAC"]] <- atac_assay_clean
  return(multiome_ob)
}


multiome_uninj1<- cellbender_so(counts_ob = counts_uninj1,fragpath= fragpath_uninj1,annotations = annotations, project_name = "Multiome_Uninj_Rep1", genome_name = "GRCz11")
multiome_uninj2<- cellbender_so(counts_ob = counts_uninj2,fragpath= fragpath_uninj2,annotations = annotations, project_name = "Multiome_Uninj_Rep2", genome_name = "GRCz11")
multiome_3dpi1<- cellbender_so(counts_ob = counts_3dpi1,fragpath= fragpath_3dpi1,annotations = annotations, project_name = "Multiome_3dpi_Rep1", genome_name = "GRCz11")
multiome_7dpi1<- cellbender_so(counts_ob = counts_7wpi1, fragpath= fragpath_7dpi1,annotations = annotations, project_name = "Multiome_7dpi_Rep1", genome_name = "GRCz11")
multiome_3dpi2<- cellbender_so(counts_ob = counts_3dpi2,fragpath= fragpath_3dpi2,annotations = annotations, project_name = "Multiome_3dpi_Rep2", genome_name = "GRCz11")
multiome_7dpi2<- cellbender_so(counts_ob = counts_7wpi2, fragpath= fragpath_7dpi2,annotations = annotations, project_name = "Multiome_7dpi_Rep2", genome_name = "GRCz11")


object_names <- c("multiome_uninj1", "multiome_uninj2", "multiome_3dpi1", "multiome_3dpi2", "multiome_7dpi1","multiome_7dpi2")
object_list<-list(multiome_uninj1, multiome_uninj2, multiome_3dpi1,multiome_3dpi2, multiome_7dpi1,multiome_7dpi2)
names(object_list) <- object_names


#Checking the QC matrix for both RNA and ATAC assay

for (i in 1:length(object_list)) {
  
  # Extract the current name and object
  current_name <- names(object_list)[i]
  current_obj <- object_list[[i]]
  
  print(paste("Processing the dataset: ", current_name))
  print("___________________________________________________________________")
  
  # Calculate mitochondrial percentage (lowercase ^mt- for zebrafish)
  DefaultAssay(current_obj)<-"RNA"
  current_obj[["percent.mt"]] <- PercentageFeatureSet(current_obj, pattern="^mt-")
  
  #Calculating the QC for ATAC assays
  DefaultAssay(current_obj)<-"ATAC"
  current_obj <- TSSEnrichment(object = current_obj, fast = FALSE)
  current_obj <- NucleosomeSignal(object = current_obj)
  
  # Generate and save the plot with dots
  g1<-VlnPlot(current_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "nCount_ATAC", "TSS.enrichment","nucleosome_signal"), ncol = 3)
  g2<- VlnPlot(current_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "nCount_ATAC", "TSS.enrichment","nucleosome_signal"), ncol = 3, pt.size = 0)
  g1|g2
  ggsave(paste0(current_name,"_prefilter_QC.pdf"),width = 15,height = 15)

  
  # Save the updated object (now containing percent.mt) back into the list
  object_list[[i]] <- current_obj
}

#Now filter the object based on nFeature RNA and percent.mt. After evaluating all the QC matrices. nFeature RNA <4000
#seems to be good paraments. we will stick with standard percent.mt<5

#if you have fixed value for all the filters you can use the loop below
# object_list<-lapply(object_list, function(x){
#   subset(x, subset = nFeature_RNA > 200 & nFeature_RNA<4000 & percent.mt < 5)
# })

##but most of the times, you will have variable qc cutoffs for each dataset, so subset individually
object_list$multiome_uninj1<- subset(object_list$multiome_uninj1, 
                                      subset= nFeature_RNA > 200 &
                                        nFeature_RNA<4000 &
                                        nCount_RNA<10000 &
                                        percent.mt < 5 &
                                        nCount_ATAC<25000 &
                                       nCount_ATAC > 500 &
                                        nucleosome_signal < 2 &
                                        TSS.enrichment > 1
                                        )

object_list$multiome_uninj2<- subset(object_list$multiome_uninj2, 
                                     subset= nFeature_RNA > 200 &
                                       nFeature_RNA<3000 &
                                       nCount_RNA<20000 &
                                       percent.mt < 5 &
                                       nCount_ATAC<25000 &
                                       nCount_ATAC > 500 &
                                       nucleosome_signal < 2 &
                                       TSS.enrichment > 1
)

object_list$multiome_3dpi1<-subset(object_list$multiome_3dpi1, 
                                   subset= nFeature_RNA > 200 &
                                     nFeature_RNA<4000 &
                                     nCount_RNA<20000 &
                                     percent.mt < 1 &
                                     nCount_ATAC<10000 &
                                     nCount_ATAC > 500 &
                                     nucleosome_signal < 2 &
                                     TSS.enrichment > 1
)

object_list$multiome_7dpi1<-subset(object_list$multiome_7dpi1, 
                                   subset= nFeature_RNA > 200 &
                                     nFeature_RNA<4000 &
                                     nCount_RNA<10000 &
                                     percent.mt < 5 &
                                     nCount_ATAC<30000 &
                                     nCount_ATAC > 500 &
                                     nucleosome_signal < 2 &
                                     TSS.enrichment > 1
                                   
                                   
)

object_list$multiome_3dpi2<-subset(object_list$multiome_3dpi2, 
                                   subset= nFeature_RNA > 200 &
                                     nFeature_RNA<4000 &
                                     nCount_RNA<20000 &
                                     percent.mt < 10 &
                                     nCount_ATAC<30000 &
                                     nCount_ATAC > 500 &
                                     nucleosome_signal < 2 &
                                     TSS.enrichment > 1
)

object_list$multiome_7dpi2<-subset(object_list$multiome_7dpi2, 
                                   subset= nFeature_RNA > 200 &
                                     nFeature_RNA<4000 &
                                     nCount_RNA<10000 &
                                     percent.mt < 7.5 &
                                     nCount_ATAC<30000 &
                                     nCount_ATAC > 500 &
                                     nucleosome_signal < 2 &
                                     TSS.enrichment > 1
                                   
                                   
)

###Now we will check the qc plots after filtering


for (i in 1:length(object_list)) {
  
  # Extract the current name and object
  current_name <- names(object_list)[i]
  current_obj <- object_list[[i]]
  
  
  # Generate and save the plot with dots
  g1<-VlnPlot(current_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "nCount_ATAC", "TSS.enrichment","nucleosome_signal"), ncol = 3)
  g2<- VlnPlot(current_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "nCount_ATAC", "TSS.enrichment","nucleosome_signal"), ncol = 3, pt.size = 0)
  g1|g2
  ggsave(paste0(current_name,"_postfilter_QC.pdf"),width = 15,height = 15)
  
  
  # Save the updated object (now containing percent.mt) back into the list
  object_list[[i]] <- current_obj
}

## Extracting the QC values and saving in csv file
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
seqdata<-paste0("RNAseqFeatures_QCfiltering.csv")
write.csv(data,file=seqdata)


saveRDS(object_list, file = "zebrafish_multiome_QC_Checked_datatsets_s2.rds")
