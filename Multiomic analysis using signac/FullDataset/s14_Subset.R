library(Signac)
library(Seurat)
library(GenomicRanges)

# Read the RDS file
multiome <- readRDS("Zebrafish_Multiome_complete_labelled_072726.rds")
DefaultAssay(multiome) <- "RNA"


#subset
Idents(multiome)<-multiome$Coarse.Cluster.ID
# genome(multiome)<-"GRCz11"
neurons <- subset(
  multiome,
  cells = WhichCells(
    multiome,
    idents = c("Neurons")
  )
)

saveRDS(neurons, "Neuron_Zebrafish_Multiome_complete.rds")
