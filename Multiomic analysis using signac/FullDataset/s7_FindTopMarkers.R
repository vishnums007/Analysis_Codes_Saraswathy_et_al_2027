library(Seurat)
library(Signac)
library(ggplot2)
library(dplyr)
library(tidyr)
options(java.parameters = "-Xmx48000m")
library("xlsx")
library(conflicted)
conflict_prefer("filter", "dplyr")
conflicts_prefer(dplyr::select)


multiome <- readRDS("Zebrafish_Multiome_0+3+7dpi_complete_071626.rds")
DefaultAssay(multiome) <- "RNA"
multiome<-JoinLayers(multiome)
Idents(multiome)

#calculating avg rna expression
cluster.averages <- AverageExpression(multiome,group.by = "seurat_clusters")
write.csv(cluster.averages$RNA,file = "Average_RNA_expression_clusters.csv")

#Topmarkers
topmarkers <- FindAllMarkers(multiome, min.pct = 0.20, only.pos = TRUE, logfc.threshold = 0.25)
topmarkers_filt<- topmarkers %>% filter(p_val_adj< 0.05)
write.xlsx(topmarkers, file = "topDEmarkers_onlypos_AssayRNA.xlsx", sheetName = "Topmarkers_RNA", append = T)
write.xlsx(topmarkers_filt, file = "topDEmarkers_onlypos_AssayRNA.xlsx", sheetName = "Topmarkers_RNA_filtered", append = T)
topmarkers_wide<- topmarkers_filt %>% group_by(cluster) %>%
                  mutate(rank=row_number()) %>% select(cluster, rank, gene) %>%
                  pivot_wider(names_from = cluster,values_from = gene, names_prefix = "Cluster_")
topmarkers_wide<-topmarkers_wide[,-1]
topmarkers_wide <- as.data.frame(lapply(topmarkers_wide, as.character))
write.xlsx(topmarkers_wide, file = "topDEmarkers_onlypos_AssayRNA.xlsx", sheetName = "Organized", 
  append = T, row.names = F, showNA = F)

saveRDS(multiome, file = "Zebrafish_Multiome_0+3+7dpi_complete_071626.rds")
