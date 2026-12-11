library(dplyr)
library(Seurat)
library(ggplot2)
library("xlsx")
library(babyplots)
library("ggvenn")

zebra<- readRDS(file = "ekab_NeuronalSubset_complete_labelled_040126.rds")
Idents(zebra)<-zebra$Coarse.Cluster.ID
DimPlot(zebra, label = T, pt.size = 1, split.by = "Timepoint")
ggsave("Dimplot_coarse_split_Timepoint.pdf", width = 18, height = 6)

#subsetting the uninjured dataset to identify the celltype specific score. 
Idents(zebra)<-zebra$Timepoint
Idents(zebra)
datasub<- subset(zebra, idents = c("Control"))


#finding DE markers in the uninjured dataset for each cell type
Idents(datasub)<-datasub$Coarse.Cluster.ID
topmarkers<- FindAllMarkers(datasub, min.pct = 0.25, only.pos = T)
write.xlsx(topmarkers, file = "topDEmarkers_onlypos_RNA_uninjured.xlsx", sheetName = "Topmarkers", append = T)

topmarkers<-read.xlsx(file = "topDEmarkers_onlypos_RNA_uninjured.xlsx", sheetName = "Topmarkers")

filter_data<- topmarkers %>% filter(avg_log2FC>1) %>% filter(p_val_adj<.01)
write.csv(filter_data,"filter_data2.csv")

#formatting genes into list of vectors for each celltype
cell_types<-unique(datasub$Coarse.Cluster.ID)
gene_list<-lapply(cell_types, function(ct){
  filter_data %>% filter(cluster==ct) %>% pull(gene)
})
names(gene_list) <- cell_types

### Adding a celltype specific score to the full dataset based on the expression of celltype specific genes

zebra<-AddModuleScore(zebra, features = gene_list, assay = "RNA", name = "CTS_score")
write.csv(zebra@meta.data,"meta.csv")

##Mapping score to cell types
metadata<-zebra@meta.data
score_colnames <- paste0("CTS_score", 1:length(cell_types))
colnames(metadata)[colnames(metadata) %in% score_colnames] <- paste0("Score_", names(gene_list))


#Extracting score

metadata$Specific_CTS_Score<-sapply(1:nrow(metadata), function(i){
  ct<-metadata$Coarse.Cluster.ID[i]
  target_col <- paste0("Score_", ct)
  if(target_col %in% colnames(metadata)) {
    return(metadata[i, target_col])
  } else {
    return(NA) # Handles any cell types that yielded 0 significant markers
  }
})

write.csv(metadata,"meta.csv")

#calculating celltype specific score 

meta_ineuron<- metadata %>% filter(Coarse.Cluster.ID=="iNeurons")
meta_ineuron$Specific_CTS_Score<-sapply(1:nrow(meta_ineuron),function(i){
  return(mean(c(meta_ineuron[i,"Score_Motor.Neurons"], meta_ineuron[i,"Score_Interneurons"], meta_ineuron[i,"Score_V0.Interneurons"])))
})

metadata[rownames(meta_ineuron), "Specific_CTS_Score"] <- meta_ineuron$Specific_CTS_Score
write.csv(metadata,"meta.csv")

zebra@meta.data<-metadata
saveRDS(zebra, file = "ekab_NeuronalSubset_complete_labelled_040126.rds")

# Preparing output files such as the umap plot and excel file

#Merged feature plot
FeaturePlot(
  object = zebra, 
  features = "Specific_CTS_Score", 
  reduction = "umap", 
  label = TRUE,
) + 
  scale_color_gradientn(
    colors = c("orange", "blue", "red"),
    limits = c(0, 1.5),
    oob = scales::squish
  ) +
  ggtitle("Cell-Type Specificity Score") +
  theme(plot.title = element_text(hjust = 0.5))
ggsave("Featureplot_Celltype Specific Score_merge.pdf", width = 8, height = 6)

#Split Feature plot
FeaturePlot(
  object = zebra, 
  features = "Specific_CTS_Score", 
  reduction = "umap", 
  split.by = "Timepoint",       # <-- This is the magic argument
  label = T
) & 
  scale_color_gradientn(
    colors = c("orange", "blue", "red"),
    limits = c(0, 1.5),
    oob = scales::squish
  ) &
  theme(plot.title = element_blank())

#Create csv file for plot using 
metadf<-zebra@meta.data
scoredf<-metadf %>% select(Coarse.Cluster.ID, Specific_CTS_Score)
score_data_wide<- scoredf %>% group_by(Coarse.Cluster.ID) %>% mutate(row_id=row_number()) %>% ungroup() %>%
  pivot_wider(names_from = Coarse.Cluster.ID, values_from = Specific_CTS_Score) %>%
  select(-row_id)

write.csv(score_data_wide, file = "celltype_scores.csv", row.names = FALSE, na = "")

