library(dplyr)
library(tidyr)
library(Seurat)
library(ggplot2)
library("xlsx")
library("ggvenn")

zebra<- readRDS(file = "ekab_NeuronalSubset_complete_labelled_040126.rds")
Idents(zebra)
DimPlot(zebra, label = T, pt.size = 1)

#Identifying the injury-induced genes

Idents(zebra)<-zebra$Timepoint
Injury_genes<- FindMarkers(zebra, ident.1=c("3 dpi","7 dpi"), ident.2="Control", only.pos=T)
Injury_genes<-Injury_genes %>% filter(avg_log2FC>1) %>% filter(p_val_adj<.01)
Injury_genes
length(row.names(Injury_genes))
write.csv(Injury_genes,"Injury_genes.csv")
igenes<-unique(row.names(Injury_genes))


#Calculating the module score for injury gene

zebra<-AddModuleScore(zebra, features = list(igenes), assay = "RNA", name = "Raw_Injury_Score")

write.csv(zebra@meta.data,"metadata.csv")
saveRDS(zebra, file = "ekab_NeuronalSubset_complete_labelled_040126.rds")


# Preparing output files such as the umap plot and excel file

#Merged feature plot
FeaturePlot(
  object = zebra, 
  features = "Raw_Injury_Score1", 
  reduction = "umap", 
  label = TRUE,
) + 
  scale_color_gradientn(
    colors = c("orange", "blue", "red"),
    limits = c(-0.05, 0.05),
    oob = scales::squish
  ) +
  ggtitle("Injury Score") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave("Featureplot_Injury Score_merge.pdf", width = 8, height = 6)

#Split Feature plot
FeaturePlot(
  object = zebra, 
  features = "Raw_Injury_Score1", 
  reduction = "umap", 
  split.by = "Timepoint",       # <-- This is the magic argument
  label = F
) & 
  scale_color_gradientn(
    colors = c("orange", "blue", "red"),
    limits = c(-0.05, 0.05),
    oob = scales::squish
  ) &
  theme(plot.title = element_blank())
ggsave("Featureplot_Injury Score_v2_split.pdf", width = 24, height = 6)

#Create csv file for plot using 
metadf<-zebra@meta.data
scoredf<-metadf %>% select(Coarse.Cluster.ID, Raw_Injury_Score1)
score_data_wide<- scoredf %>% group_by(Coarse.Cluster.ID) %>% mutate(row_id=row_number()) %>% ungroup() %>%
  pivot_wider(names_from = Coarse.Cluster.ID, values_from = Raw_Injury_Score1) %>%
  select(-row_id)

write.csv(score_data_wide, file = "Injury_scores.csv", row.names = FALSE, na = "")
