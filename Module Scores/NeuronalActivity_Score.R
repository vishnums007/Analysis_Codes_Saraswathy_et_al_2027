library(dplyr)
library(Seurat)
library(ggplot2)
library("xlsx")
library(babyplots)
library("ggvenn")
library(tidyr)

zebra<- readRDS(file = "/path/to/data/ekab_NeuronalSubset_complete_labelled_040126.rds")
Idents(zebra)<-zebra$Coarse.Cluster.ID
zebra@meta.data
DimPlot(zebra, label = T, pt.size = 1)



genes<-read.xlsx(file = "Activity Genes Database_Ref_Spiegel_Greenberg_2014.xlsx", sheetName = "Combined")
genes
activity<- genes$All.Activity.Genes_unique_Zebrafish_orthalogues
activity<- unique(activity)
activity<-activity[!is.na(activity)]


### Adding the module score

zebra<-AddModuleScore(zebra, features = list(activity), assay = "RNA", name = "Activity_Score")
saveRDS(zebra, file = "/path/to/data/ekab_NeuronalSubset_complete_labelled_040126.rds")
write.csv(zebra@meta.data, "meta.csv")

#Merged feature plot

FeaturePlot(
  object = zebra, 
  features = "Activity_Score1", 
  reduction = "umap", 
  label = TRUE,
) + 
  scale_color_gradientn(
    colors = c("orange", "white", "blue"),
    limits = c(-0.1, 0.1),
    oob = scales::squish
  ) +
  ggtitle("Neuronal Activity_Score") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave("Featureplot_Activity Score_merge.pdf", width = 8, height = 6)


#Split Feature plot 
FeaturePlot(
  object = zebra, 
  features = "Activity_Score1", 
  reduction = "umap", 
  split.by = "Timepoint",      
  label = F
) & 
  scale_color_gradientn(
    colors = c("orange", "white", "blue"),
    limits = c(-0.1, 0.1),
    oob = scales::squish
  ) &
  theme(plot.title = element_blank())
ggsave("Featureplot_Activity Score_split.pdf", width = 24, height = 6)


#Create csv file for plot using 
metadf<-zebra@meta.data
scoredf<-metadf %>% select(Coarse.Cluster.ID, Activity_Score1)
score_data_wide<- scoredf %>% group_by(Coarse.Cluster.ID) %>% mutate(row_id=row_number()) %>% ungroup() %>%
  pivot_wider(names_from = Coarse.Cluster.ID, values_from = Activity_Score1) %>%
  select(-row_id)

write.csv(score_data_wide, file = "Activity_scores.csv", row.names = FALSE, na = "")

##by timepoint
scoredf<-metadf %>% select(Timepoint, Activity_Score1)
score_data_wide<- scoredf %>% group_by(Timepoint) %>% mutate(row_id=row_number()) %>% ungroup() %>%
  pivot_wider(names_from = Timepoint, values_from = Activity_Score1) %>%
  select(-row_id)

write.csv(score_data_wide, file = "Activity_scores_Timepoint.csv", row.names = FALSE, na = "")


##Making dotplot
activity<- genes$Enriched.in.iNeurons
activity<- unique(activity)
activity<-activity[!is.na(activity)]
DotPlot(zebra, features = activity, dot.scale = 8)+RotatedAxis()+scale_color_gradient2(low = "blue", mid = "white", high = "red" )
ggsave("Activity_genes_enriched_iNeurons.pdf", width = 14, height = 8)
