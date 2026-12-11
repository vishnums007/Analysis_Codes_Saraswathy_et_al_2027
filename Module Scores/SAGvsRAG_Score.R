library(dplyr)
library(Seurat)
library(ggplot2)
library("xlsx")
library(babyplots)
library("ggvenn")
library(tidyr)

zebra<- readRDS(file = "ekab_NeuronalSubset_complete_labelled_040126.rds")
Idents(zebra)<-zebra$Coarse.Cluster.ID
zebra@meta.data
DimPlot(zebra, label = T, pt.size = 1)


#Reading gene list

genes<-read.xlsx(file = "Sprouting and Regeneration_Transcriptome_Lemaitre 2020_Fink 2017.xlsx", sheetName = "Zebrafish_Ortho")
sags<- unique(genes$Sprouting.Genes_PNS_Up)
sags<-sags[!is.na(sags)]
rags<-unique(genes$Regeneration.Genes_PNS)
rags<-rags[!is.na(rags)]

sagsp<- unique(genes$Sprouting.CNS_plastic.vs.ngr1.KO_Up)
sagsp<-sagsp[!is.na(sagsp)]



### Adding a sag and RAG score to the full dataset based on the expression of celltype specific genes

zebra<-AddModuleScore(zebra, features = list(sags), assay = "RNA", name = "SAG_PNS_Score")
zebra<-AddModuleScore(zebra, features = list(rags), assay = "RNA", name = "RAG_PNS_Score")
zebra<-AddModuleScore(zebra, features = list(sagsp), assay = "RNA", name = "SAG_CNS_Score")
write.csv(zebra@meta.data,"meta.csv")

saveRDS(zebra,file = "ekab_NeuronalSubset_complete_labelled_040126.rds" )

# Preparing output files such as the umap plot and excel file

#Merged feature plot for SAGS
FeaturePlot(
  object = zebra, 
  features = "SAG_PNS_Score1", 
  reduction = "umap", 
  label = TRUE,
) + 
  scale_color_gradientn(
    colors = c("orange", "white", "blue"),
    limits = c(-0.08, 0.08),
    oob = scales::squish
  ) +
  ggtitle("Sprouting Score") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave("Featureplot_Sprouting Score_merge.pdf", width = 8, height = 6)


#Split Feature plot for SAGS
FeaturePlot(
  object = zebra, 
  features = "SAG_PNS_Score1", 
  reduction = "umap", 
  split.by = "Timepoint",       # <-- This is the magic argument
  label = F
) & 
  scale_color_gradientn(
    colors = c("orange", "white", "blue"),
    limits = c(-0.08, 0.08),
    oob = scales::squish
  ) &
  theme(plot.title = element_blank())
ggsave("Featureplot_Sprouting Score_split.pdf", width = 24, height = 6)

#Merged feature plot for RAGS
FeaturePlot(
  object = zebra, 
  features = "RAG_Score1", 
  reduction = "umap", 
  label = TRUE,
) + 
  scale_color_gradientn(
    colors = c("orange", "white", "blue"),
    limits = c(0.10, 0.13),
    oob = scales::squish
  ) +
  ggtitle("Regeneration Score") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave("Featureplot_Regeneration Score_merge.pdf", width = 8, height = 6)

#Split Feature plot for RAGS
FeaturePlot(
  object = zebra, 
  features = "RAG_Score1", 
  reduction = "umap", 
  split.by = "Timepoint",       # <-- This is the magic argument
  label = F
) & 
  scale_color_gradientn(
    colors = c("orange", "white", "blue"),
    limits = c(0.10, 0.13),
    oob = scales::squish
  ) &
  theme(plot.title = element_blank())
ggsave("Featureplot_Regeneration Score_split.pdf", width = 24, height = 6)



#Merged feature plot for SAGS CNS
FeaturePlot(
  object = zebra, 
  features = "SAG_CNS_Score1", 
  reduction = "umap", 
  label = TRUE,
) + 
  scale_color_gradientn(
    colors = c("orange", "white", "blue"),
    limits = c(0.04, 0.08),
    oob = scales::squish
  ) +
  ggtitle("Sprouting Score_CNS") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave("Featureplot_Sprouting Score_CNS_merge.pdf", width = 8, height = 6)


#Split Feature plot for SAGS CNS
FeaturePlot(
  object = zebra, 
  features = "SAG_CNS_Score1", 
  reduction = "umap", 
  split.by = "Timepoint",       # <-- This is the magic argument
  label = F
) & 
  scale_color_gradientn(
    colors = c("orange", "white", "blue"),
    limits = c(0.04, 0.08),
    oob = scales::squish
  ) &
  theme(plot.title = element_blank())
ggsave("Featureplot_Sprouting Score_CNS_split.pdf", width = 24, height = 6)


#Create csv file for plot using 
metadf<-zebra@meta.data
scoredf<-metadf %>% select(Coarse.Cluster.ID, SAG_PNS_Score1)
score_data_wide<- scoredf %>% group_by(Coarse.Cluster.ID) %>% mutate(row_id=row_number()) %>% ungroup() %>%
  pivot_wider(names_from = Coarse.Cluster.ID, values_from = SAG_PNS_Score1) %>%
  select(-row_id)

write.csv(score_data_wide, file = "SAG_PNS_scores.csv", row.names = FALSE, na = "")

scoredf<-metadf %>% select(Timepoint, SAG_PNS_Score1)
score_data_wide<- scoredf %>% group_by(Timepoint) %>% mutate(row_id=row_number()) %>% ungroup() %>%
  pivot_wider(names_from = Timepoint, values_from = SAG_PNS_Score1) %>%
  select(-row_id)

write.csv(score_data_wide, file = "SAG_PNS_scores_timepoint.csv", row.names = FALSE, na = "")

metadf<-zebra@meta.data
scoredf<-metadf %>% select(Coarse.Cluster.ID, RAG_Score1)
score_data_wide<- scoredf %>% group_by(Coarse.Cluster.ID) %>% mutate(row_id=row_number()) %>% ungroup() %>%
  pivot_wider(names_from = Coarse.Cluster.ID, values_from = RAG_Score1) %>%
  select(-row_id)

write.csv(score_data_wide, file = "RAG_scores.csv", row.names = FALSE, na = "")

metadf<-zebra@meta.data
scoredf<-metadf %>% select(Coarse.Cluster.ID, SAG_CNS_Score1)
score_data_wide<- scoredf %>% group_by(Coarse.Cluster.ID) %>% mutate(row_id=row_number()) %>% ungroup() %>%
  pivot_wider(names_from = Coarse.Cluster.ID, values_from = SAG_CNS_Score1) %>%
  select(-row_id)

write.csv(score_data_wide, file = "SAG_scores_CNS.csv", row.names = FALSE, na = "")
