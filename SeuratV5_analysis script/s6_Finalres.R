library(dplyr)
library(Seurat)
library(ggplot2)
library(babyplots)
library(scales)
library(RColorBrewer)
zebra<-readRDS("zebrafish_ES_complete_081826.rds")

reduction_meth<-"cca"
zebra<- FindClusters(zebra, resolution = 0.7)
DimPlot(zebra, reduction = paste0("umap.",reduction_meth), label=TRUE, pt.size = 1, repel = T)
ggsave("umap-plot_clusteres-0.7.pdf", width = 8, height =6,  dpi = 300)

DimPlot(zebra, reduction = paste0("umap.",reduction_meth), label=TRUE, pt.size = 1, repel = T, split.by = "Timepoint")
ggsave("umap-plot_clusteres-0.7_split_Timepoint.pdf", width = 15, height =6,  dpi = 300)

zebra$"Condition_Timepoint"<-paste(zebra$Condition,zebra$Timepoint,sep = "_")
zebra$Condition_Timepoint<-factor(zebra$Condition_Timepoint, levels = c("Sox2_Uninj","ES_Uninj","Sox2_1wpi", "ES_1wpi","Sox2_2wpi","ES_2wpi"))

DimPlot(zebra, reduction = paste0("umap.",reduction_meth), label=TRUE, pt.size = 1, repel = T, split.by = "Condition_Timepoint")
ggsave("umap-plot_clusteres-0.7_split_ConditionTimepoint.pdf", width = 25, height =6,  dpi = 300)

table_1<-table(Idents(zebra), zebra$Condition_Timepoint)
table_2<-prop.table(table(Idents(zebra), zebra$Condition_Timepoint), margin = 2)
write.csv(table_1, file ="cellproportion_number_conditiontimepoint.csv")
write.csv(table_2, file ="cellproportion_fraction_conditiontimepoint.csv")

table_1<-table(Idents(zebra), zebra$orig.ident)
table_2<-prop.table(table(Idents(zebra), zebra$orig.ident), margin = 2)
write.csv(table_1, file ="cellproportion_number_condition_timepoint_rep.csv")
write.csv(table_2, file ="cellproportion_fraction_condition_timepoint_rep.csv")



zebra<- RunUMAP(zebra, reduction="integrated.cca", dims=1:50, n.components = 3L, reduction.name = "UMAP_CCA_3D", reduction.key = "UMAPCCA3D_" )
data_umap<-zebra@reductions$UMAP_CCA_3D@cell.embeddings
clusters<-Idents(zebra)
n_color<-length(levels(Idents(zebra)))
color_p<- hue_pal()(n_color)
print(pointCloud(data_umap, "categories", clusters, turntable = T, showUI = T, rotationRate = .005,
                 xScale = 5, yScale = 5,zScale = 5, size = 2, showAxes = T, colorScale = "custom",customColorScale = color_p))
      
saveRDS(zebra, file = 'zebrafish_ES_complete_081826.rds')


