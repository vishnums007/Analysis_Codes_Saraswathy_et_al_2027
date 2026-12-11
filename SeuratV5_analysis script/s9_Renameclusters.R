library(dplyr)
library(Seurat)
library(ggplot2)
library(babyplots)
library(scales)
options(java.parameters = "-Xmx48000m")
library("xlsx")
zebra <- readRDS("zebrafish_ES_complete_081826.rds")
DefaultAssay(zebra)<-"RNA"

file<- read.xlsx(file = "topDEmarkers_onlypos_AssayRNA.xlsx", sheetName = "Cluster.ID" )

##Coarse labelling
Idents(zebra)<-zebra$seurat_clusters
new.cluster.ids<- file$Coarse.Cluster.ID
names(new.cluster.ids)<- levels(zebra)
zebra<- RenameIdents(zebra, new.cluster.ids)
Idents(zebra)<- factor(Idents(zebra), levels=sort(levels(Idents(zebra))))
zebra@meta.data$"Coarse.Cluster.ID"<- Idents(zebra)
#zebra@meta.data$"merge.ident"<- paste(zebra$orig.ident1,zebra$Cluster.ID,sep = "_")

DimPlot(zebra, reduction = "umap.cca", label = F, pt.size=1, raster = F)
ggsave("umap-plot_labelled.Coarse.pdf", width = 8, height = 6, dpi = 300)
DimPlot(zebra, reduction = "umap.cca", label = F, pt.size=1, split.by = "Condition_Timepoint",raster = F)
ggsave("umap-plot_labelled.Coarse_split_timepointcondition.pdf", width = 30, height = 6, dpi = 300)


table_1<-table(Idents(zebra), zebra$"Condition_Timepoint")
#table_1<-table(Idents(zebra))
table_2<-prop.table(table(Idents(zebra), zebra$"Condition_Timepoint"), margin = 2)
#table_2<-prop.table(table(Idents(zebra)))
write.csv(table_1, file ="cellproportion_number_labelled.Coarse.csv")
write.csv(table_2, file ="cellproportion_fraction_labelled.Coarse.csv")

table_1<-table(Idents(zebra), zebra$"orig.ident")
#table_1<-table(Idents(zebra))
table_2<-prop.table(table(Idents(zebra), zebra$"orig.ident"), margin = 2)
#table_2<-prop.table(table(Idents(zebra)))
write.csv(table_1, file ="cellproportion_number_labelled.Coarse_split-reps.csv")
write.csv(table_2, file ="cellproportion_fraction_labelled.Coarse_split-reps.csv")

##3D umap generation
data_umap<-zebra@reductions$UMAP_CCA_3D@cell.embeddings
clusters<-Idents(zebra)
n_color<- length(levels(Idents(zebra)))
color_p<- hue_pal()(n_color)
print(pointCloud(data_umap, "categories", clusters, turntable = T, showUI = T, rotationRate = .005,
                 xScale = 5, yScale = 5,zScale = 5, size = 2, showAxes = T, colorScale = "custom",customColorScale = color_p))


##Fine labelling
Idents(zebra)<-zebra$seurat_clusters
new.cluster.ids<- file$Fine.Cluster.ID
names(new.cluster.ids)<- levels(zebra)
zebra<- RenameIdents(zebra, new.cluster.ids)
Idents(zebra)<- factor(Idents(zebra), levels=sort(levels(Idents(zebra))))
zebra@meta.data$"Fine.Cluster.ID"<- Idents(zebra)
#zebra@meta.data$"merge.ident"<- paste(zebra$orig.ident1,zebra$Cluster.ID,sep = "_")

DimPlot(zebra, reduction = "umap.cca", label = F, pt.size=1, raster = F)
ggsave("umap-plot_labelled.fine.pdf", width = 12, height = 6, dpi = 300)
DimPlot(zebra, reduction = "umap.cca", label = F, pt.size=1, split.by = "Condition_Timepoint",raster = F)
ggsave("umap-plot_labelled.fine_split_timepointcondition.pdf", width = 30, height = 6, dpi = 300)

table_1<-table(Idents(zebra), zebra$"Condition_Timepoint")
#table_1<-table(Idents(zebra))
table_2<-prop.table(table(Idents(zebra), zebra$"Condition_Timepoint"), margin = 2)
#table_2<-prop.table(table(Idents(zebra)))
write.csv(table_1, file ="cellproportion_number_labelled.Fine.csv")
write.csv(table_2, file ="cellproportion_fraction_labelled.Fine.csv")

table_1<-table(Idents(zebra), zebra$"orig.ident")
#table_1<-table(Idents(zebra))
table_2<-prop.table(table(Idents(zebra), zebra$"orig.ident"), margin = 2)
#table_2<-prop.table(table(Idents(zebra)))
write.csv(table_1, file ="cellproportion_number_labelled.Fine_split-reps.csv")
write.csv(table_2, file ="cellproportion_fraction_labelled.Fine_split-reps.csv")


##3D umap generation
data_umap<-zebra@reductions$UMAP_CCA_3D@cell.embeddings
clusters<-Idents(zebra)
n_color<- length(levels(Idents(zebra)))
color_p<- hue_pal()(n_color)
print(pointCloud(data_umap, "categories", clusters, turntable = T, showUI = T, rotationRate = .005,
                 xScale = 5, yScale = 5,zScale = 5, size = 2, showAxes = T, colorScale = "custom",customColorScale = color_p))


saveRDS(zebra, file = "zebrafish_ES_complete_081826.rds")
