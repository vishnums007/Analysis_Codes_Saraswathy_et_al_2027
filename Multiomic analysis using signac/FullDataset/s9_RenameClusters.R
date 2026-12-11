library(dplyr)
library(Seurat)
library(Signac)
library(ggplot2)
library(babyplots)
library(scales)
options(java.parameters = "-Xmx48000m")
library("xlsx")
zebra <- readRDS("Zebrafish_Multiome_0+3+7dpi_complete_071626.rds")
DefaultAssay(zebra) <- "RNA"

file<- read.xlsx(file = "topDEmarkers_onlypos_AssayRNA.xlsx", sheetName = "Cluster.ID" )


##3D umap generation

zebra <- RunUMAP(
  object = zebra, 
  nn.name = "weighted.nn", 
  reduction.name = "wnn.umap_3d", 
  reduction.key = "wnnUMAP3D_",
  n.components = 3L
)


##Coarse labelling
Idents(zebra)<-zebra$seurat_clusters
new.cluster.ids<- file$Coarse.Cluster.ID
names(new.cluster.ids)<- levels(zebra)
zebra<- RenameIdents(zebra, new.cluster.ids)
Idents(zebra)<- factor(Idents(zebra), levels=sort(levels(Idents(zebra))))
zebra@meta.data$"Coarse.Cluster.ID"<- Idents(zebra)
#zebra@meta.data$"merge.ident"<- paste(zebra$orig.ident1,zebra$Cluster.ID,sep = "_")

DimPlot(zebra, reduction = "wnn.umap", label = F, pt.size=1, raster = F)
ggsave("umap-plot_labelled.Coarse.pdf", width = 8, height = 6, dpi = 300)
DimPlot(zebra, reduction = "wnn.umap", label = F, pt.size=1, split.by = "Timepoint",raster = F)
ggsave("umap-plot_labelled.Coarse_split_timepointcondition.pdf", width = 20, height = 6, dpi = 300)


table_1<-table(Idents(zebra), zebra$"Timepoint")
#table_1<-table(Idents(zebra))
table_2<-prop.table(table(Idents(zebra), zebra$"Timepoint"), margin = 2)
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
data_umap<-zebra@reductions$wnn.umap_3d@cell.embeddings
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

DimPlot(zebra, reduction = "wnn.umap", label = F, pt.size=1, raster = F)
ggsave("umap-plot_labelled.fine.pdf", width = 8, height = 6, dpi = 300)

DimPlot(zebra, reduction = "wnn.umap", label = T, pt.size=1, raster = F)+NoLegend()
ggsave("umap-plot_labelled.fine_v2.pdf", width = 8, height = 6, dpi = 300)

DimPlot(zebra, reduction = "wnn.umap", label = T, pt.size=1, raster = F)
ggsave("umap-plot_labelled.fine_v3.pdf", width = 12, height = 6, dpi = 300)

DimPlot(zebra, reduction = "wnn.umap", label = F, pt.size=1, split.by = "Timepoint",raster = F)
ggsave("umap-plot_labelled.fine_split_timepointcondition.pdf", width = 20, height = 6, dpi = 300)

table_1<-table(Idents(zebra), zebra$"Timepoint")
#table_1<-table(Idents(zebra))
table_2<-prop.table(table(Idents(zebra), zebra$"Timepoint"), margin = 2)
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
data_umap<-zebra@reductions$wnn.umap_3d@cell.embeddings
clusters<-Idents(zebra)
n_color<- length(levels(Idents(zebra)))
color_p<- hue_pal()(n_color)
print(pointCloud(data_umap, "categories", clusters, turntable = T, showUI = T, rotationRate = .005,
                 xScale = 5, yScale = 5,zScale = 5, size = 2, showAxes = T, colorScale = "custom",customColorScale = color_p))



saveRDS(zebra, file = "Zebrafish_Multiome_complete_labelled_072726.rds")
