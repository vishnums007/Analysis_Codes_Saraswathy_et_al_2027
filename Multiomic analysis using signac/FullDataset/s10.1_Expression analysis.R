library(dplyr)
library(Seurat)
library(Signac)
library(ggplot2)
library(babyplots)
library(scales)
options(java.parameters = "-Xmx48000m")
library("xlsx")



zebra <- readRDS("Zebrafish_Multiome_complete_labelled_072726.rds")
Idents(zebra)

zebra$"Coarse.Cluster.ID.Timepoint"<-paste(zebra$Coarse.Cluster.ID,zebra$Condition_Timepoint, sep = "_")
zebra$"Fine.Cluster.ID.Timepoint"<-paste(zebra$Fine.Cluster.ID,zebra$Condition_Timepoint, sep = "_")
saveRDS(zebra, file = "zebrafish_ES_complete_081826.rds")

cluster.averages <- AverageExpression(zebra, group.by = "Coarse.Cluster.ID.Timepoint")
write.csv(cluster.averages$RNA, file = "Average_RNA_expression_splittimepoint_RNA_coarse.csv")

cluster.averages <- AverageExpression(zebra, group.by = "Fine.Cluster.ID.Timepoint")
write.csv(cluster.averages$RNA, file = "Average_RNA_expression_splittimepoint_RNA_fine.csv")





#subsetting
Idents(zebra)<-zebra$Coarse.Cluster.ID
unique(Idents(zebra))
subdata<- subset(zebra, idents = c("Neurons"))
saveRDS(subdata,file ="Neurons_zebrafish_ES_complete_081926.rds" )

Idents(sox2_cells)<-sox2_cells$Timepoint
table_1<- table(Idents(sox2_cells))
write.csv(table_1,"msx1b_cell number.csv")

#topmarkers
topmarkers<- FindAllMarkers(zebra, min.pct = 0.25, only.pos = T)
write.xlsx(topmarkers, file = "topDEmarkers_onlypos_labelled_fine_RNA.xlsx", sheetName = "Topmarkers", append = T)
top5<- topmarkers %>% group_by(cluster) %>% top_n(n=10, wt=avg_log2FC)
top5<- unique(top5$gene)
DotPlot(zebra, features = top5, dot.scale = 8)+RotatedAxis()


#venn diagram
file<- read.xlsx(file = "c11sox2 vs c1 endo-peri.xlsx", sheetName = "Sheet1")
A<-file[,1]
A<-unique(A)
A<- A[!is.na(A)]
B<-file[,2]
B<-unique(B)
B<- B[!is.na(B)]
C<-file[,3]
C<-unique(C)
C<- C[!is.na(C)]
D<-file[,4]
D<-unique(D)
D<- D[!is.na(D)]
E<-file[,5]
E<-unique(E)
E<- E[!is.na(E)]


c0<- list(A,B)
names(c0)<- c("c1_endo-peri","c11-sox2")
ggvenn(c0, fill_color = c("blue","magenta"), digits = 2, stroke_size = 0.5, set_name_size = 4, text_size = 3)

#Organize the topmarkers for reading into marker scoring algorithm
file<- read.xlsx(file = "topDEmarkers_labelled_onlypos_SCT.xlsx", sheetName = "Topmarkers" )
nclusters<- unique(file$cluster)
#org <- matrix(nrow = as.integer(length(file$gene)/2), ncol = length(nclusters), dimnames = list(NULL,paste0("c", nclusters)))
org <- matrix(nrow = as.integer(length(file$gene)/2), ncol = length(nclusters), dimnames = list(NULL,nclusters))
x=1
r=1
for ( i in 1: length(file$gene)){
  check1<-file$cluster[i]==nclusters[x]
  if (check1==T){
    org[r,x]<- file$gene[i]
    r=r+1
  }else if (check1==F){
    x=x+1
    org[1,x]<- file$gene[i]
    r=2
  }
}
write.xlsx(org, file = "topDEmarkers_labelled_onlypos_SCT.xlsx", sheetName = "Organized", append = T, row.names = F, showNA = F)

#known markers plots


km2<-c("elavl4","TENM2","snap25a","ncam2","msi1","lrp5","dla","notch1b",
      "gfap","pkd1b","cfap57","slc4a10a", "cspg4","dscamb","sema5a","traf4a","mpz","mbpa","slc44a1b","mag",
      "lgals9l1", "ptprc","cd74a","csf1ra", "col1a1b","col1a1a","plpp3","col1a2","igf1rb","col4a1")
genes<-c("psma3","psme3","rab35b","rac1a")
genes<- c("TCIM (1 of many)","tcima","TCIM")

DotPlot(zebra, features = genes, dot.scale = 8)+RotatedAxis()+scale_color_gradient2(low = "blue", mid = "white",high = "red" )
DotPlot(zebra, features = genes, dot.scale = 8, split.by = "Timepoint",cols = c("blue","blue","blue","blue","blue"))+RotatedAxis()


np<- file$Neural.Progenitors
np<-unique(np)
np<-np[!is.na(np)]
DotPlot(zebra, features = np[1:50], dot.scale = 8)+RotatedAxis()+scale_color_gradient2(low = "blue", mid = "white",high = "red" )
FeaturePlot(multiome,features = c("gap43","atf3"), order = T, pt.size = 1,reduction = "wnn.umap", assay = "RNA")
ggsave("Featureplot_iNeuron_markers.pdf", width = 12,height = 6)

#Dotplots
file<- read.xlsx(file = "GeneList_Angiogenesis.xlsx", sheetName = "Sheet1")

genes<- c("ctgfa","mstnb","mstna","twist1a","twist1b")
genes<- c("col1a1a","col1a1b","col1a2")
genes<- file$zgene.name
genes<- unique(genes)
DotPlot(zebra, features = genes[1:41], dot.scale = 8)+RotatedAxis()
DotPlot(zebra, features = genes[1:41], dot.scale = 8, split.by = "Timepoint", cols =c("blue","blue","blue","blue"))+RotatedAxis()

DotPlot(zebra, features = c("bach1a","bach1b"), dot.scale = 8, split.by = "Timepoint",cols =c("blue","blue","blue","blue"))+RotatedAxis()
# label cells
Idents(neurons)
c19_cells<- WhichCells(neurons, idents= 14)
z<-zebra@meta.data
z$iNeuron.Cluster.ID<-NA
x=1
for (i in row.names(z)){
  if(is.element(i, c19_cells)){
    z[i,16]<-"iNeurons"
  }else{
    z[i,16]<-as.character(zebra$Fine.Cluster.ID[i])
  }
}


zebra$iNeuron.Cluster.ID[is.na(zebra$iNeuron.Cluster.ID)]<-zebra$Fine.Cluster.ID
write.csv(zebra@meta.data,"test.csv")

#featureplot
FeaturePlot(zebra, features = c("tcima"),order = T, pt.size = 1, split.by = "Timepoint", label = T)



# merge plots
Idents(zebra)<- zebra$orig.ident1
#DimPlot(zebra, reduction = "umap", label=F,  pt.size = 1, cells=c("Control","1 wpi"),order = c("Control","1 wpi", "3 wpi", "6 wpi"), cols = c("gray1", "deeppink3",
#                                                                                                                   "deepskyblue","gray"))

zebra<-subset(zebra, idents = c("1 wpi","3 wpi"))
DimPlot(zebra, reduction = "umap", label=F,  pt.size = 1,order = c("3 wpi","1 wpi"), cols = c( "deepskyblue","deeppink3"))
                                                                                                                                    
#topmarker dotplots
topmarkers<- read.xlsx(file = "topDEmarkers_labelled_onlypos_RNA.xlsx", sheetName = "Topmarkers")
top5<- topmarkers %>% group_by(cluster) %>% top_n(n=5, wt=avg_log2FC)
top5<- top5$gene
DotPlot(zebra, features = top5, dot.scale = 8)+RotatedAxis()+scale_color_gradient2(low = "blue", mid = "white",high = "red" )


#heatmap
topmarkers<- read.xlsx(file = "topDEmarkers_labelled_onlypos_SCT.xlsx", sheetName = "Topmarkers")
top5<- topmarkers %>% group_by(cluster) %>% top_n(n=10, wt=avg_log2FC)
top5<- top5$gene

DoHeatmap(zebra, features = top5, assay = "SCT")



#qc matrix
Idents(zebra)<- zebra$Coarse.Cluster.ID
VlnPlot(zebra, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "nCount_ATAC", "TSS.enrichment","nucleosome_signal"), ncol = 3, pt.size = 0)
ggsave("qc_matrix_coarse_labelled.pdf", width = 15, height = 10)


#brooke genes
bg<- read.xlsx(file = "apolipoprotein family for database searches.xlsx", sheetName = "Zebrafish")
bg<- bg$Zebrafish.gene.name
dir.create("For Brooke/Zebrafish/Featureplot_split")
for ( i in bg){
   loc<-file.path(paste0("For Brooke/Zebrafish/Featureplot_split/","Featureplot_",i,".pdf"))
   pdf(file =loc, width = 26, height = 6 )
   print(FeaturePlot(zebra, features = i,order = T, pt.size = 1, split.by = "orig.ident1"))
   dev.off()
}
p<-"For Brooke/Zebrafish/Dotplot"
dir.create(p)
DotPlot(zebra, features = bg, dot.scale = 8, split.by = "orig.ident1", cols =c("blue","blue","blue","blue"))+RotatedAxis()
#DotPlot(zebra, features = genes[1:50], dot.scale = 8, split.by = "orig.ident1", cols =c("magenta","magenta","magenta","magenta"))+RotatedAxis()
bg<-unique(bg)
DotPlot(zebra, features = bg, dot.scale = 8)+RotatedAxis()+scale_color_gradient2(low = "blue", mid="white",high = "red" )

#violin plot
VlnPlot(zebra, features = "ednraa", ncol = 2)

#unique marker selection
loc<- "Glia-ERG subset/Unique marker identification/BG.7/Unique_marker_BG.7.xlsx"
file<- read.xlsx(file = loc, sheetName = "Step 2")
marker<-file$BG.7
marker<- unique(marker[!is.na(marker)])
DotPlot(zebra, features = marker, dot.scale = 8)+RotatedAxis()+scale_color_gradient2(low = "blue", mid="white",high = "red" )

#RNASeq Features
ncells<-length(rownames(zebra@meta.data))
avg_nUMI<-mean(zebra@meta.data$nCount_RNA)
avg_nGenes<-mean(zebra@meta.data$nFeature_RNA)
avg_nMitoper<-mean(zebra@meta.data$percent.mt)

data<- matrix(nrow = 5, ncol = 1)
rownames(data)<-c("Dataset", "No. of cells", "Average no. of UMIs/cell",  "Average no. of genes/cell",
                  "Average mito percent/cell")
data[1,1]<-"x"
data[2,1]<-ncells
data[3,1]<-avg_nUMI
data[4,1]<-avg_nGenes
data[5,1]<-avg_nMitoper

seqdata<-paste0("RNAseqFeatures_",".csv")
write.csv(data,file=seqdata)


table_1<-table(Idents(zebra), zebra$"Timepoint")