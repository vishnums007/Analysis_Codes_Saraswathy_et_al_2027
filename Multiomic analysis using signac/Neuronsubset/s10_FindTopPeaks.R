library(Signac)
library(Seurat)
library(GenomicRanges)
library(ggplot2)
library(patchwork)
library(dplyr)
options(java.parameters = "-Xmx8g")
library(xlsx)
options(future.globals.maxSize = 48000 * 1024^2)


multiome <- readRDS("Neuron_Zebrafish_Multiome_complete_080826.rds")
DefaultAssay(multiome)<-"ATAC"

#calling peaks using macs3 using the fine cluster id
Idents(multiome)<-multiome$Fine.Cluster.ID
dir.create("macs3_fine_peaks", showWarnings = FALSE)
bridge_script <- file.path(getwd(), "run_macs3.sh")
fine_peaks <- CallPeaks(
  object = multiome, 
  group.by = "Fine.Cluster.ID",
  outdir = "macs3_fine_peaks",
  macs2.path = bridge_script ,# this script will lead to the conda environment for macs3
  cleanup=F
)

#Quantify the fragments for these newly defined peaks across all cells
fine_counts <- FeatureMatrix(
  fragments = Fragments(multiome),
  features = fine_peaks,
  cells = colnames(multiome)
)

#now creating a new atac assay with counts and fragments
multiome[["ATAC_fine"]] <- CreateChromatinAssay(
  counts = fine_counts,
  fragments = Fragments(multiome),
  annotation = Annotation(multiome)
)
#seqinfo(multiome[["ATAC_fine"]]) <- seqinfo(multiome[["ATAC"]])
DefaultAssay(multiome) <- "ATAC_fine"
saveRDS(multiome, file = "Neuron_Zebrafish_Multiome_complete_080826.rds")


#Preparing for calling differential expressed peaks in each cluster at 7dpi
#compared to the uninjured timepoint.

#multiome$Timepoint <- sapply(X = strsplit(colnames(multiome), "_"), FUN = `[`, 1)
multiome$"Celltype_Timepoint"<-paste(multiome$Fine.Cluster.ID,multiome$Timepoint,sep = "_")
write.csv(multiome@meta.data, "meta.csv")
Idents(multiome)<-multiome$Celltype_Timepoint
cell_types <- unique(multiome$Fine.Cluster.ID)
da_peaks_list <- list()

#Calculating the differentially accessible peaks in 7 dpi vs 0 dpi
for (cell in cell_types) {
  # Construct the exact group names for the math
  ident_7dpi <- paste(cell, "7dpi", sep = "_")
  ident_Uninj <- paste(cell, "Uninj", sep = "_")
  # Use tryCatch to prevent the loop from crashing if a rare cell type is missing from one timepoint
  tryCatch({
    print(paste("Calculating DA peaks for:", cell, "..."))
    
    # Calculate DA Peaks
    markers <- FindMarkers(
      object = multiome,
      ident.1 = ident_7dpi,
      ident.2 = ident_Uninj,
      min.pct = 0.05, 
      test.use = "LR", 
      latent.vars = "nCount_ATAC" 
    )
    
    # Clean up the output and store it
    if(nrow(markers) > 0) {
      markers$cell_type <- cell
      markers$peak <- rownames(markers)
      da_peaks_list[[cell]] <- markers
    }
    
  }, error = function(e) {
    print(paste("Skipped", cell, "- Not enough cells in both timepoints to compare."))
  })
}


##if you want to compare a cluster with everyother cluster
all_da_peaks <- FindAllMarkers(
  object = multiome,
  min.pct = 0.05,
  test.use = "LR",
  latent.vars = "nCount_ATAC",
  only.pos = TRUE 
)
all_da_peaks$FDR <- p.adjust(all_da_peaks$p_val, method = "fdr")
saveRDS(all_da_peaks, file = "Top_DApeaks_fineID_split_Timepoint.rds")

## Since standard Bonferroni correction is not suitable for ATAC seq reads, we need to
## Calculate False Discovery Rate (FDR), specifically the Benjamini-Hochberg procedure
#For future analysis, we will only consider this FDR to study significant peaks


##Now calculating global DA peaks across all cells at 7 dpi vs Uninjured

global_da_peaks_3dpi <- FindMarkers(
  object = multiome,
  assay = "ATAC_fine",
  group.by = "Timepoint",
  ident.1 = "3dpi",
  ident.2 = "Uninj",
  test.use = "LR",                           
  latent.vars = "nCount_ATAC",        
  min.pct = 0.05                             
)


global_da_peaks_7dpi <- FindMarkers(
  object = multiome,
  assay = "ATAC_fine",
  group.by = "Timepoint",
  ident.1 = "7dpi",
  ident.2 = "Uninj",
  test.use = "LR",                           
  latent.vars = "nCount_ATAC",        
  min.pct = 0.05                             
)

global_da_peaks_7v3dpi <- FindMarkers(
  object = multiome,
  assay = "ATAC_fine",
  group.by = "Timepoint",
  ident.1 = "7dpi",
  ident.2 = "3dpi",
  test.use = "LR",                           
  latent.vars = "nCount_ATAC",        
  min.pct = 0.05                             
)

global_da_peaks<-list(global_da_peaks_3dpi, global_da_peaks_7dpi, global_da_peaks_7v3dpi)
names(global_da_peaks)<-c("3dpi vs Uninjured", "7dpi vs Uninjured", "7dpi vs 3dpi")
saveRDS(global_da_peaks, file = "Top_GlobalDApeaks_Timepoint.rds")

global_da_peaks<-global_da_peaks_7dpi

global_da_peaks <- global_da_peaks %>%
  mutate(
    Significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Opened at 7dpi",
      p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Closed at 7dpi",
      TRUE ~ "Not Significant"
    )
  )

opened_n <- sum(global_da_peaks$Significance == "Opened at 7dpi", na.rm = TRUE)
closed_n <- sum(global_da_peaks$Significance == "Closed at 7dpi", na.rm = TRUE)

volcano_plot <- ggplot(global_da_peaks, aes(x = avg_log2FC, y = -log10(p_val_adj), color = Significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Closed at 7dpi" = "royalblue", "Opened at 7dpi" = "firebrick3", "Not Significant" = "grey80")) +
  theme_minimal() +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  
  # Use Inf to anchor to corners, then adjust inward using hjust and vjust
  annotate("text", x = -Inf, y = Inf, label = paste0("n = ", closed_n), color = "royalblue", fontface = "bold", size = 5, hjust = -0.2, vjust = 1.5) +
  annotate("text", x = Inf, y = Inf, label = paste0("n = ", opened_n), color = "firebrick3", fontface = "bold", size = 5, hjust = 1.2, vjust = 1.5) +
  
  labs(
    title = "Global Chromatin Accessibility: 7dpi vs Uninjured",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-Value"
  ) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(volcano_plot)
ggsave("Global_DA_Volcano_Plot_7dpivsUninjured.pdf", plot = volcano_plot, width = 8, height = 6)


global_da_peaks<-global_da_peaks_3dpi 

global_da_peaks <- global_da_peaks %>%
  mutate(
    Significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Opened at 3dpi",
      p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Closed at 3dpi",
      TRUE ~ "Not Significant"
    )
  )

opened_n <- sum(global_da_peaks$Significance == "Opened at 3dpi", na.rm = TRUE)
closed_n <- sum(global_da_peaks$Significance == "Closed at 3dpi", na.rm = TRUE)

volcano_plot <- ggplot(global_da_peaks, aes(x = avg_log2FC, y = -log10(p_val_adj), color = Significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Closed at 3dpi" = "royalblue", "Opened at 3dpi" = "firebrick3", "Not Significant" = "grey80")) +
  theme_minimal() +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  
  # Use Inf to anchor to corners, then adjust inward using hjust and vjust
  annotate("text", x = -Inf, y = Inf, label = paste0("n = ", closed_n), color = "royalblue", fontface = "bold", size = 5, hjust = -0.2, vjust = 1.5) +
  annotate("text", x = Inf, y = Inf, label = paste0("n = ", opened_n), color = "firebrick3", fontface = "bold", size = 5, hjust = 1.2, vjust = 1.5) +
  
  labs(
    title = "Global Chromatin Accessibility: 3dpi vs Uninjured",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-Value"
  ) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(volcano_plot)
ggsave("Global_DA_Volcano_Plot_3dpivsUninjured.pdf", plot = volcano_plot, width = 8, height = 6)



global_da_peaks<-global_da_peaks_7v3dpi 

global_da_peaks <- global_da_peaks %>%
  mutate(
    Significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Opened at 7dpi",
      p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Closed at 7dpi",
      TRUE ~ "Not Significant"
    )
  )

opened_n <- sum(global_da_peaks$Significance == "Opened at 7dpi", na.rm = TRUE)
closed_n <- sum(global_da_peaks$Significance == "Closed at 7dpi", na.rm = TRUE)

volcano_plot <- ggplot(global_da_peaks, aes(x = avg_log2FC, y = -log10(p_val_adj), color = Significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Closed at 7dpi" = "royalblue", "Opened at 7dpi" = "firebrick3", "Not Significant" = "grey80")) +
  theme_minimal() +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  
  # Use Inf to anchor to corners, then adjust inward using hjust and vjust
  annotate("text", x = -Inf, y = Inf, label = paste0("n = ", closed_n), color = "royalblue", fontface = "bold", size = 5, hjust = -0.2, vjust = 1.5) +
  annotate("text", x = Inf, y = Inf, label = paste0("n = ", opened_n), color = "firebrick3", fontface = "bold", size = 5, hjust = 1.2, vjust = 1.5) +
  
  labs(
    title = "Global Chromatin Accessibility: 7dpi vs 3dpi",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-Value"
  ) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(volcano_plot)
ggsave("Global_DA_Volcano_Plot_7dpivs3dpi.pdf", plot = volcano_plot, width = 8, height = 6)
#################################################################################################################
##Calculating iNeuron specific DA peaks
Idents(multiome)<-multiome$Coarse.Cluster.ID

ident1<-c("iNeurons")
ident2<-setdiff( paste0(levels(Idents(multiome))),ident1)

iNeuron_da_peaks_vs_allNeurons<- FindMarkers(
  object = multiome,
  assay = "ATAC_fine",
  ident.1 = ident1,
  ident.2 = ident2,
  test.use = "LR",                           
  latent.vars = "nCount_ATAC",        
  min.pct = 0.05                             
)

### In order to study differentially accessible peaks of iNeurons between timepoint and cell type. we have to 
## call peaks again
multiome$Coarse_Celltype_Timepoint<-paste(multiome$Coarse.Cluster.ID,multiome$Timepoint, sep = "_")
unique(multiome$Coarse_Celltype_Timepoint)
Idents(multiome)<-multiome$Coarse_Celltype_Timepoint
multiome$Coarse_Celltype_Timepoint<-factor(multiome$Coarse_Celltype_Timepoint, levels = sort(unique(multiome$Coarse_Celltype_Timepoint)))
unique(Idents(multiome))
#calling peaks using macs3 using the fine cluster id

dir.create("macs3_coarse_timepoint_peaks", showWarnings = FALSE)
bridge_script <- file.path(getwd(), "run_macs3.sh")
fine_peaks <- CallPeaks(
  object = multiome, 
  group.by = "Coarse_Celltype_Timepoint",
  outdir = "macs3_coarse_timepoint_peaks",
  macs2.path = bridge_script ,# this script will lead to the conda environment for macs3
  cleanup=F
)

#Quantify the fragments for these newly defined peaks across all cells
fine_counts <- FeatureMatrix(
  fragments = Fragments(multiome),
  features = fine_peaks,
  cells = colnames(multiome)
)

#now creating a new atac assay with counts and fragments
multiome[["ATAC_Coarse_Timepoint"]] <- CreateChromatinAssay(
  counts = fine_counts,
  fragments = Fragments(multiome),
  annotation = Annotation(multiome)
)

#seqinfo(multiome[["ATAC_fine"]]) <- seqinfo(multiome[["ATAC"]])
DefaultAssay(multiome) <- "ATAC_Coarse_Timepoint"
saveRDS(multiome, file = "Neuron_Zebrafish_Multiome_complete_080826.rds")

Idents(multiome)<-multiome$Coarse_Celltype_Timepoint
ids<-paste0(unique(Idents(multiome)))
ids[grep("iNeurons",paste0(unique(Idents(multiome))))]

iNeuron_da_peaks_3vs_uninj<- FindMarkers(
  object = multiome,
  assay = "ATAC_Coarse_Timepoint",
  ident.1 = "iNeurons_3dpi",
  ident.2 = "iNeurons_Uninj",
  test.use = "LR",                           
  latent.vars = "nCount_ATAC",        
  min.pct = 0.05                             
)

iNeuron_da_peaks_7vs_uninj<- FindMarkers(
  object = multiome,
  assay = "ATAC_Coarse_Timepoint",
  ident.1 = "iNeurons_7dpi",
  ident.2 = "iNeurons_Uninj",
  test.use = "LR",                           
  latent.vars = "nCount_ATAC",        
  min.pct = 0.05                             
)

iNeuron_da_peaks_7vs3<- FindMarkers(
  object = multiome,
  assay = "ATAC_Coarse_Timepoint",
  ident.1 = "iNeurons_7dpi",
  ident.2 = "iNeurons_3dpi",
  test.use = "LR",                           
  latent.vars = "nCount_ATAC",        
  min.pct = 0.05                             
)


iNeuron_da_peaks<-list(iNeuron_da_peaks_vs_allNeurons,iNeuron_da_peaks_3vs_uninj,
                       iNeuron_da_peaks_7vs_uninj,iNeuron_da_peaks_7vs3)
names(iNeuron_da_peaks)<-c("iNeuron_da_peaks_vs_allNeurons", "iNeuron_da_peaks_3vs_uninj", 
                          "iNeuron_da_peaks_7vs_uninj","iNeuron_da_peaks_7vs3")
saveRDS(iNeuron_da_peaks, file = "iNeuron_DApeaks.rds")


global_da_peaks<-iNeuron_da_peaks_7vs3

global_da_peaks <- global_da_peaks %>%
  mutate(
    Significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Opened in iNeurons",
      p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Closed in iNeurons",
      TRUE ~ "Not Significant"
    )
  )
#write.csv(global_da_peaks,"da_peaks_iNeuron7vs3.csv")
opened_n <- sum(global_da_peaks$Significance == "Opened in iNeurons", na.rm = TRUE)
closed_n <- sum(global_da_peaks$Significance == "Closed in iNeurons", na.rm = TRUE)

volcano_plot <- ggplot(global_da_peaks, aes(x = avg_log2FC, y = -log10(p_val_adj), color = Significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Closed in iNeurons" = "royalblue", "Opened in iNeurons" = "firebrick3", "Not Significant" = "grey80")) +
  theme_minimal() +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  
  # Use Inf to anchor to corners, then adjust inward using hjust and vjust
  annotate("text", x = -Inf, y = Inf, label = paste0("n = ", closed_n), color = "royalblue", fontface = "bold", size = 5, hjust = -0.2, vjust = 1.5) +
  annotate("text", x = Inf, y = Inf, label = paste0("n = ", opened_n), color = "firebrick3", fontface = "bold", size = 5, hjust = 1.2, vjust = 1.5) +
  
  labs(
    title = "Global Chromatin Accessibility: iNeurons 7 dpi vs 3 dpi",
    x = "Log2 Fold Change",
    y = "-Log10 Adjusted P-Value"
  ) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

print(volcano_plot)
ggsave("iNeuron_DA_Volcano_Plot_7 dpi vs 3 dpi.pdf", plot = volcano_plot, width = 8, height = 6)


#####################################################################################################
#####################################

###Creating a heatmap to know overall accessiblity at each time point

 
wb <- readRDS("Top_GlobalDApeaks_Timepoint.rds")

sheet_names <- names(wb)

da_peaks_list <- c()

for (sheet in sheet_names) {
  
  df <- wb[[sheet]]
  print(df)
  if (nrow(df) > 0) {
    
    # Force unique column names just to be safe
    colnames(df) <- make.names(colnames(df), unique = TRUE)
    df$"peak"<-rownames(df)
    # Run the strict statistical filter and pull the explicit column
    sig_peaks <- df %>%
      filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.5) %>%
      arrange(p_val_adj) %>%
      head(100) %>% 
      pull(peak)
    
    da_peaks_list <- unique(c(da_peaks_list, sig_peaks))
  }
}


ordered_da_peaks <- intersect(rownames(multiome[["ATAC_fine"]]), da_peaks_list)

multiome <- ScaleData(
  multiome, 
  features = ordered_da_peaks, 
  assay = "ATAC_fine"
)

Idents(multiome)<-multiome$Coarse.Cluster.ID
DoHeatmap(
  object = multiome,
  features = ordered_da_peaks,
  assay = "ATAC_fine",
  slot = "scale.data",
  angle = 90,           
  size = 3,             
  disp.min = -2,        
  disp.max = 2          
) +
  scale_fill_viridis_c(option = "viridis", name = "Accessibility") +
  ggtitle("Single-Cell Chromatin Accessibility (All Cells)") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_blank() 
  )+NoLegend()


ggsave("Heatmap_DA_All_Cells_coarse.pdf",  width = 24, height = 12, limitsize = FALSE)

saveRDS(multiome, file = "Neuron_Zebrafish_Multiome_complete_080826.rds")
