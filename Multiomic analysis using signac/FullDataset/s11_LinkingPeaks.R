library(dplyr)
library(Seurat)
library(Signac)
library(ggplot2)
library(patchwork)
library(BSgenome.Drerio.UCSC.danRer11)
library(GenomeInfoDb)
library(future)
plan("multicore", workers = 10)
options(future.globals.maxSize = 48000 * 1024^2)



multiome <- readRDS("Zebrafish_Multiome_complete_labelled_072726.rds")
DefaultAssay(multiome) <- "ATAC_fine"


## Since region stats strictly works on UCSC genome (Chr1, Chr2 ..) which has different gene annotation style
## that ensembl (1, 2), we strictly need to find a work around for calculating the GC stats. 

#Extracting the peak and annotating like UCSC
peak_ranges <- granges(multiome[["ATAC_fine"]])
seqlevelsStyle(peak_ranges) <- "UCSC"
#Cleaning the peaks before calculations
common_chroms <- intersect(seqlevels(peak_ranges), seqlevels(BSgenome.Drerio.UCSC.danRer11))
seqlengths(peak_ranges)[common_chroms] <- seqlengths(BSgenome.Drerio.UCSC.danRer11)[common_chroms]
peak_ranges_trimmed <- trim(peak_ranges)
#Calculate the GC stats 
gc_stats <- RegionStats(
  object = peak_ranges_trimmed , 
  genome = BSgenome.Drerio.UCSC.danRer11
)
#and add it back to the seurat object
row.names(gc_stats)<- row.names(multiome[["ATAC_fine"]][[]])
multiome[["ATAC_fine"]][[]]<-gc_stats



###omg now probably we are ready to link genes to the peaks!!
multiome <- LinkPeaks(
  object = multiome,
  peak.assay = "ATAC_fine",
  expression.assay = "RNA"
)


multiome@assays$ATAC_coarse@links

Idents(multiome)<-multiome$Coarse.Cluster.ID

#Making coverage plots to show the links and the gene

##first extract the optimal range
full_anno <- Annotation(multiome)
clean_anno <- full_anno[full_anno$gene_name == "gap43"]
Chromosome<-as.character(seqnames(clean_anno))
region_up<-start(clean_anno@ranges)
region_down<-end(clean_anno@ranges)


CoveragePlot(
  object = multiome,
  region = "gap43",
  features = "gap43",
  expression.assay = "SCT",
  extend.upstream = 10000,
  extend.downstream = 10000
)

ggsave("Coverage_plot_gap43.pdf", width = 10, height = 8)


CoveragePlot(
  object = multiome,
  region = genes,
  features = genes,
  expression.assay = "SCT",
  extend.upstream = 10000,
  extend.downstream = 10000
)

ggsave("Coverage_plot_iNeuron genes.pdf", width = 30, height = 30)


genes<-c("gap43","atf3","sox11b","syt11b", "vamp4")
saveRDS(multiome, file = "Zebrafish_Multiome_complete_labelled_072726.rds")

##### Finding genes associated with global DA peaks calculate in S10
links_gr <- multiome@assays$ATAC_fine@links
all_links <- data.frame(
  peak = links_gr$peak,
  gene = links_gr$gene,
  score = links_gr$score,
  pvalue = links_gr$pvalue,
  stringsAsFactors = FALSE
)
saveRDS(all_links, "Functional_ATAC_RNA_Links_Backup.rds")

# 2. Load your pre-calculated DA peaks list
wb <- readRDS("Top_GlobalDApeaks_Timepoint.rds")

# Initialize containers for our outputs
linked_dataframes <- list()
genes_for_go <- list()

for (comp in names(wb)) {
  print(paste("Processing functional links for:", comp))
  
  # Extract the dataframe and ensure peaks are a column
  df <- wb[[comp]]
  df$peak <- rownames(df)
  
  # Determine dynamic labels based on the contrast name
  if (comp == "3dpi vs Uninjured") {
    up_label <- "Opened at 3dpi"
    down_label <- "Closed at 3dpi"
  } else if (comp == "7dpi vs Uninjured") {
    up_label <- "Opened at 7dpi"
    down_label <- "Closed at 7dpi"
  } else if (comp == "7dpi vs 3dpi") {
    up_label <- "Higher at 7dpi"
    down_label <- "Higher at 3dpi"
  }
  
  # 4. Filter, label, and map to genes
  processed_df <- df %>%
    mutate(
      Significance = case_when(
        p_val_adj < 0.05 & avg_log2FC > 0.5 ~ up_label,
        p_val_adj < 0.05 & avg_log2FC < -0.5 ~ down_label,
        TRUE ~ "Not Significant"
      )
    ) %>%
    filter(Significance != "Not Significant") %>%
    left_join(all_links, by = "peak") %>%
    filter(!is.na(gene)) # Keep only peaks with a proven RNA link
  
  # Store the annotated dataframe for Excel export
  linked_dataframes[[comp]] <- processed_df
  
  # 5. Extract strictly UNIQUE genes for each direction to prevent GO math skewing
  up_genes <- unique(processed_df$gene[processed_df$Significance == up_label])
  down_genes <- unique(processed_df$gene[processed_df$Significance == down_label])
  
  # Save to our master GO list
  genes_for_go[[up_label]] <- up_genes
  genes_for_go[[down_label]] <- down_genes
  
  print(paste("  ->", up_label, "linked genes:", length(up_genes)))
  print(paste("  ->", down_label, "linked genes:", length(down_genes)))
}

is_first_sheet <- TRUE
for (comp in names(linked_dataframes)) {
  xlsx::write.xlsx(
    x = linked_dataframes[[comp]], 
    file = "Multiome_Linked_DA_Peaks_Summary.xlsx", 
    sheetName = comp, 
    append = !is_first_sheet, 
    row.names = FALSE
  )
  is_first_sheet <- FALSE
}

###Some theory to read while you wait...
## GC percent is very crucial factor in determining the biological relevance of this ATAC data
## Tn5 transposase has bias towards cutting GC-rich region
##Library amplification can bias against heavily GC- or AT-rich region
## Transcription Start Sites and Core promoters literally sit at CpG islands
## GC content also increase the tightness of histone wrapping thereby accessiblity

## All this to say that if you confidently wants to say peaks are enriched in region of your gene x, 
##LinkPeaks function has to confirm that it's not by chance and because of weird GC%.
##So it calculates the probability of that particular peak being at that region of gene X, by 
## by comparing other similar sized and GC-rich peaks!! Hooray !! 
