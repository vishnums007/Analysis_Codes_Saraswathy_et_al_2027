library(Seurat)
library(Signac)
library(JASPAR2020) 
library(TFBSTools)
library(motifmatchr)
library(BSgenome.Drerio.UCSC.danRer11)
my_genome <- BSgenome.Drerio.UCSC.danRer11
seqlevelsStyle(my_genome) <- "UCSC"
options(java.parameters = "-Xmx8g")
library(xlsx)
library(dplyr)
library(chromVAR)
library(ggplot2)
library(future)
plan("multicore", workers = availableCores() - 1)
options(future.globals.maxSize = 24000 * 1024^2)
dir.create("footprints")
dir.create("motifplots")
multiome <- readRDS("Neuron_Zebrafish_Multiome_complete_080826.rds")
DefaultAssay(multiome) <- "ATAC_fine"
Idents(multiome) <- multiome$Celltype_Timepoint

##Extracting the Position Frequency Matrices (PFMs) from the database
pfm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(collection = "CORE", tax_group = 'vertebrates', all_versions = FALSE)
)



multiome<-AddMotifs(multiome, genome = BSgenome.Drerio.UCSC.danRer11, pfm=pfm)



#first we need to load previous calculated differentially accessible peaks.
#if you are running the same R session as previous step, it must have alread save in the variable
da_peaks_df <- readRDS("Top_DApeaks_fineID_split_Timepoint.rds")

## Looping through each to extract the data

output_file <- "Enriched_Motifs_All_Clusters_Split_Timepoint.xlsx"
is_first_sheet <- TRUE
feat_meta <- multiome[["ATAC_fine"]][[]]
valid_gc_peaks <- rownames(feat_meta)[!is.na(feat_meta$GC.percent)]

# Extract all unique cluster names from the FindAllMarkers output
clusters <- unique(da_peaks_df$cluster)

for (cluster_name in clusters) {
  
  safe_cell_name <- gsub("/", "_", as.character(cluster_name))
  
  # Filter the massive dataframe down to just the current cell type
  df <- da_peaks_df %>% filter(cluster == cluster_name)
  
  # Isolate significant opening peaks 
  # (Note: Updated FDR to p_val_adj to match standard FindAllMarkers output)
  opening_peaks <- df %>%
    filter(p_val_adj < 0.05 & avg_log2FC > 0) %>%
    pull(gene)
  
  # --- THE FIX: Remove any NA peaks before testing ---
  opening_peaks <- intersect(opening_peaks, valid_gc_peaks)
  # ---------------------------------------------------
  
  if (length(opening_peaks) > 10) {
    
    print(paste("Calculating motif enrichment for", safe_cell_name, "..."))
    
    enriched_motifs <- FindMotifs(
      object = multiome,
      features = opening_peaks
    )
    
    enriched_motifs <- enriched_motifs %>% 
      filter(p.adjust < 0.05)
    
    # Save to Excel
    write.xlsx(
      x = enriched_motifs,
      file = output_file,
      sheetName = safe_cell_name,
      append = !is_first_sheet, 
      row.names = TRUE 
    )
    
    is_first_sheet <- FALSE 
    print(paste("Successfully saved sheet:", safe_cell_name))
    
  } else {
    print(paste("Skipping", safe_cell_name, "- Not enough valid open peaks to test."))
  }
}

## We will make motifplot for top motifs identified for each cluster
motif_file <- "Enriched_Motifs_All_Clusters_Split_Timepoint.xlsx"
wb <- loadWorkbook(motif_file)
sheet_names <- names(getSheets(wb))


for (sheet in sheet_names) {
  
  # Read the specific cluster's data using read.xlsx
  motifs_df <- read.xlsx(file = motif_file, sheetName = sheet)
  
  # Safety check: Ensure the sheet actually has data
  if (nrow(motifs_df) > 0) {
    
    # Extract the top 5 JASPAR IDs from the first column
    top_5_ids <- head(motifs_df[[1]], 5)
    
    # Generate the sequence logos
    p <- MotifPlot(
      object = multiome,
      motifs = top_5_ids
    )
    
    # Add a clean title to the top of the page
    p <- p + ggtitle(paste("Top Opening Motifs:", sheet)) + 
      theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))
    
    # CRITICAL: You MUST use print() inside a loop to draw the plot to the PDF
    print(p)
    ggsave(paste0("motifplots/","motifplot","_",sheet,".pdf"),width = 6, height = 6)
    
  } else {
    print(paste("Skipping", sheet, "- No motifs to plot."))
  }
}


saveRDS(multiome, "Neuron_Zebrafish_Multiome_complete_080826.rds")
