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
multiome <- readRDS("Zebrafish_Multiome_complete_labelled_072726.rds")
DefaultAssay(multiome) <- "ATAC_fine"
Idents(multiome) <- multiome$Celltype_Timepoint

##Extracting the Position Frequency Matrices (PFMs) from the database
pfm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(collection = "CORE", tax_group = 'vertebrates', all_versions = FALSE)
)


## Again jasper works with UCSC style. So we have to extract and convert, ##I wonder, why ?!
mranges <- granges(multiome[["ATAC_fine"]])
seqlevelsStyle(mranges) <- "UCSC"
common_chroms <- intersect(seqlevels(mranges), seqlevels(BSgenome.Drerio.UCSC.danRer11))
seqlengths(mranges)[common_chroms] <- seqlengths(BSgenome.Drerio.UCSC.danRer11)[common_chroms]
mranges <- trim(mranges)

#create a separate motif matrix and object now
##Scan the peaks in the dataset for these motifs 
motif_matrix <- CreateMotifMatrix(
  features = mranges,
  pwm = pfm,
  genome = BSgenome.Drerio.UCSC.danRer11
)

rownames(motif_matrix) <- rownames(multiome[["ATAC_fine"]])

motif_obj <- CreateMotifObject(
  data = motif_matrix,
  pwm = pfm
)


# add them to the Seurat object
Motifs(multiome[["ATAC_fine"]]) <- motif_obj


#first we need to load previous calculated differentially accessible peaks.
#if you are running the same R session as previous step, it must have alread save in the variable
da_peaks_df <- readRDS("Top_DApeaks_fineID_split_Timepoint.rds")

## Looping through each to extract the data

output_file <- "Enriched_Motifs_3dpi_vs_0dpi_All_Cells.xlsx"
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
motif_file <- "Enriched_Motifs_3dpi_vs_0dpi_All_Cells.xlsx"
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



### Since we calculate differentially enriched motifs, now we can 
##also calculate the footprints for the same

#first calculating the motif positions
## ofcourse you have to keep changing chromosome formats back and forth.. I hate this now

safe_ranges <- granges(multiome[["ATAC_fine"]])
valid_chroms <- intersect(seqlevels(safe_ranges), seqlevels(BSgenome.Drerio.UCSC.danRer11))
safe_ranges <- keepSeqlevels(safe_ranges, valid_chroms, pruning.mode = "coarse")
seqlengths(safe_ranges) <- seqlengths(BSgenome.Drerio.UCSC.danRer11)[seqlevels(safe_ranges)]
safe_ranges <- trim(safe_ranges)
all_positions <- Motifs(multiome[["ATAC_fine"]])@positions
pos_names <- names(all_positions)

motif_file <- "Enriched_Motifs_3dpi_vs_0dpi_All_Cells.xlsx"
wb <- loadWorkbook(motif_file)
sheet_names <- names(getSheets(wb))
motif_dict <- Motifs(multiome[["ATAC_fine"]])@motif.names

for (sheet in sheet_names) {
  
  motifs_df <- read.xlsx(file = motif_file, sheetName = sheet)
  
  if (nrow(motifs_df) > 0) {
    
    # Extract top 5 JASPAR IDs from Excel
    raw_top_5 <- as.character(head(motifs_df$motif, 5))
    print(raw_top_5)
    
    # Convert dots to hyphens to match Signac format (e.g., MA0632.2 -> MA0632-2)
    hyphen_top_5 <- gsub("\\.", "-", raw_top_5)
    
    # Identify which IDs match valid keys in @positions AND overlap ATAC peaks
    valid_mask <- sapply(seq_along(raw_top_5), function(i) {
      key <- if (raw_top_5[i] %in% pos_names) {
        raw_top_5[i]
      } else if (hyphen_top_5[i] %in% pos_names) {
        hyphen_top_5[i]
      } else {
        NULL
      }
      
      if (!is.null(key)) {
        overlapping_motifs <- subsetByOverlaps(all_positions[[key]], safe_ranges)
        length(overlapping_motifs) > 0
      } else {
        FALSE
      }
    })
    
    # Keep the correct Signac-compatible keys
    target_ids <- sapply(seq_along(raw_top_5)[valid_mask], function(i) {
      if (raw_top_5[i] %in% pos_names) raw_top_5[i] else hyphen_top_5[i]
    })
    
    if (length(target_ids) == 0) {
      print(paste("Skipping", sheet, "- Top motifs have 0 valid positions."))
      next 
    }
    
    print(paste("Calculating footprint data for", sheet, "..."))
    
    # Initialize an empty vector to store motifs that successfully process
    successful_ids <- c()
    
    # Isolate each motif in a tryCatch loop so one failure doesn't break everything
    for (current_motif in target_ids) {
      tryCatch({
        multiome <- Footprint(
          object = multiome,
          motif.name = current_motif,
          genome = my_genome,
          in.peaks = TRUE 
        )
        successful_ids <- c(successful_ids, current_motif)
      }, error = function(cond) {
        print(paste("--> Skipping motif", current_motif, "due to fragment extraction error."))
      })
    }
    
    # Safety check: Did any motifs survive footprinting?
    if (length(successful_ids) == 0) {
      print(paste("Skipping", sheet, "- All motifs failed footprint extraction."))
      next
    }
    
    # Generate footprint curves ONLY for the motifs that worked
    p <- PlotFootprint(
      object = multiome,
      features = successful_ids,
      group.by = "Timepoint" 
    )
    
    # Retrieve gene names for titles
    gene_names <- unlist(motif_dict[successful_ids])
    gene_names[is.na(gene_names)] <- successful_ids[is.na(gene_names)]
    
    # Apply master titles to subplots
    if (length(successful_ids) > 1) {
      for (i in seq_along(successful_ids)) {
        p[[i]] <- p[[i]] + ggtitle(gene_names[i]) + 
          theme(plot.title = element_text(hjust = 0.5, face = "bold.italic", size = 14))
      }
    } else {
      p <- p + ggtitle(gene_names[1]) + 
        theme(plot.title = element_text(hjust = 0.5, face = "bold.italic", size = 14))
    }
    
    print(p)
    ggsave(filename = paste0("footprints/footprint_", sheet, ".pdf"), plot = p, width = 24, height = 12)
    print(paste("Successfully saved footprint plot for:", sheet))
    
  } else {
    print(paste("Skipping", sheet, "- No motifs to plot."))
  }
}


saveRDS(multiome, "Zebrafish_Multiome_complete_labelled_072726.rds")
