######################################RUN THIS IN A CLI######################
print("Loading libraries and initializing environment...")
library(Seurat)
library(Signac)
library(JASPAR2020) 
library(TFBSTools)
library(motifmatchr)
library(BSgenome.Drerio.UCSC.danRer11)
library(xlsx)
library(dplyr)
library(chromVAR)
library(ggplot2)
library(future)

# 1. Set the genome up
my_genome <- BSgenome.Drerio.UCSC.danRer11
seqlevelsStyle(my_genome) <- "UCSC"

plan("sequential")
options(future.globals.maxSize = 24000 * 1024^2)
options(java.parameters = "-Xmx8g")
dir.create("footprints", showWarnings = FALSE)

print("Loading multiome Seurat object (this may take a while)...")
multiome <- readRDS("Neuron_Zebrafish_Multiome_complete_080826.rds")
DefaultAssay(multiome) <- "ATAC_fine"

print("Fetching JASPAR core vertebrate motifs...")
pfm <- getMatrixSet(
  x = JASPAR2020,
  opts = list(collection = "CORE", tax_group = 'vertebrates', all_versions = FALSE)
)

print("Cleaning up safe ranges and calculating motif positions natively...")
# 2. Extract peaks and ONLY style them if they are missing the "chr" prefix
safe_ranges <- granges(multiome[["ATAC_fine"]])
if (!any(grepl("^chr", seqlevels(safe_ranges)))) {
  seqlevelsStyle(safe_ranges) <- "UCSC"
}

# 3. Restrict analysis purely to assembled chromosomes (chr1-25 + chrM) to avoid scaffold crashes
standard_chroms <- grep("^chr([0-9]+|M)$", seqlevels(my_genome), value = TRUE)

valid_chroms <- intersect(seqlevels(safe_ranges), standard_chroms)
safe_ranges <- keepSeqlevels(safe_ranges, valid_chroms, pruning.mode = "coarse")
seqlengths(safe_ranges) <- seqlengths(my_genome)[seqlevels(safe_ranges)]
safe_ranges <- trim(safe_ranges)



# 4. Extract Motifs and fix sequence boundaries
all_positions <- Motifs(multiome[["ATAC_fine"]])@positions
original_motif_names <- names(all_positions)

# Strip out the broken scaffolds from the motif object
motif_chroms <- intersect(seqlevels(all_positions), standard_chroms)
all_positions <- keepSeqlevels(all_positions, motif_chroms, pruning.mode = "coarse")

# Inject the true sequence lengths and physically trim out-of-bounds coordinates
suppressWarnings(seqinfo(all_positions) <- seqinfo(my_genome)[seqlevels(all_positions)])
all_positions <- trim(all_positions)

# --- THE FIX: FLATTEN, BUFFER, AND REBUILD ---
# Flatten the 3D GRangesList down to a 1D GRanges vector
flat_positions <- unlist(all_positions)

# Now we can safely extract physical data without the AtomicList crash
motif_seqnames <- as.character(seqnames(flat_positions))
motif_starts <- start(flat_positions)
motif_ends <- end(flat_positions)

# Look up the true maximum length for the specific chromosome each motif is sitting on
chrom_max_lengths <- seqlengths(flat_positions)[motif_seqnames]

# Create a logical mask: keep only motifs that are >500bp away from both edges
safe_margin_mask <- (motif_starts > 500) & (motif_ends < (chrom_max_lengths - 500))
safe_margin_mask[is.na(safe_margin_mask)] <- FALSE

# Apply the filter to drop dangerous edge-case motifs
flat_positions <- flat_positions[safe_margin_mask]

# Rebuild the 3D GRangesList perfectly using the original motif names
all_positions <- split(flat_positions, factor(names(flat_positions), levels = original_motif_names))
# ---------------------------------------------

# Inject the corrected positions back into the Seurat object
Motifs(multiome[["ATAC_fine"]])@positions <- all_positions
pos_names <- names(all_positions)
motif_dict <- Motifs(multiome[["ATAC_fine"]])@motif.names

motif_file <- "Enriched_Motifs_All_Clusters_Split_Timepoint.xlsx"
wb <- loadWorkbook(motif_file)
sheet_names <- names(getSheets(wb))
print(paste("Beginning footprint extraction loop for", length(sheet_names), "sheets..."))

sheet_counter <- 1
for (sheet in sheet_names) {
  print(paste("--------------------------------------------------"))
  print(paste("Processing sheet", sheet_counter, "of", length(sheet_names), ":", sheet))
  
  motifs_df <- read.xlsx(file = motif_file, sheetName = sheet)
  
  if (nrow(motifs_df) > 0) {
    
    raw_top_5 <- as.character(head(motifs_df$motif, 5))
    print(paste("Extracted top motifs from Excel:", paste(raw_top_5, collapse = ", ")))
    
    hyphen_top_5 <- gsub("\\.", "-", raw_top_5)
    
    print("Validating motif keys and checking for ATAC peak overlaps...")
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
    
    target_ids <- sapply(seq_along(raw_top_5)[valid_mask], function(i) {
      if (raw_top_5[i] %in% pos_names) raw_top_5[i] else hyphen_top_5[i]
    })
    
    if (length(target_ids) == 0) {
      print(paste("--> Skipping", sheet, "- Top motifs have 0 valid positions."))
      sheet_counter <- sheet_counter + 1
      next 
    }
    
    print(paste("Running Signac Footprint() function for", length(target_ids), "valid motifs..."))
    
    successful_ids <- c()
    
    for (current_motif in target_ids) {
      print(paste("   Extracting reads for motif:", current_motif))
      tryCatch({
        multiome <- Footprint(
          object = multiome,
          motif.name = current_motif,
          genome = my_genome,
          in.peaks = TRUE 
        )
        successful_ids <- c(successful_ids, current_motif)
      }, error = function(cond) {
        # This will print the TRUE crash reason if Rsamtools fails again
        print(paste("   --> FATAL ERROR for", current_motif, ":", cond$message))
      })
    }
    
    if (length(successful_ids) == 0) {
      print(paste("--> Skipping", sheet, "- All motifs failed footprint extraction."))
      sheet_counter <- sheet_counter + 1
      next
    }
    
    print("Generating PlotFootprint() curves...")
    p <- PlotFootprint(
      object = multiome,
      features = successful_ids,
      group.by = "Timepoint" 
    )
    
    gene_names <- unlist(motif_dict[successful_ids])
    gene_names[is.na(gene_names)] <- successful_ids[is.na(gene_names)]
    
    print("Applying master titles to subplots...")
    if (length(successful_ids) > 1) {
      for (i in seq_along(successful_ids)) {
        p[[i]] <- p[[i]] + ggtitle(gene_names[i]) + 
          theme(plot.title = element_text(hjust = 0.5, face = "bold.italic", size = 14))
      }
    } else {
      p <- p + ggtitle(gene_names[1]) + 
        theme(plot.title = element_text(hjust = 0.5, face = "bold.italic", size = 14))
    }
    
    print(paste("Saving PDF to footprints/footprint_", sheet, ".pdf ...", sep=""))
    ggsave(filename = paste0("footprints/footprint_", sheet, ".pdf"), plot = p, width = 24, height = 12)
    print("--> PDF successfully saved.")
    
  } else {
    print(paste("--> Skipping", sheet, "- Excel sheet is empty (0 rows)."))
  }
  sheet_counter <- sheet_counter + 1
}

print("==================================================")
print("All sheets processed successfully. Script complete.")