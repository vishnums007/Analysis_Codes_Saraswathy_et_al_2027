library(dplyr)
library(Seurat)
library(ggplot2)
library(patchwork)
library(scCustomize)
library(Signac)
library(GenomicRanges)
library(AnnotationHub)
library(GenomeInfoDb)
library(reticulate)

options(future.globals.maxSize = 48000 * 1024^2)
options(java.parameters = "-Xmx48000m")

object_list<- readRDS(file = "Neuron_Zebrafish_Multiome_complete.rds")

###Calling peaks for individual objects in the list
## I have created a separate conda environment to install macs3. The macs2.path is pointing exactly to
##these locations. The important note is that this script will only work in the shiny server. 
## you have to update your own macs3 path to run in your own machine

bridge_script <- file.path(getwd(), "run_macs3.sh")
DefaultAssay(object_list) <- "ATAC"
peaks <- CallPeaks(
  object = object_list, 
  group.by = "Timepoint",
  macs2.path = bridge_script
)

# PHASE 2: BUILD CONSENSUS MASTER LIST
## Find consesus among peaks in each dataset is crucial for integration.
## this essentially means, we have to rerun this step everytime when we have a new replicate or timepoint
# gr_list <- as(peak_list, "GRangesList")
# all_peaks <- unlist(gr_list)
consensus_peaks <- reduce(peaks)
peak_widths <- width(consensus_peaks)
consensus_peaks <- consensus_peaks[peak_widths < 10000 & peak_widths > 20]
consensus_peaks <- consensus_peaks[grepl("^chr[0-9]+$|^chrM$", seqnames(consensus_peaks))]

# PHASE 3: RE-QUANTIFY AND OVERWRITE ASSAYS
##Now we have to rebuild the ATAC assay based on the consensus peaks. Then, the existing ATAC assay
##will be overwritten


  
  embedded_frags <- Fragments(object_list[["ATAC"]])
  embedded_ann <- Annotation(object_list[["ATAC"]])
  
  new_counts <- FeatureMatrix(
    fragments = embedded_frags, 
    features = consensus_peaks, 
    cells = colnames(object_list)
  )
  
  object_list[["ATAC"]] <- CreateChromatinAssay(
    counts = new_counts, 
    fragments = embedded_frags, 
    annotation = embedded_ann,
    genome = "GRCz11"
  )

saveRDS(object_list, file = "Neuron_Zebrafish_Multiome_complete_080826.rds")
