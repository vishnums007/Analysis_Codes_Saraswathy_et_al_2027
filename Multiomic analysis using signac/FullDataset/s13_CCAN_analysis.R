library(cicero)
library(monocle3)
library(Signac)
library(Seurat)
library(SeuratWrappers)
library(BSgenome.Drerio.UCSC.danRer11)
library(GenomeInfoDb)
library(future)
plan("multicore", workers = 10)
options(future.globals.maxSize = 24000 * 1024^2)

multiome <- readRDS("Zebrafish_Multiome_complete_labelled_072726.rds")
DefaultAssay(multiome) <- "ATAC_fine"

genome_info <- seqinfo(BSgenome.Drerio.UCSC.danRer11)
genome_df <- data.frame(
  chr = seqnames(genome_info),
  length = seqlengths(genome_info)
)

#creating monocle cds\

cds <- as.cell_data_set(x = multiome, assay = "ATAC_fine")

#building cicero

cicero_cds <- make_cicero_cds(
  cds = cds,
  reduced_coordinates = reducedDims(cds)[["WNN.UMAP"]]
)

#run cicero
conns <- run_cicero(
  cds = cicero_cds,
  genomic_coords = genome_df
)
write.csv(conns, file = "cicero_connections.csv", row.names = FALSE)

#generating connections
ccans <- generate_ccans(conns)

#saving to the seurat object
links <- ConnectionsToLinks(conns = conns, ccans = ccans)
Links(multiome[["ATAC_fine"]]) <- links

# Extracting ranges of interest to make coverage plot
peak_anno<-Annotation(multiome[["ATAC_fine"]])
goi<- peak_anno[grep("syt11b", peak_anno$gene_name)]
seqnames(goi)
ranges(goi)

CoveragePlot(multiome, region = "16-28842414-28842881")
ggsave("coaccessibilty_syt11b.pdf", width = 12, height = 8)



saveRDS(multiome, "Zebrafish_Multiome_complete_labelled_072726.rds")
