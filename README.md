# Analysis Codes — Saraswathy et al. (2027)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25107017.svg)](https://doi.org/10.5281/zenodo.25107017)

This repository contains the complete set of analysis scripts (`R`, `Bash`, and `ImageJ/Fiji` macros) accompanying **Saraswathy et al. (2027)**. All code is distributed under the **MIT License** — you are welcome to reuse and adapt these scripts by citing the original work.

---

## Repository Structure

```text
Analysis_Codes_Saraswathy_et_al_2027/
├── HCR Signal Colocalization/               # Dual-HCR image quantification (Fiji/ImageJ) & correlation plots (R)
├── Module Scores/                           # Seurat module scoring scripts (cell-type, injury, activity, SAG vs RAG)
├── Multiomic analysis using signac/         # 10x Multiome (snRNA-seq + snATAC-seq) analysis using Signac & Seurat
│   ├── FullDataset/                         # Full spinal cord multiome pipeline (s1–s14 + MACS3 helper)
│   └── Neuronsubset/                        # Dedicated neuronal subset multiome re-analysis (s4–s14)
├── Seurat V5 cross-species converter/       # Cross-species sparse matrix ortholog converter for Seurat v5
├── SeuratV5_analysis script/                # End-to-end snRNA-seq analysis pipeline in Seurat v5 (s1–s10)
├── CITATION.cff                             # Citation metadata (GitHub & Zenodo compatible)
├── LICENSE                                  # MIT License
└── README.md                                # Repository overview and documentation
```

---

## Folder & Script Summary

### 1. [HCR Signal Colocalization](HCR%20Signal%20Colocalization/)
Quantification and correlation analysis of two Hybridization Chain Reaction (HCR) fluorescence signals within a single cell type from 3D z-stack orthogonal projections.

| Script | Language | Description |
| :--- | :---: | :--- |
| [`2hcrOverlap_1celltype_v1.0_012126.ijm`](HCR%20Signal%20Colocalization/2hcrOverlap_1celltype_v1.0_012126.ijm) | ImageJ Macro | Quantifies integrated density and overlap of two HCR channels per cell from 3D orthogonal projection images (`_3D`). |
| [`HCR_correlation_graph_v2.R`](HCR%20Signal%20Colocalization/HCR_correlation_graph_v2.R) | R | Loads `Quantification_summary.csv`, reshapes per-neuron integrated density measurements, and generates correlation plots (`tidyverse`, `ggplot2`). |

---

### 2. [Module Scores](Module%20Scores/)
Seurat `AddModuleScore`-based scoring workflows applied to labeled zebrafish neuronal snRNA-seq datasets across uninjured and post-injury timepoints.

| Script | Language | Description |
| :--- | :---: | :--- |
| [`Celltype_Specificity_Score.R`](Module%20Scores/Celltype_Specificity_Score.R) | R | Computes cell-type specificity module scores using uninjured neuronal populations and evaluates score distributions across timepoints. |
| [`Injury_Score.R`](Module%20Scores/Injury_Score.R) | R | Identifies injury-induced genes (`3 dpi` & `7 dpi` vs. `Control`) and computes an injury response module score across neuronal clusters. |
| [`NeuronalActivity_Score.R`](Module%20Scores/NeuronalActivity_Score.R) | R | Calculates a neuronal activity module score using zebrafish orthologs of activity-regulated genes and visualizes spatial/UMAP patterns. |
| [`SAGvsRAG_Score.R`](Module%20Scores/SAGvsRAG_Score.R) | R | Computes and compares Sprouting-Associated Gene (SAG) vs. Regeneration-Associated Gene (RAG) module scores across neuronal subpopulations. |

---

### 3. [Multiomic analysis using signac](Multiomic%20analysis%20using%20signac/)
Joint snRNA-seq and snATAC-seq (10x Genomics Multiome) analysis pipelines built with **Seurat v5** and **Signac** on the zebrafish genome (`GRCz11` / `danRer11`).

#### 3a. [FullDataset](Multiomic%20analysis%20using%20signac/FullDataset/) *(16 scripts — run in sequential order `s1` → `s14`)*

| Step / Script | Language | Description |
| :--- | :---: | :--- |
| [`s1_cellbender.sh`](Multiomic%20analysis%20using%20signac/FullDataset/s1_cellbender.sh) | Bash | Ambient RNA removal from raw multiome count matrices using CellBender (GPU/CUDA). |
| [`s2_Qualitycheck.R`](Multiomic%20analysis%20using%20signac/FullDataset/s2_Qualitycheck.R) | R | Loads CellBender RNA matrices and ATAC fragments, attaches Ensembl `GRCz11` annotations, creates paired RNA+ATAC Seurat objects, and filters low-quality nuclei. |
| [`s3_DoubletFinder.R`](Multiomic%20analysis%20using%20signac/FullDataset/s3_DoubletFinder.R) | R | Identifies and removes putative doublets per sample using `DoubletFinder`. |
| [`s4_PeakCalling.R`](Multiomic%20analysis%20using%20signac/FullDataset/s4_PeakCalling.R) | R | Calls chromatin accessibility peaks per sample via MACS3 (invoked through `run_macs3.sh`) and rebuilds peak matrices. |
| [`run_macs3.sh`](Multiomic%20analysis%20using%20signac/FullDataset/run_macs3.sh) | Bash | Wrapper script bridging Signac's `CallPeaks()` to a Conda-installed `macs3` executable. |
| [`s5_Integrate_Multiome.R`](Multiomic%20analysis%20using%20signac/FullDataset/s5_Integrate_Multiome.R) | R | Integrates RNA and ATAC modalities across samples/timepoints (Harmony + WNN multimodal integration). |
| [`s6_FindClusteres_Multiome.R`](Multiomic%20analysis%20using%20signac/FullDataset/s6_FindClusteres_Multiome.R) | R | Sweeps clustering resolutions (`0.1`–`2.0`) and generates `clustree` diagnostics and UMAPs. |
| [`s7_FindTopMarkers.R`](Multiomic%20analysis%20using%20signac/FullDataset/s7_FindTopMarkers.R) | R | Computes average RNA expression and differential marker genes across multiome clusters. |
| [`s8_MarkerComparison.R`](Multiomic%20analysis%20using%20signac/FullDataset/s8_MarkerComparison.R) | R | Compares cluster markers against curated zebrafish spinal cord cell-type marker databases. |
| [`s9_RenameClusters.R`](Multiomic%20analysis%20using%20signac/FullDataset/s9_RenameClusters.R) | R | Assigns coarse and fine cell-type identities and generates 2D/3D WNN UMAP visualizations. |
| [`s10_FindTopPeaks.R`](Multiomic%20analysis%20using%20signac/FullDataset/s10_FindTopPeaks.R) | R | Re-calls MACS3 peaks by fine cluster identities and identifies differentially accessible peaks (DAPs). |
| [`s10.1_Expression analysis.R`](Multiomic%20analysis%20using%20signac/FullDataset/s10.1_Expression%20analysis.R) | R | Performs cell-type/timepoint RNA expression profiling, summary statistics, and visualization. |
| [`s11_LinkingPeaks.R`](Multiomic%20analysis%20using%20signac/FullDataset/s11_LinkingPeaks.R) | R | Computes peak-to-gene regulatory linkages (`LinkPeaks`) correlating ATAC accessibility with target gene expression. |
| [`s12_Motif analysis.R`](Multiomic%20analysis%20using%20signac/FullDataset/s12_Motif%20analysis.R) | R | Adds `JASPAR2020` motif matrices (`BSgenome.Drerio.UCSC.danRer11`) and computes `chromVAR` TF motif activity and enrichment. |
| [`s13_CCAN_analysis.R`](Multiomic%20analysis%20using%20signac/FullDataset/s13_CCAN_analysis.R) | R | Constructs cis-co-accessibility networks (CCANs) using `cicero` and `monocle3`. |
| [`s14_Subset.R`](Multiomic%20analysis%20using%20signac/FullDataset/s14_Subset.R) | R | Subsets neuronal populations from the labeled full multiome object for downstream neuronal re-analysis. |

#### 3b. [Neuronsubset](Multiomic%20analysis%20using%20signac/Neuronsubset/) *(11 scripts — run in sequential order `s4` → `s14`)*

| Step / Script | Language | Description |
| :--- | :---: | :--- |
| [`s4_PeakCalling.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s4_PeakCalling.R) | R | Calls neuron-specific ATAC peaks using MACS3 on the subsetted neuronal object. |
| [`s5_Integrate_Multiome.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s5_Integrate_Multiome.R) | R | Re-integrates RNA and ATAC modalities within the neuronal subset. |
| [`s6_FindClusteres_Multiome.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s6_FindClusteres_Multiome.R) | R | Evaluates clustering resolutions (`0.1`–`2.0`) for fine-grained neuronal subclustering. |
| [`s7_FindTopMarkers.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s7_FindTopMarkers.R) | R | Identifies marker genes and average expression across neuronal subclusters. |
| [`s8_MarkerComparison.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s8_MarkerComparison.R) | R | Cross-references neuronal subcluster markers with zebrafish neuronal marker databases. |
| [`s9_RenameClusters.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s9_RenameClusters.R) | R | Applies coarse and fine neuronal subtype labels and exports 2D/3D UMAPs. |
| [`s10_FindTopPeaks.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s10_FindTopPeaks.R) | R | Calls cluster-specific ATAC peaks and performs differential accessibility testing across neuronal subtypes. |
| [`s11_LinkingPeaks.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s11_LinkingPeaks.R) | R | Links neuron-specific regulatory peaks to target gene expression. |
| [`s12_Motif analysis.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s12_Motif%20analysis.R) | R | Performs `JASPAR2020` motif matching and `chromVAR` TF activity analysis in neurons. |
| [`s13_Footprint analysis.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s13_Footprint%20analysis.R) | R | Runs CLI-ready transcription factor footprinting (`Footprint`) on neuronal ATAC profiles. |
| [`s14_CCAN_analysis.R`](Multiomic%20analysis%20using%20signac/Neuronsubset/s14_CCAN_analysis.R) | R | Builds neuronal cis-co-accessibility networks (CCANs) with `cicero` and `monocle3`. |

---

### 4. [Seurat V5 cross-species converter](Seurat%20V5%20cross-species%20converter/)
Utility for translating gene symbols in Seurat v5 sparse count matrices across species for cross-species transcriptomic comparisons.

| Script | Language | Description |
| :--- | :---: | :--- |
| [`Sparse_matrix_homologe_converter_seurat5_092326.R`](Seurat%20V5%20cross-species%20converter/Sparse_matrix_homologe_converter_seurat5_092326.R) | R | Converts zebrafish Seurat v5 sparse count matrices (`@layers$counts`) into target-species orthologs (e.g., `hsapiens`, `mmusculus`) using `gprofiler2`. |

---

### 5. [SeuratV5_analysis script](SeuratV5_analysis%20script/)
End-to-end snRNA-seq analysis workflow implemented in **Seurat v5** *(10 scripts — run in sequential order `s1` → `s10`)*.

| Step / Script | Language | Description |
| :--- | :---: | :--- |
| [`s1_cellbender.sh`](SeuratV5_analysis%20script/s1_cellbender.sh) | Bash | Removes ambient RNA background from raw 10x `.h5` count matrices using CellBender. |
| [`s2_Qualitycheck.R`](SeuratV5_analysis%20script/s2_Qualitycheck.R) | R | Imports CellBender-filtered matrices via `scCustomize`, calculates QC metrics, and filters nuclei. |
| [`s3_DoubletFinder.R`](SeuratV5_analysis%20script/s3_DoubletFinder.R) | R | Detects and removes doublets from each snRNA-seq library using `DoubletFinder`. |
| [`s4_Integrate.R`](SeuratV5_analysis%20script/s4_Integrate.R) | R | Performs `SCTransform` normalization and multi-method dataset integration (CCA, Harmony, FastMNN). |
| [`s5_Clusteres.R`](SeuratV5_analysis%20script/s5_Clusteres.R) | R | Tests multiple clustering resolutions and visualizes cluster stability with `clustree`. |
| [`s6_Finalres.R`](SeuratV5_analysis%20script/s6_Finalres.R) | R | Finalizes cluster resolution (`0.7`) and generates 2D/3D UMAP plots split by timepoint. |
| [`s7_FindTopMarkers.R`](SeuratV5_analysis%20script/s7_FindTopMarkers.R) | R | Joins RNA layers and calculates cluster average expression and positive DE markers. |
| [`s8_MarkerComparison.R`](SeuratV5_analysis%20script/s8_MarkerComparison.R) | R | Matches cluster markers against the reference zebrafish spinal cord cell-type database. |
| [`s9_Renameclusters.R`](SeuratV5_analysis%20script/s9_Renameclusters.R) | R | Assigns coarse and fine cell-type annotations and exports 2D/3D UMAP embeddings. |
| [`s10_Expression analysis.R`](SeuratV5_analysis%20script/s10_Expression%20analysis.R) | R | Performs differential expression, cell-type/timepoint quantification, Venn overlaps, and QC summary metrics. |

---

## Key Software & Dependencies

- **R** (`Seurat` v5, `Signac`, `DoubletFinder`, `scCustomize`, `sctransform`, `harmony`, `SeuratWrappers`, `batchelor`, `clustree`, `cicero`, `monocle3`, `chromVAR`, `JASPAR2020`, `TFBSTools`, `motifmatchr`, `BSgenome.Drerio.UCSC.danRer11`, `AnnotationHub`, `GenomicRanges`, `GenomeInfoDb`, `gprofiler2`, `tidyverse`, `ggplot2`, `patchwork`, `babyplots`, `ggvenn`, `ggVennDiagram`, `xlsx`, `future`)
- **Command-line / Python tools:** `CellBender`, `MACS3` (via Conda)
- **Imaging:** `Fiji` / `ImageJ` (for `.ijm` macro)

## Usage Notes

- Local and HPC directory paths have been replaced with generic placeholders (e.g., `/path/to/multiomics_data/`, `/path/to/snRNAseq_data/`, `/path/to/miniconda3/envs/macs_env/`). Update these paths to match your local environment before executing.
- For multiome peak calling (`s4_PeakCalling.R` and `s10_FindTopPeaks.R`), ensure `run_macs3.sh` is executable (`chmod +x run_macs3.sh`) and points to your `macs3` environment.

---

## License & Citation

This project is licensed under the **MIT License** — see the [LICENSE](LICENSE) file for details.

**Reuse Policy:** You are free to use, modify, and distribute this code under the MIT License; **please cite the original work** when reusing or adapting any scripts from this repository:

```bibtex
@software{saraswathy_2027_analysis_codes,
  author       = {Saraswathy, Vishnu Muraleedharan},
  title        = {Analysis Codes — Saraswathy et al. (2027)},
  year         = 2027,
  version      = {1.0.0},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25107017},
  url          = {https://doi.org/10.5281/zenodo.25107017}
}
```

*(You can also use GitHub's **"Cite this repository"** button, powered by [`CITATION.cff`](CITATION.cff).)*
