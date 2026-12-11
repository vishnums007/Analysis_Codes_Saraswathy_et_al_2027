#!/bin/bash
# ---------------------------------------------------------------------------
# CellBender Background Removal Pipeline
# Datasets: Uninjured and 3 dpi Zebrafish Spinal Cord (Multiome)
# ---------------------------------------------------------------------------

# 1. Initialize Conda for bash script execution
eval "$(conda shell.bash hook)"

# 2. Activate the dedicated deep learning environment
conda activate cellbender

#Path to cellrange output files
#dir_uninj1="/path/to/multiomics_data/uninjured_rep1_260607/"
#dir_uninj2="/path/to/multiomics_data/Uninjured_rep2_20260626/"
#dir_3dpi1="/path/to/multiomics_data/3dpi_rep1_260608/"
#dir_7dpi1="/path/to/multiomics_data/7dpi_rep1_20260626/"
dir_3dpi2="/path/to/multiomics_data/3dpi_rep2_20260713/"
dir_7dpi2="/path/to/multiomics_data/7dpi_rep2_20260713/"

#running uninjured sample

#echo "Starting CellBender on uninj1"
#cd "${dir_uninj1}"
#cellbender remove-background \
 # --input "${dir_uninj1}/raw_feature_bc_matrix.h5" \
 # --output "${dir_uninj1}/multiome_uninjured_rep1_cellbender.h5" \
 # --cuda \
 # --fpr 0.05 \
 # --expected-cells 12000 \
 # --total-droplets-included 37000 \
 # --exclude-feature-types Peaks \
 # --epochs 150 \
 # --checkpoint "${dir_uninj1}/ckpt.tar.gz" 
  
  
#echo "Starting CellBender on uninj2"
#cd "${dir_uninj2}"
#cellbender remove-background \
#  --input "${dir_uninj2}/raw_feature_bc_matrix.h5" \
#  --output "${dir_uninj2}/multiome_uninjured_rep2_cellbender.h5" \
 # --cuda \
 # --fpr 0.05 \
 # --expected-cells 7600 \
 # --total-droplets-included 27600 \
 # --exclude-feature-types Peaks \
 # --epochs 150 \
 # --checkpoint "${dir_uninj2}/ckpt.tar.gz" 
  
#echo "Starting CellBender on 3dpi1"
#cd "${dir_3dpi1}"
#cellbender remove-background \
#  --input "${dir_3dpi1}/raw_feature_bc_matrix.h5" \
 # --output "${dir_3dpi1}/multiome_3dpi_rep1_cellbender.h5" \
 # --cuda \
 # --fpr 0.05 \
 # --expected-cells 7500 \
 # --total-droplets-included 27500 \
 # --exclude-feature-types Peaks \
 # --epochs 150 \
 # --checkpoint "${dir_3dpi1}/ckpt.tar.gz" \

  
#echo "Starting CellBender on 7dpi_rep1"
#cd "${dir_7dpi1}"
#cellbender remove-background \
#  --input "${dir_7dpi1}/raw_feature_bc_matrix.h5" \
 # --output "${dir_7dpi1}/multiome_7dpi_rep1_cellbender.h5" \
 # --cuda \
 # --fpr 0.05 \
 # --expected-cells 18245 \
#  --total-droplets-included 38500 \
 # --exclude-feature-types Peaks \
 # --epochs 150 \
 # --checkpoint "${dir_7dpi1}/ckpt.tar.gz" \
  
  
  echo "Starting CellBender on 3dpi_rep2"
cd "${dir_3dpi2}"
cellbender remove-background \
  --input "${dir_3dpi2}/raw_feature_bc_matrix.h5" \
  --output "${dir_3dpi2}/multiome_3dpi_rep2_cellbender.h5" \
  --cuda \
  --fpr 0.05 \
  --expected-cells 13000 \
  --total-droplets-included 33500 \
  --exclude-feature-types Peaks \
  --epochs 150 \
  --checkpoint "${dir_3dpi2}/ckpt.tar.gz" \

  
echo "Starting CellBender on 7dpi_rep2"
cd "${dir_7dpi2}"
cellbender remove-background \
  --input "${dir_7dpi2}/raw_feature_bc_matrix.h5" \
  --output "${dir_7dpi2}/multiome_7dpi_rep2_cellbender.h5" \
  --cuda \
  --fpr 0.05 \
  --expected-cells 11000 \
  --total-droplets-included 31500 \
  --exclude-feature-types Peaks \
  --epochs 150 \
  --checkpoint "${dir_7dpi2}/ckpt.tar.gz" \
 
