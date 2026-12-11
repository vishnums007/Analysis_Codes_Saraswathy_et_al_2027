#!/bin/bash
# ---------------------------------------------------------------------------
# CellBender Background Removal Pipeline
# Datasets: Uninjured and 3 dpi Zebrafish Spinal Cord (Multiome)
# ---------------------------------------------------------------------------

# 1. Initialize Conda for bash script execution
# (This is required so 'conda activate' works inside a script)
eval "$(conda shell.bash hook)"

# 2. Activate the dedicated deep learning environment
conda activate cellbender

#Path to cellrange output files
#dir_sox2_uninj1="/path/to/snRNAseq_data/sox2_uninj_rep1/"
#dir_sox2_uninj2="/path/to/snRNAseq_data/sox2_uninj_rep2/"
#dir_sox2_2wpi1="/path/to/snRNAseq_data/sox2_2wpi_rep1/"
#dir_sox2_2wpi2="/path/to/snRNAseq_data/sox2_2wpi_rep2/"

#dir_ES_uninj1="/path/to/snRNAseq_data/2wES_Uninj_Rep1_20260611/"
#dir_ES_uninj2="/path/to/snRNAseq_data/2wES_Uninj_Rep2_20260623/"
#dir_ES_2wpi1="/path/to/snRNAseq_data/2wES_2wpi_Rep1_20260611/"
#dir_ES_2wpi2="/path/to/snRNAseq_data/2wES_2wpi_Rep2_20260623/"

dir_ES_1wpi1="/path/to/snRNAseq_data/Raw_data/1wES_1wpi_Rep1_20260811/"
dir_ES_1wpi2="/path/to/snRNAseq_data/Raw_data/1wES_1wpi_Rep2_20260811/"
dir_sox2_1wpi1="/path/to/snRNAseq_data/Raw_data/sox2_1wpi_rep1/"
dir_sox2_1wpi2="/path/to/snRNAseq_data/Raw_data/sox2_1wpi_rep2/"

echo "Starting CellBender on ES_1wpi1"
cd "${dir_ES_1wpi1}"
cellbender remove-background \
  --input "${dir_ES_1wpi1}/raw_feature_bc_matrix.h5" \
  --output "${dir_ES_1wpi1}/ES_1wpi_rep1_cellbender.h5" \
  --cuda \
  --fpr 0.05\
  --epochs 150
  
echo "Starting CellBender on ES_1wpi2"
cd "${dir_ES_1wpi2}"
cellbender remove-background \
  --input "${dir_ES_1wpi2}/raw_feature_bc_matrix.h5" \
  --output "${dir_ES_1wpi2}/ES_1wpi_rep2_cellbender.h5" \
  --cuda \
  --fpr 0.05\
  --epochs 150
  
echo "Starting CellBender on sox2_1wpi1"
cd "${dir_sox2_1wpi1}"
cellbender remove-background \
  --input "${dir_sox2_1wpi1}/raw_feature_bc_matrix.h5" \
  --output "${dir_sox2_1wpi1}/sox2_1wpi_rep1_cellbender.h5" \
  --cuda \
  --fpr 0.05\
  --epochs 150
  
echo "Starting CellBender on sox2_1wpi2"
cd "${dir_sox2_1wpi2}"
cellbender remove-background \
  --input "${dir_sox2_1wpi2}/raw_feature_bc_matrix.h5" \
  --output "${dir_sox2_1wpi2}/sox2_1wpi_rep2_cellbender.h5" \
  --cuda \
  --fpr 0.05\
  --epochs 150


#echo "Starting CellBender on sox2_uninj1"
#cellbender remove-background \
#  --input "${dir_sox2_uninj1}/raw_feature_bc_matrix.h5" \
#  --output "${dir_sox2_uninj1}/sox2_uninjured_rep1_cellbender.h5" \
#  --cuda \
#  --fpr 0.05\
#  --epochs 150
  
#echo "Starting CellBender on sox2_uninj2"
#cellbender remove-background \
#  --input "${dir_sox2_uninj2}/raw_feature_bc_matrix.h5" \
 # --output "${dir_sox2_uninj2}/sox2_uninjured_rep2_cellbender.h5" \
 # --cuda \
#  --fpr 0.05\
 # --epochs 150
  
#echo "Starting CellBender on sox2_2wpi1"
#cellbender remove-background \
#  --input "${dir_sox2_2wpi1}/raw_feature_bc_matrix.h5" \
#  --output "${dir_sox2_2wpi1}/sox2_2wpi_rep1_cellbender.h5" \
#  --cuda \
#  --fpr 0.05\
#  --epochs 150
  
#echo "Starting CellBender on sox2_2wpi2"
#cellbender remove-background \
 # --input "${dir_sox2_2wpi2}/raw_feature_bc_matrix.h5" \
#  --output "${dir_sox2_2wpi2}/sox2_2wpi_rep2_cellbender.h5" \
 # --cuda \
 # --fpr 0.05\
 # --epochs 150
  
#echo "Starting CellBender on ES_Uninj1"
#cellbender remove-background \
 # --input "${dir_ES_uninj1}/raw_feature_bc_matrix.h5" \
#  --output "${dir_ES_uninj1}/ES_Uninj_rep1_cellbender.h5" \
 # --cuda \
 # --fpr 0.05\
 # --epochs 150
  
#cellbender remove-background \
#  --input "${dir_ES_uninj2}/raw_feature_bc_matrix.h5" \
#  --output "${dir_ES_uninj2}/ES_Uninj_rep2_cellbender.h5" \
#  --cuda \
#  --fpr 0.05\
#  --epochs 150
  
#echo "Starting CellBender on ES_2wpi1"
#cellbender remove-background \
#  --input "${dir_ES_2wpi1}/raw_feature_bc_matrix.h5" \
#  --output "${dir_ES_2wpi1}/ES_2wpi_rep1_cellbender.h5" \
#  --cuda \
#  --fpr 0.05\
#  --epochs 150
  
#echo "Starting CellBender on ES_2wpi2"
#cellbender remove-background \
#  --input "${dir_ES_2wpi2}/raw_feature_bc_matrix.h5" \
#  --output "${dir_ES_2wpi2}/ES_2wpi_rep2_cellbender.h5" \
#  --cuda \
#  --fpr 0.05\
#  --epochs 150
  
  










