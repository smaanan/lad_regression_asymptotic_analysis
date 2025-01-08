#!/bin/bash
#SBATCH --job-name=data_processing
#SBATCH --output=data_processing.out
#SBATCH --error=data_processing.err
#SBATCH --time=48:00:00
#SBATCH --partition=mediumq
#SBATCH --cpus-per-task=20
#SBATCH --mem=32G

module load R/4.4.1-gfbf-2023b  # Load the R version specified by the admin

# Set up the R library path
export R_LIBS=/data/s.maanan/myLibs/R_LIBS

# Run the R script
Rscript commands.R

