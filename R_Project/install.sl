#!/bin/bash
#SBATCH --job-name=install_R_libs
#SBATCH --output=install_R_libs.out
#SBATCH --error=install_R_libs.err
#SBATCH --time=01:00:00
#SBATCH --partition=defq

module load R/4.4.1-gfbf-2023b  # Load the R version specified by the admin

# Set up the R library path
export R_LIBS=/data/s.maanan/myLibs/R_LIBS

# Run the R script to install necessary packages
Rscript InstallPackages.R
