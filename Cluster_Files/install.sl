#!/bin/bash
#SBATCH --job-name=install_R_libs
#SBATCH --output=install_R_libs.out
#SBATCH --error=install_R_libs.err
#SBATCH --time=01:00:00
#SBATCH --partition=defq

module load R
export R_LIBS=/data/s.maanan/myLibs/R_LIBS
Rscript InstallPackages.R
