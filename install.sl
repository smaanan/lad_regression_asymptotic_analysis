#!/bin/bash
#SBATCH --job-name=install_R_libs
#SBATCH --output=install_R_libs.out
#SBATCH --error=install_R_libs.err
#SBATCH --time=01:00:00
#SBATCH --partition=standard

module load R
Rscript installPackages.R