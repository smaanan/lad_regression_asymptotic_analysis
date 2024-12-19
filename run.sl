#!/bin/bash
#SBATCH --job-name=data_processing
#SBATCH --output=data_processing.out
#SBATCH --error=data_processing.err
#SBATCH --time=24:00:00
#SBATCH --partition=standard
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G

module load R
export R_LIBS=/data/$USER/myLibs/R_LIBS
Rscript commands.R