#!/bin/bash -e
#SBATCH --job-name=multistage_popu
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --partition=milan

module purge
module load R/4.3.2-foss-2023a

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

Rscript 01_generate_populations.R
Rscript 02_check_population_null.R
