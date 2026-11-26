#!/bin/bash -e
#SBATCH --job-name=multistage_sim
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --array=1-100
#SBATCH --time=02:00:00
#SBATCH --partition=milan

module purge
module load R/4.3.2-foss-2023a

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

echo "Task ID: $SLURM_ARRAY_TASK_ID"

Rscript 03_run_simulations.R $SLURM_ARRAY_TASK_ID 100
