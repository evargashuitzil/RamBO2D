#!/bin/bash
#SBATCH -J RamBO_gemini_mu0_500samples
#SBATCH --array=1-500%50
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH -t 5:00:00
#SBATCH -o logs/rambo-%A_%a.out
#SBATCH -e logs/rambo-%A_%a.err
#SBATCH -p condo
#SBATCH -q condo
#SBATCH -A sio144
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=evargashuitzil@ucsd.edu

# load modules
module load intel/19.1.1.217
module load intel-mkl/2020.4.304

export RAMBO_EXE=/tscc/nfs/home/evargashuitzil/OccEngine/OccamEngine
export INPUT_DIR=/tscc/nfs/home/evargashuitzil/RamBO_gemini_mu0_500samples

cd $INPUT_DIR

# create logs directory in the input directory
mkdir -p logs

echo "Working in directory: $(pwd)"
echo "Starting sample ${SLURM_ARRAY_TASK_ID} at $(date) on $(hostname)"

SECONDS=0
$RAMBO_EXE -R BL_ITER21.iter SAMPLE${SLURM_ARRAY_TASK_ID} ${SLURM_ARRAY_TASK_ID}

echo "Completed sample ${SLURM_ARRAY_TASK_ID} at $(date)"
echo "Output files created in: $(pwd)"
echo "Task ${SLURM_ARRAY_TASK_ID}: ${SECONDS}s (Ended: $(date))" >> logs/times_${SLURM_ARRAY_JOB_ID}.txt