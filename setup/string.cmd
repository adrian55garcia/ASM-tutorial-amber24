#!/bin/bash
#SBATCH --job-name=asm_dftb3
#SBATCH --ntasks=90              # one MPI task per string node
#SBATCH --cpus-per-task=1

module load amber/24             # Amber 24: the Adaptive String Method is part of sander
ulimit -s unlimited

mkdir -p results                 # ASM output folder (dir in the &asm namelist)
bash in.sh
srun sander.MPI -ng 90 -groupfile group_file
