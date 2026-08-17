#!/bin/bash

#SBATCH --account=NN12015K
#SBATCH --job-name=SMG_1920_prod
#SBATCH --time=0-09:30:00
#SBATCH --nodes=20
#SBATCH --ntasks-per-node=96
#SBATCH --cpus-per-task=1
#SBATCH --output=slurm-1920-prod-%J.out
#SBATCH --mail-type=FAIL

ml load foss/2022a GSL/2.7-GCC-11.3.0 HDF5/1.12.2-gompi-2022a

export OMP_NUM_THREADS=1
export LD_LIBRARY_PATH=$HOME/software/cfitsio/lib:$HOME/software/Healpix_3.83/lib:$LD_LIBRARY_PATH

time srun -n 1920 --cpu-bind=cores ./Hgevolution -n 60 -m 32 -s settings.ini
