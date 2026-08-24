#!/bin/bash
#SBATCH -J v5init
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=32
#SBATCH --time=01:00:00
#SBATCH -o /path/to/cfdem/logs/%j.out
#SBATCH -e /path/to/cfdem/logs/%j.err
source /path/to/cfdem/env.sh
cd /path/to/cfdem/cases/bankSlope_v5a_Tt_U20/DEM
mpirun -np 32 lmp_auto -in in.liggghts_init
