#!/bin/bash
#SBATCH -J sbsz
#SBATCH -p normal
#SBATCH -N 1
#SBATCH --ntasks-per-node=16
#SBATCH --time=03:00:00
#SBATCH -o /path/to/cfdem/logs/%j.out
#SBATCH -e /path/to/cfdem/logs/%j.err
source /path/to/cfdem/env.sh
cd /path/to/cfdem/cases/${CASE}
mpirun -np 16 lmp_auto -var gamma ${GAMMA} -var mur 0.07 -var snf 20800 -in in.shear_v6
