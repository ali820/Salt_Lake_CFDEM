#!/bin/bash
#SBATCH -J sbv6
#SBATCH -p normal
#SBATCH -N 1
#SBATCH --ntasks-per-node=8
#SBATCH --time=01:00:00
#SBATCH -o /path/to/cfdem/logs/%j.out
#SBATCH -e /path/to/cfdem/logs/%j.err
source /path/to/cfdem/env.sh
cd /path/to/cfdem/cases/shearbox_v6
mpirun -np 8 lmp_auto -var gamma ${GAMMA} -var mur ${MUR} -var snf ${SNF} -in in.shear_v6
