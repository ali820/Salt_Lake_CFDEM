#!/bin/bash
#SBATCH -J shear-dt
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=16
#SBATCH --time=02:00:00
#SBATCH -o /path/to/cfdem/logs/shear-dt.%j.out
#SBATCH -e /path/to/cfdem/logs/shear-dt.%j.err
source /path/to/cfdem/env.sh
cd /path/to/cfdem/cases/shearbox
mkdir -p dt_test
cd dt_test
ln -sf ../STL STL
mpirun -np 16 lmp_auto -var gamma ${GAMMA} -in ../in.shear_dt5
