#!/bin/bash
#SBATCH -J shear-test
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=8
#SBATCH --time=00:30:00
#SBATCH -o /path/to/cfdem/logs/shear-test.%j.out
source /path/to/cfdem/env.sh
cd /path/to/cfdem/cases/shearbox
mpirun -np 8 lmp_auto -var gamma 3e6 -in in.shear
