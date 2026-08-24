#!/bin/bash
#SBATCH -J shear_roll
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=8
#SBATCH --time=01:00:00
#SBATCH -o /path/to/cfdem/logs/shear.%j.out
#SBATCH -e /path/to/cfdem/logs/shear.%j.err

source /path/to/cfdem/env.sh
cd /path/to/cfdem/cases/shearbox_roll
mpirun -np 8 lmp_auto -var gamma ${GAMMA} -var mur ${MUR} -var snf ${SNF} -in in.shear_dt2p5
