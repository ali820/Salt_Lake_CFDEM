#!/bin/bash
#SBATCH -J bankSlope_v0
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=4
#SBATCH --time=02:00:00
#SBATCH -o /path/to/cfdem/logs/bankSlope_v0.%j.out
#SBATCH -e /path/to/cfdem/logs/bankSlope_v0.%j.err

source /path/to/cfdem/env.sh
bash /path/to/cfdem/cases/bankSlope_v0/Allrun.sh 2>&1
