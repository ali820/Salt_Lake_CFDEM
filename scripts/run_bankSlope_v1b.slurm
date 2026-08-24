#!/bin/bash
#SBATCH -J bankSlope_v1b
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=32
#SBATCH --time=02:00:00
#SBATCH -o /path/to/cfdem/logs/bankSlope_v1b.%j.out
#SBATCH -e /path/to/cfdem/logs/bankSlope_v1b.%j.err

source /path/to/cfdem/env.sh
bash /path/to/cfdem/cases/bankSlope_v1b/Allrun.sh 2>&1
