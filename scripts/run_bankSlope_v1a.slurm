#!/bin/bash
#SBATCH -J bankSlope_v1a
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=8
#SBATCH --time=02:00:00
#SBATCH -o /path/to/cfdem/logs/bankSlope_v1a.%j.out
#SBATCH -e /path/to/cfdem/logs/bankSlope_v1a.%j.err

source /path/to/cfdem/env.sh
bash /path/to/cfdem/cases/bankSlope_v1a/Allrun.sh 2>&1
