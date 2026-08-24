#!/bin/bash
#SBATCH -J initv6
#SBATCH -p normal
#SBATCH -N 1
#SBATCH --ntasks-per-node=32
#SBATCH --time=03:00:00
#SBATCH -o /path/to/cfdem/logs/%j.out
#SBATCH -e /path/to/cfdem/logs/%j.err
source /path/to/cfdem/env.sh
bash /path/to/cfdem/cases/${CASE}/Allrun.sh 2>&1
