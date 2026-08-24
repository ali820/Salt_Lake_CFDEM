#!/bin/bash
#SBATCH -J dbg
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=4
#SBATCH --time=00:30:00
#SBATCH -o /path/to/cfdem/logs/dbg.%j.out
source /path/to/cfdem/env.sh
cd /path/to/cfdem/cases/v4debug/CFD
blockMesh
decomposePar -force
mpirun -np 4 cfdemSolverPiso -parallel
