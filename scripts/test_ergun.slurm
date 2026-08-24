#!/bin/bash
#SBATCH -J test-ergun
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=4
#SBATCH --time=01:00:00
#SBATCH -o /path/to/cfdem/logs/test-ergun.%j.out
#SBATCH -e /path/to/cfdem/logs/test-ergun.%j.err

source /path/to/cfdem/env.sh

cd /path/to/cfdem/cases/ErgunTestMPI
bash Allrun.sh 2>&1
echo "=== TEST DONE ==="
grep -E "ClockTime|End$" CFD/log.cfdemSolverPiso 2>/dev/null | tail -5
