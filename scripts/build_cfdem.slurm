#!/bin/bash
#SBATCH -J build-cfdem
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=32
#SBATCH --time=04:00:00
#SBATCH -o /path/to/cfdem/logs/build-cfdem.%j.out
#SBATCH -e /path/to/cfdem/logs/build-cfdem.%j.err

source /path/to/cfdem/env.sh

ETC=$CFDEM_PROJECT_DIR/src/lagrangian/cfdemParticle/etc

echo "########## 1. cfdemSystemTest ##########"
bash $ETC/cfdemSystemTest.sh

echo "########## 2. compile LIGGGHTS libs ##########"
bash $ETC/compileLIGGGHTS_lib.sh

echo "########## 3. compile CFDEMcoupling all ##########"
bash $ETC/compileCFDEMcoupling_all.sh

echo "########## DONE ##########"
ls $CFDEM_PROJECT_USER_DIR/applications/solvers/ 2>/dev/null
which cfdemSolverPiso
