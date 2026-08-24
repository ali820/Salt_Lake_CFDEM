#!/bin/bash
#SBATCH -J build-of6
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=32
#SBATCH --time=06:00:00
#SBATCH -o /path/to/cfdem/logs/build-of6.%j.out
#SBATCH -e /path/to/cfdem/logs/build-of6.%j.err

source /etc/profile.d/modules.sh
module use /public/software/modules
module load compiler/gcc/7.3.1 compiler/cmake/3.20.1

export MPI_ARCH_PATH=/path/to/cfdem/software/openmpi-4.1.6
export PATH=$MPI_ARCH_PATH/bin:$PATH
export LD_LIBRARY_PATH=$MPI_ARCH_PATH/lib:$LD_LIBRARY_PATH

cd /path/to/cfdem/OpenFOAM/OpenFOAM-6
source etc/bashrc WM_MPLIB=SYSTEMOPENMPI

foamSystemCheck
./Allwmake -j 32 2>&1
echo "=== OPENFOAM ALLWMAKE DONE ==="
which simpleFoam && simpleFoam -help 2>&1 | head -3
