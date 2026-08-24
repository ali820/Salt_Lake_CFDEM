#!/bin/bash
#SBATCH -J build-ompi
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=32
#SBATCH -o /path/to/cfdem/logs/build-ompi.%j.out
#SBATCH -e /path/to/cfdem/logs/build-ompi.%j.err

source /etc/profile.d/modules.sh
module use /public/software/modules
module load compiler/gcc/7.3.1

cd /path/to/cfdem/src/openmpi-4.1.6
./configure --prefix=/path/to/cfdem/software/openmpi-4.1.6 \
    CC=gcc CXX=g++ FC=gfortran \
    --enable-orterun-prefix-by-default
make -j 32
make install
echo "=== DONE ==="
/path/to/cfdem/software/openmpi-4.1.6/bin/mpicc --version | head -1
