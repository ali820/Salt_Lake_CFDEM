#!/bin/bash
#SBATCH -J build-liggghts
#SBATCH -p debug
#SBATCH -N 1
#SBATCH --ntasks-per-node=32
#SBATCH -o /path/to/cfdem/logs/build-liggghts.%j.out
#SBATCH -e /path/to/cfdem/logs/build-liggghts.%j.err

source /etc/profile.d/modules.sh
module use /public/software/modules
module load compiler/gcc/7.3.1

export PATH=/path/to/cfdem/software/openmpi-4.1.6/bin:$PATH
export LD_LIBRARY_PATH=/path/to/cfdem/software/openmpi-4.1.6/lib:$LD_LIBRARY_PATH

cd /path/to/cfdem/LIGGGHTS/LIGGGHTS-PUBLIC/src

make clean-auto
make auto USE_VTK="OFF" USE_JPEG="OFF" USE_PNG="OFF" -j 32 2>&1
echo "=== MAKE AUTO DONE ==="
ls -la lmp_auto
