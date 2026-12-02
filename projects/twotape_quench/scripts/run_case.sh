#!/bin/bash
# usage: run_case.sh <case_dir> <tape_sign> <x0_m> <z0_m> <radius_m> <depth> <nprocs> [defect_t0_s, default 1.0]
set -e
ln -sf /usr/bin/python3 /usr/local/bin/python
source /opt/scls/gcc/share/scls/activate >/dev/null
C=$1
cd /work/runs/$C/src && rm -rf build && mkdir build && cd build
cmake -DBELFEM_DIR=/work/src -DCMAKE_CXX_FLAGS="-DDEF_TAPE_SIGN=$2 -DDEF_X0=$3 -DDEF_Z0=$4 -DDEF_RADIUS=$5 -DDEF_DEPTH=$6 -DRAMP_RATE=80.0 -DDEF_T0=${8:-1.0}" .. > cmake.log 2>&1
make > make.log 2>&1
cd /work/runs/$C
gmsh -3 tapestack3d.geo -o tapestack3d.msh > gmsh.log 2>&1
date +%s > t_start
OMP_NUM_THREADS=1 mpirun --allow-run-as-root --oversubscribe -np $7 /work/build/bin/belfem > belfem.log 2>&1
date +%s > t_end
