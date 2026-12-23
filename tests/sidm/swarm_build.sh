#!/bin/bash
# Build the sidm branch on swarm's login node (Ice Lake, as the compute nodes): bash swarm_build.sh [clean]
set -eu
source "$(dirname "$(readlink -f "$0")")/swarm_env.sh"
cd $SIDM_ROOT
[ "${1:-}" = clean ] && rm -rf build_swarm
cmake -S pkdgrav3 -B build_swarm -DCMAKE_BUILD_TYPE=Release -DTARGET_ARCHITECTURE=icelake-server \
      -DPython3_EXECUTABLE=$CONDA_PREFIX/bin/python -DCMAKE_PREFIX_PATH=$CONDA_PREFIX > build_swarm.cmake.log 2>&1
cmake --build build_swarm -j 12 --target pkdgrav3 > build_swarm.log 2>&1
echo "built $(git -C pkdgrav3 rev-parse --short HEAD) in $SIDM_ROOT/build_swarm; $(mpirun --version | head -1)"
