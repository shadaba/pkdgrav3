#!/bin/bash
# Build the sidm branch on swarm's login node (Ice Lake, as the compute nodes): bash swarm_build.sh [clean] [DIR]
# DIR (default build_swarm): build directory under $SIDM_ROOT; use a new one while a job runs the current binary
set -eu
source "$(dirname "$(readlink -f "$0")")/swarm_env.sh"
cd $SIDM_ROOT
C=; [ "${1:-}" = clean ] && { C=1; shift; }
D=${1:-build_swarm}
if [ -n "$C" ]; then rm -rf $D; fi
cmake -S pkdgrav3 -B $D -DCMAKE_BUILD_TYPE=Release -DTARGET_ARCHITECTURE=icelake-server \
      -DPython3_EXECUTABLE=$CONDA_PREFIX/bin/python -DCMAKE_PREFIX_PATH=$CONDA_PREFIX > $D.cmake.log 2>&1
cmake --build $D -j 12 --target pkdgrav3 > $D.log 2>&1
echo "built $(git -C pkdgrav3 rev-parse --short HEAD) in $SIDM_ROOT/$D; $(mpirun --version | head -1)"
