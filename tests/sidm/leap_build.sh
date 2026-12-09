#!/bin/bash
# Build the sidm branch on leap's login node: bash leap_build.sh [clean]
set -eu
source "$(dirname "$(readlink -f "$0")")/leap_env.sh"
cd $SIDM_ROOT
[ "${1:-}" = clean ] && rm -rf build
cmake -S pkdgrav3 -B build -DCMAKE_BUILD_TYPE=Release -DTARGET_ARCHITECTURE=skylake-avx512 \
      -DPython3_EXECUTABLE=$CONDA_PREFIX/bin/python -DCMAKE_PREFIX_PATH=$CONDA_PREFIX > build.cmake.log 2>&1
cmake --build build -j 8 --target pkdgrav3 > build.log 2>&1
echo "built $(git -C pkdgrav3 rev-parse --short HEAD); newest glibc symbol: $(objdump -T build/pkdgrav3 | grep -o 'GLIBC_[0-9.]*' | sort -V | tail -1)"
