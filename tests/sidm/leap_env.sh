# Runtime/build environment for SIDM development on leap (CentOS 7, glibc 2.17, Skylake-AVX512).
# Reuses the leap production toolchain (conda env solved for glibc 2.17) read-only; does not modify it.
# NB: the sahyadri_pipeline env (swarm/pride) needs glibc >= 2.27 and does not start on leap's nodes.
export SIDM_ROOT=${SIDM_ROOT:-/user1/shadab/sidm_pkdgrav3}
export PKD_ENV=${PKD_ENV:-/user1/shadab/sahyadri_c7/pkdgrav3_io/env}
source /user1/shadab/miniforge3/etc/profile.d/conda.sh
conda activate "$PKD_ENV"
unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH LIBRARY_PATH
export PYTHONHOME=$CONDA_PREFIX
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
# Single-node jobs: shared memory only (compute-4-3's fabric port is down; multi-node runs would need pml ucx over hfi1).
export UCX_TLS=${UCX_TLS:-self,sm}
export PKDGRAV3=$SIDM_ROOT/build/pkdgrav3
