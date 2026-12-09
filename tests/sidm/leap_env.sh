# Runtime environment for SIDM development runs on leap/pride/swarm (shared /user1).
# Reuses the existing conda toolchain (compilers, Open MPI, HDF5, FFTW, GSL, Boost, Python); does not modify it.
export SIDM_ROOT=${SIDM_ROOT:-/user1/shadab/sidm_pkdgrav3}
export PKD_ENV=${PKD_ENV:-/user1/shadab/sahyadri_pipeline/pkdgrav3_io/env}
source /user1/shadab/miniforge3/etc/profile.d/conda.sh
conda activate "$PKD_ENV"
unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH LIBRARY_PATH
export PYTHONHOME=$CONDA_PREFIX
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export UCX_TLS=${UCX_TLS:-^cuda}
export PKDGRAV3=$SIDM_ROOT/build/pkdgrav3
