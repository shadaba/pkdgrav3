# Runtime/build environment for SIDM on swarm (TIFR; 12 nodes x 64 Ice Lake cores, 504 GB; 10 Gb/s Ethernet, RoCE).
# Reuses the Sahyadri production toolchain on swarm read-only (conda env with compilers, Open MPI 5 + UCX, HDF5,
# FFTW, Python; sahyadri-sandbox scripts/pkdgrav3_pipeline/swarm/env_swarm.sh) and does not modify it.
# /user1 is shared with leap: the swarm build is $SIDM_ROOT/build_swarm (leap's build*/ are left alone).
export SIDM_ROOT=${SIDM_ROOT:-/user1/shadab/sidm_pkdgrav3}
export PKD_ENV=${PKD_ENV:-/user1/shadab/sahyadri_pipeline/pkdgrav3_io/env}
SWARM_PROD=/user1/shadab/sahyadri_pipeline/sahyadri-sandbox/scripts/pkdgrav3_pipeline/swarm
source /user1/shadab/miniforge3/etc/profile.d/conda.sh
conda activate "$PKD_ENV"
unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH LIBRARY_PATH
export PYTHONHOME=$CONDA_PREFIX
export LD_LIBRARY_PATH=$CONDA_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export UCX_TLS=${UCX_TLS:-^cuda}
# multi-node: mpirun starts its daemons with ssh, without conda's library path (conda's OpenSSL breaks /usr/bin/ssh)
export MPIRUN_ARGS="--prefix $CONDA_PREFIX -x PATH -x LD_LIBRARY_PATH -x PYTHONHOME -x UCX_TLS --prtemca plm_ssh_agent $SWARM_PROD/ssh_noconda"
export PKDGRAV3=$SIDM_ROOT/build_swarm/pkdgrav3
# several nodes: SIDM_PPN=<ranks per node> places the ranks from $PBS_NODEFILE (as the production job_sim.pbs)
if [ -n "${SIDM_PPN:-}" ] && [ -n "${PBS_NODEFILE:-}" ]; then
  MPIRUN_ARGS="$MPIRUN_ARGS --hostfile $PBS_NODEFILE --map-by ppr:$SIDM_PPN:node"
fi
