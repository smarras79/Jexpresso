#!/bin/bash
# Per-rank wrapper for the GIGALES 102.4 km Wulver job: one MPI rank per A100.
# The job asks for --gres=gpu:4 and 4 tasks/node, so rank r of a node owns GPU r%4.
# Hydra (MPICH) distributes consecutive ranks per node (block mapping), so PMI_RANK % 4
# is the local rank; under srun SLURM_LOCALID is set instead.  CASE and the rest of the
# deck environment are inherited from submit_gigales_102km.sh.
r=${PMI_RANK:-${SLURM_LOCALID:-0}}
export CUDA_VISIBLE_DEVICES=$(( r % 4 ))
exec julia --project=. src/Jexpresso.jl CompEuler "${CASE:?CASE must be set}"
