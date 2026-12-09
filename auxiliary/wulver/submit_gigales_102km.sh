#!/bin/bash -l
#SBATCH --job-name=g100_les
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --partition=gpu
#SBATCH --qos=standard
#SBATCH --account=smarras
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=4
#SBATCH --gres=gpu:4
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=71:59:00
#SBATCH --requeue
#
# GIGALES 102.4 x 102.4 x 25 km on Wulver GPUs.
#
#   sbatch auxiliary/wulver/submit_gigales_102km.sh
#   sbatch --nodes=10 auxiliary/wulver/submit_gigales_102km.sh   # more memory headroom
#   sbatch --export=ALL,DBG_TEND=21600 auxiliary/wulver/submit_gigales_102km.sh
#
# Layout: one rank per A100-80GB (4 ranks/node, `g100_rank.sh` pins rank r%4 to a GPU).
# 8 nodes = 32 ranks.  The 102.4 km mesh has ~2.2M P4 elements / ~2.8e8 points at the
# background ladder + cloud refinement (estimate 3.5-4.5e8 with cirrus and cores); at the
# measured ~4 KB/point of the full device stack that is 54 GB/rank on 32 ranks -- it fits
# an 80 GB card with room, but if the run OOMs raise --nodes.
#
# Deck: problems/CompEuler/giga_les_MOST_unif100x100_imex
#   Strategy A (default) -- the 24 h production run:
#     background: uniform L1 below 15 km (DBG_PREADAPT=1, ZALL=15 km), L0 above
#                 (the 60x60 strategy without the shallow-convection L2 zone);
#     dynamic:    dense cloud (qn > 1e-4) below 12 km -> L2 (= paper BASE 100 m),
#                 thin cirrus (qn > 1e-6) 12-15 km    -> L2;
#                 no L3 in this run (DBG_AMR_WMIN=999, DBG_AMR=2).
#     budget: ~1.9e8 points, 8 nodes x 4 A100-80GB, dt = 1.0, 86400 steps = 24 h.
#     The 12 h production (L2 clouds, dt=1.0, vertical 25-50 m nodes) ran at CFL 0.6;
#     at dt=1.0 our L2 vertical (25 m nodes below 1.2 km) keeps the same margin.
#     Entrainment/detrainment with |w|>2 cores at L3 is a separate small-domain study
#     (dt must drop to ~0.5 there; 12.8-25.6 km subdomains restart from these dumps).
#
# Restart chaining: the 3-day QoS limit is below the wall time of the 12 h sim, so the
# script resumes from the last AMR dump when one exists and calls `scontrol requeue`
# (up to MAX_CHAIN times) if TEND was not reached.  The AMR restart takes tinit from
# simulation.pvd (commit d7dbd7b0), so the chain keeps the true model time.
set -uo pipefail

module load Julia/1.11.9
module load GCC MPICH

TREE=${TREE:-/project/smarras/smarras/Jexpresso}
cd "$TREE" || { echo "ERROR: no tree at $TREE"; exit 1; }

export CASE=${CASE:-giga_les_MOST_unif100x100_imex}
DECK=problems/CompEuler/$CASE
MESH=${DBG_MESH:-hexa_TFI_giga_les_64x64x31samgridY_102p4kmx102p4kmx25km.msh}
[ -f "$DECK/$MESH" ] || { echo "ERROR: mesh $DECK/$MESH missing (copy it from supertang)"; exit 1; }

#--- Julia / MPI bootstrap -----------------------------------------------------
export JULIA_NUM_THREADS=1
export JULIA_PKG_PRECOMPILE_AUTO=1
echo "--- 1. MPI preferences (system MPICH), before any compilation ---"
julia --project=. -e 'using MPIPreferences; MPIPreferences.use_system_binary()'
echo "--- 2. Serial precompile ---"
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
echo "--- 3. Serial warm-up (load path) ---"
julia --project=. -e 'using MPI; using Jexpresso' 2>/dev/null || \
  julia --project=. -e 'include("src/Jexpresso.jl")' --warmup-only
export JULIA_PKG_PRECOMPILE_AUTO=0          # ranks must never precompile

# UD QP depth: 4 ranks/node is far below the limit, but keep the known-good values
export PSM3_NUM_SEND_WQES=1024 PSM3_NUM_RECV_WQES=1024

#--- deck configuration --------------------------------------------------------
export DBG_TAG=${DBG_TAG:-G100}
export DBG_TEND=${DBG_TEND:-86400}
export DBG_DT=${DBG_DT:-1.0}                  # 60x60 production: dt=1.0 (L2 vertical proved at CFL 0.6)
export DBG_DIAG_DT=${DBG_DIAG_DT:-21600}    # 6 h dumps: ~40 GB each x4 for the 24 h run
export DBG_GSTAT_START=0 DBG_GSTAT_DT=60
export DBG_NOISE=sam0 DBG_SAM_SEED=42
export DBG_MESH=$MESH
export DBG_PREADAPT=1 DBG_PREADAPT_ZALL=${DBG_PREADAPT_ZALL:-15000} DBG_AMR=2 DBG_AMR_FREQ=100
export DBG_ZINV=${DBG_ZINV:-0}                 # 0 = no shallow L2 background (strategy A)
export DBG_ZL0=${DBG_ZL0:-15000}               # L1/L0 boundary: above the measured cirrus top
export DBG_AMR_WMIN=${DBG_AMR_WMIN:-999}       # 999 = no L3 in the 24 h run (L3 needs dt~0.5)
export DBG_ZCONVTOP=12000 DBG_ZSPONGE=19000
export DBG_AMR_CIRRUS_TOL=1e-6 DBG_AMR_CIRRUS_TOP=15000
export DBG_AMR_TOL=${DBG_AMR_TOL:-1e-4}
export DBG_ALLOW_STATIC_AMR=1 JEXPRESSO_FILTER_GPU=1 JEXPRESSO_FILTER_GPU_NCC=1 DBG_W2_BUDGET=false
export DBG_SFC=ccm DBG_CORIOLIS=false DBG_NUDGE_TAU=7200 DBG_SGS_N2V=true
export DBG_SGS_GRDF=false DBG_SGS_GRDF_MOM=true DBG_SGS_GRDF_SCALAR=true
export DBG_FILTER_BASIS=orthogonal_xy DBG_XBUOY=false DBG_N2DQW=true DBG_POSITIVE_WATER=true
export DBG_CS=0.15 DBG_PRT=1.0 DBG_LES_FW=min DBG_FILTER_MU=0.03 DBG_FUP=0
export DBG_PRECOND=algebraic DBG_RTOL=1.0e-4 DBG_VERIFY=false DBG_MAXITER=300 DBG_RESTART=40
export DBG_IMPQT=true DBG_IMPQP=true DBG_LIN=RSF DBG_IMEXMONEVERY=20 DBG_SCHUR=true DBG_COLPART=true
export DBG_THETA_P0=1e5 DBG_HYDRO_P=true
export JEXPRESSO_IMEX_FILTER_MATCH_DT=0.2 JEXPRESSO_IMEX_FILTER_REPEAT=1
export JEXPRESSO_IMEX_STAGECHECK=0 JEXPRESSO_IMEX_TCHECK=0
export JEXPRESSO_COLPART_SPLIT=0 JEXPRESSO_COLPART_TOL=0.1 JEXPRESSO_ALGSCHUR_CO=0
export JEXPRESSO_SCHUR_GPU=1 JEXPRESSO_SCHUR_GPU_NOPC=1 JEXPRESSO_SCHUR_GPU_FIMP=1
export JEXPRESSO_RHS_GPU=1 JEXPRESSO_RHS_GPU_INV=1 JEXPRESSO_RHS_GPU_VISC=1 \
       JEXPRESSO_RHS_GPU_FRONT=1 JEXPRESSO_RHS_GPU_MOST=1
export JEXPRESSO_STATE_DEV=1 JEXPRESSO_SCHUR_DEV_SOLVE=1 JEXPRESSO_DEV_STORAGE=1
export JEXPRESSO_AMR_CACHE_AUDIT=60
export JEXPRESSO_OUTDIR=${JEXPRESSO_OUTDIR:-/project/smarras/smarras/gigales_out}

OUT=$JEXPRESSO_OUTDIR/${CASE}_imex_dt${DBG_DT}_${DBG_TAG}/CompEuler/${CASE}/output
if [ -f "$OUT/simulation.pvd" ]; then
  export DBG_RESTART_AMR=true
  echo "--- restarting from $(tail -3 "$OUT/simulation.pvd" | grep -o 'iter_[0-9]*' | tail -1) ---"
else
  export DBG_RESTART_AMR=false
  echo "--- fresh start ---"
fi

NRANKS=${NRANKS:-$((SLURM_NNODES * 4))}
echo "--- launch: $NRANKS ranks on $SLURM_NNODES nodes, TEND=${DBG_TEND}, tag=${DBG_TAG} ---"
git -C "$TREE" rev-parse --short HEAD 2>/dev/null && git -C "$TREE" branch --show-current

mpirun -np "$NRANKS" ./auxiliary/wulver/g100_rank.sh
rc=$?
echo "--- mpirun returned $rc ---"

#--- chain: resume from the last dump if TEND was not reached -------------------
T_END_ACTUAL=0
if [ -f "$OUT/simulation.pvd" ]; then
  T_END_ACTUAL=$(grep -o 'timestep="[0-9.eE+-]*"' "$OUT/simulation.pvd" | tail -1 | tr -dc '0-9.eE+-')
  T_END_ACTUAL=${T_END_ACTUAL:-0}
fi
echo "--- last dump at t=$T_END_ACTUAL of $DBG_TEND (restart #${SLURM_RESTART_COUNT:-0}) ---"
if [ "$T_END_ACTUAL" = "0" ]; then
  echo "--- no dump written; not requeueing (fix the failure first) ---"
elif awk -v a="$T_END_ACTUAL" -v b="$DBG_TEND" 'BEGIN{exit !(a < b)}'; then
  if [ "${SLURM_RESTART_COUNT:-0}" -lt "${MAX_CHAIN:-4}" ]; then
    echo "--- requeue to continue ---"
    scontrol requeue "$SLURM_JOB_ID"
  else
    echo "--- MAX_CHAIN reached, not requeueing ---"
  fi
fi
exit $rc
