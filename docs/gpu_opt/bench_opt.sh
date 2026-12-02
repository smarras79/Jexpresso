#!/bin/bash
# Benchmark launcher for the GIGALES IMEX GPU optimisation session.
# Physics env is a byte-for-byte copy of logs/config_M0_WEAKFILT.txt (the run that
# produced the iter_45 / t=13200 dump and the 2.81 s/step baseline), with only the
# placement (GPU / cores), the tag, tend, and rank count exposed.
# Usage: bench_opt.sh TAG TEND NP CFIRST GPU [ROOT]
#   extra env: source $BENCH_ENV (KEY=VAL lines) is applied AFTER the physics env,
#   so a run can override single switches without editing this file.
set -euo pipefail
TAG=${1:?}; TEND=${2:?}; NP=${3:?}; CFIRST=${4:?}; GPU=${5:?}
ROOT=${6:-/home/hang/gigales_imex_bench}
LOG=/home/hang/gigales_imex_runs/logs
OUTROOT=/home/hang/gigales_imex_out
OUT=$OUTROOT/giga_les_MOST_unif60x60_imex_imex_dt2.0_$TAG
L=$LOG/imex_bench_$TAG.log
[[ ! -e "$L" ]] || { echo "Refusing: $L exists"; exit 2; }
[[ -f "$OUT/CompEuler/giga_les_MOST_unif60x60_imex/output/simulation.pvd" ]] || {
  echo "Refusing: no restart dump under $OUT"; exit 2; }
cd "$ROOT"
export JULIA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
JULIA=(/home/hang/.juliaup/bin/julia +1.11.5 -t 2)
MPIEXEC=$("${JULIA[@]}" --project=. --startup-file=no -e 'using MPI; print(MPI.mpiexec().exec[1])')
export JEXPRESSO_OUTDIR=$OUTROOT
# ---- physics env: identical to config_M0_WEAKFILT.txt ----------------------
export DBG_SCHEME=imex DBG_DT=2.0 DBG_RESTART_AMR=true DBG_TEND=$TEND DBG_DIAG_DT=300
export DBG_NOISE=sam0 DBG_SAM_SEED=42 DBG_MESH=hexa_TFI_giga_les_20x4x31samgridY_60kmx12kmx25km_col.msh
export DBG_PREADAPT=1 DBG_PREADAPT_ZALL=25000 DBG_AMR=0 DBG_AMR_FREQ=30
export DBG_SFC=ccm DBG_CORIOLIS=false DBG_NUDGE_TAU=7200 DBG_SGS_N2V=true
export DBG_XBUOY=false DBG_N2DQW=true DBG_CS=0.15 DBG_PRT=1.0 DBG_FILTER=true DBG_FILTER_BASIS=orthogonal_xy
export DBG_FILTER_MU=0.03
export DBG_PRECOND=algebraic DBG_RTOL=1.0e-4 DBG_VERIFY=false DBG_MAXITER=300 DBG_RESTART=40
export DBG_IMPQT=true DBG_IMPQP=true DBG_LIN=RSF DBG_IMEXMONEVERY=20 DBG_SCHUR=true DBG_COLPART=true
export DBG_LES_FW=min JEXPRESSO_IMEX_FILTER_MATCH_DT=0.2 JEXPRESSO_IMEX_STAGECHECK=0 JEXPRESSO_IMEX_TCHECK=0
export JEXPRESSO_COLPART_SPLIT=0 JEXPRESSO_COLPART_TOL=0.1 JEXPRESSO_ALGSCHUR_CO=0
export JEXPRESSO_SCHUR_GPU=1 JEXPRESSO_SCHUR_GPU_NOPC=1 JULIA_CUDA_SOFT_MEMORY_LIMIT=1GiB
export JEXPRESSO_HEVI_PROFILE=1 JEXPRESSO_SCHUR_GPU_FIMP=1
export JEXPRESSO_RHS_GPU=1 JEXPRESSO_RHS_GPU_INV=1 JEXPRESSO_RHS_GPU_VISC=1 JEXPRESSO_RHS_GPU_FRONT=1 JEXPRESSO_RHS_GPU_MOST=1
export CUDA_MPS_PIPE_DIRECTORY=/home/hang/mps/pipe CUDA_MPS_LOG_DIRECTORY=/home/hang/mps/log
export DBG_MOMZ_FILTER=0 DBG_MOMZ_EQS=2,3 DBG_MOMZ_TAU2=Inf DBG_MOMZ_AUDIT_DT=60 DBG_FUP=0
export DBG_SGS_GRDF_MOM=true DBG_SGS_GRDF_SCALAR=true DBG_W2_BUDGET=true DBG_W2_START=3600 DBG_W2_END=$TEND DBG_SGS_SPLIT_CHECK=false
export DBG_POSITIVE_WATER=true DBG_SGS_GRDF=false DBG_GSTAT_START=0 DBG_GSTAT_DT=60 JEXPRESSO_IMEX_FILTER_REPEAT=1
export DBG_TAG=$TAG
# ---- measurement switches --------------------------------------------------
export JEXPRESSO_HEVI_PROFILE_EVERY=50 JEXPRESSO_SCHUR_GPU_MEM=1 JEXPRESSO_SCHUR_GPU_FIMPTIME=1
# ---- per-run overrides -----------------------------------------------------
if [[ -n "${BENCH_ENV:-}" && -f "${BENCH_ENV:-}" ]]; then
  set -a; source "$BENCH_ENV"; set +a      # export every override, not just set it
fi
mkdir -p "$OUT"
RC=""; for i in $(seq "$CFIRST" $((CFIRST + NP - 1))); do RC="$RC $i"; done
RG=""; for _ in $(seq "$NP"); do RG="$RG $GPU"; done
export RANK_CORES="${RC# }" RANK_GPUS="${RG# }"
mkdir -p "$LOG"
env | LC_ALL=C sort | grep -E '^(DBG_|JEXPRESSO_|RANK_|JULIA_NUM|OPENBLAS|OMP_|JULIA_CUDA)' > "$LOG/config_$TAG.txt"
printf 'START %s tag=%s tend=%s np=%s cores=%s gpu=%s root=%s\n' "$(date -Is)" "$TAG" "$TEND" "$NP" "$CFIRST" "$GPU" "$ROOT"
# record when the solver actually starts stepping (the log has no timestamps): the
# GPU-utilisation window is then START..step0 excluded and step0..END included
( for _ in $(seq 1 1200); do [ -f "$L" ] && grep -aq "step 1   t = " "$L" && break; sleep 2; done
  date -Is > "$LOG/$TAG.step0" ) &
"$MPIEXEC" -n "$NP" /home/hang/gigales_imex_runs/gpu_rank.sh "${JULIA[@]}" --project=. --startup-file=no src/Jexpresso.jl CompEuler giga_les_MOST_unif60x60_imex > "$L" 2>&1
printf 'SOLVER_EXIT_SUCCESS %s tag=%s\n' "$(date -Is)" "$TAG"
