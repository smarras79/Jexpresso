#!/bin/bash
#
# Submit the Orszag-Tang vortex at several resolutions, one Slurm job each, every job with the
# cores its mesh needs and its own case directory, so that the runs are independent: nothing is
# shared but the code, and each writes under its own output directory.
#
#   tools/orszag_tang_submit.sh              # lvl 0, 2, 3, 4: 32², 128², 256², 512² elements
#   OT_LEVELS="3 4" tools/orszag_tang_submit.sh
#   OT_DRY=1 tools/orszag_tang_submit.sh     # make the case directories, print the jobs, submit nothing
#
# For each level L it copies problems/MHD/orszagTangBormanis2024 to
# problems/MHD/orszagTangBormanis2024_lvl<L> (git-ignored) with `lvl = L` in user_inputs.jl; the
# time step follows, 4e-4/2^L. The run is then the case MHD orszagTangBormanis2024_lvl<L>, whose
# output goes to <output_dir>/MHD/orszagTangBormanis2024_lvl<L>/output-<date>/ and whose log is
# orszagTang_lvl<L>.<jobid>.out in this directory.
#
# CORES: about 256 elements per rank, as 512² on 1024 ranks: lvl 4 -> 1024 ranks (8 nodes of 128),
# lvl 3 -> 256 (2 nodes), lvl 2 -> 64, lvl 0 -> 4. OT_RANKS_<L> overrides one level.
#
# A setup job (MPI preferences, precompilation, warm-up) runs first, once, and the runs wait for it:
# four jobs precompiling the same depot at the same time would corrupt it.
#
# Settings: OT_ACCOUNT (smarras), OT_PARTITION (general), OT_QOS (standard), OT_TIME (71:59:00),
# OT_CORES_PER_NODE (128), OT_MEM_PER_CPU (4000M). The modules are
# Julia/1.11.9 and GCC MPICH (edit header() for another cluster).
set -eu
cd "$(dirname "$0")/.."
ROOT=$(pwd)
CASE=orszagTangBormanis2024
SRC=problems/MHD/$CASE
LEVELS=${OT_LEVELS:-"0 2 3 4"}
ACCOUNT=${OT_ACCOUNT:-smarras}
PARTITION=${OT_PARTITION:-general}
QOS=${OT_QOS:-standard}
TIME=${OT_TIME:-71:59:00}
CPN=${OT_CORES_PER_NODE:-128}
MEM=${OT_MEM_PER_CPU:-4000M}
DRY=${OT_DRY:-0}

ranks_of() {            # ~256 elements per rank: (32·2^L)²/256 = 4·4^L, capped at 1024
    eval "r=\${OT_RANKS_$1:-}"
    [ -n "$r" ] && { echo "$r"; return; }
    r=$(( 4 * 4**$1 )); [ "$r" -gt 1024 ] && r=1024
    echo "$r"
}

header() {              # $1 job name, $2 nodes, $3 tasks per node
    cat <<HDR
#!/bin/bash -l
#SBATCH --job-name=$1
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --partition=$PARTITION
#SBATCH --qos=$QOS
#SBATCH --account=$ACCOUNT
#SBATCH --nodes=$2
#SBATCH --ntasks-per-node=$3
#SBATCH --time=$TIME
#SBATCH --mem-per-cpu=$MEM
module load Julia/1.11.9
module load GCC MPICH
cd $ROOT
export JULIA_NUM_THREADS=1
HDR
}

submit() {              # $1 script file, rest: sbatch options; prints the job id
    f=$1; shift
    if [ "$DRY" = "1" ]; then echo "DRY sbatch $* $f" >&2; echo "0"; return; fi
    sbatch --parsable "$@" "$f"
}

mkdir -p slurm_ot
# 1. the setup job, once
{
    header orszagTang_setup 1 16
    cat <<'BODY'
export JULIA_PKG_PRECOMPILE_AUTO=1
julia --project=. -e 'using MPIPreferences; MPIPreferences.use_system_binary()'
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
julia --project=. -e 'using MPI; using Jexpresso'
BODY
} > slurm_ot/setup.sbatch
setup=$(submit slurm_ot/setup.sbatch)
echo "setup job $setup"

# 2. one job per level, after the setup
for L in $LEVELS; do
    d=problems/MHD/${CASE}_lvl$L
    mkdir -p "$d"
    cp $SRC/initialize.jl $SRC/user_flux.jl $SRC/user_source.jl $SRC/user_bc.jl $SRC/user_primitives.jl "$d"/
    sed -E "s/^([[:space:]]*)lvl = .*/\1lvl = $L/" $SRC/user_inputs.jl > "$d"/user_inputs.jl
    grep -qE "^[[:space:]]*lvl = $L\$" "$d"/user_inputs.jl || { echo "could not set lvl in $d/user_inputs.jl"; exit 1; }
    np=$(ranks_of "$L")
    nodes=$(( (np + CPN - 1) / CPN ))
    tpn=$(( np < CPN ? np : CPN ))
    nel=$(( 32 * 2**L ))
    {
        header orszagTang_lvl$L $nodes $tpn
        cat <<BODY
export JULIA_PKG_PRECOMPILE_AUTO=0   # ranks must never attempt to precompile
echo "Orszag-Tang lvl $L: ${nel}x${nel} elements on $np ranks, started \$(date)"
mpirun -np $np julia --project=. src/Jexpresso.jl MHD ${CASE}_lvl$L
echo "finished \$(date)"
BODY
    } > slurm_ot/lvl$L.sbatch
    if [ "$DRY" = "1" ]; then job=$(submit slurm_ot/lvl$L.sbatch --dependency=afterok:SETUP)
    else job=$(submit slurm_ot/lvl$L.sbatch --dependency=afterok:$setup); fi
    echo "lvl $L: ${nel}x${nel} elements, $np ranks on $nodes node(s), job $job, case MHD ${CASE}_lvl$L"
done
