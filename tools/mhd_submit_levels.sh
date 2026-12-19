#!/bin/bash
#
# Submit one MHD case on the 32×32 periodic mesh at several refinement levels, one Slurm job
# each, every job with the cores its mesh needs and its own case directory, so that the runs are
# independent: nothing is shared but the code, and each writes under its own output directory.
#
#   tools/mhd_submit_levels.sh orszagTangBormanis2024      # level 5: 1024² elements
#   tools/mhd_submit_levels.sh rotorDaoNazarov2022         # levels 3 4: 256², 512²
#   tools/mhd_submit_levels.sh blastBalsaraSpicer1999      # levels 2 3 4: 128², 256², 512²
#   SUB_LEVELS="1 3" tools/mhd_submit_levels.sh rotorDaoNazarov2022
#   SUB_LEVELS="2 3 4" tools/mhd_submit_levels.sh orszagTangBormanis2024   # 128², 256², 512² (README-paper.md)
#   SUB_DRY=1 tools/mhd_submit_levels.sh <case>            # make the directories, print the jobs, submit nothing
#
# Level L is the 32×32 mesh refined L times: (32·2^L)² elements. For each level the case is copied
# to problems/MHD/<case>_lvl<L> (git-ignored) with the level and its time step set in
# user_inputs.jl:
#
#   orszagTangBormanis2024   lvl = L;  Δt = 4e-4/2^L, the deck's own rule
#   rotorDaoNazarov2022      :init_refine_lvl => L,  :Δt => 5e-4/2^L    (6.25e-5 at L = 3)
#   blastBalsaraSpicer1999   :init_refine_lvl => L,  :Δt => 1.6e-5/2^L  (2e-6 at L = 3)
#
# The run is then the case MHD <case>_lvl<L>: its output goes to
# <output_dir>/MHD/<case>_lvl<L>/output-<date>/ and its log to <case>_lvl<L>.<jobid>.out here.
#
# CORES: about 256 elements per rank, as 512² on 1024 ranks: L = 4 -> 1024 ranks (8 nodes of 128),
# 3 -> 256 (2 nodes), 2 -> 64, 1 -> 16, 0 -> 4. SUB_RANKS_<L> overrides one level.
#
# A setup job (MPI preferences, precompilation, warm-up) runs first, once per call, and the runs
# wait for it: several jobs precompiling the same depot at the same time would corrupt it.
# SUB_SETUP=0 skips it (the depot is already precompiled, e.g. by an earlier call).
#
# Settings: SUB_ACCOUNT (smarras), SUB_PARTITION (general), SUB_QOS (standard), SUB_TIME
# (71:59:00), SUB_CORES_PER_NODE (128), SUB_MEM_PER_CPU (4000M). The modules are Julia/1.11.9 and
# GCC MPICH (edit header() for another cluster).
set -eu
cd "$(dirname "$0")/.."
ROOT=$(pwd)
CASE=${1:-}
case "$CASE" in
    orszagTangBormanis2024) DEF_LEVELS="5" ;;
    rotorDaoNazarov2022)    DEF_LEVELS="3 4";     DT0=5.0e-4 ;;
    blastBalsaraSpicer1999) DEF_LEVELS="2 3 4";   DT0=1.6e-5 ;;
    *) echo "usage: $0 orszagTangBormanis2024 | rotorDaoNazarov2022 | blastBalsaraSpicer1999"; exit 1 ;;
esac
SRC=problems/MHD/$CASE
LEVELS=${SUB_LEVELS:-$DEF_LEVELS}
ACCOUNT=${SUB_ACCOUNT:-smarras}
PARTITION=${SUB_PARTITION:-general}
QOS=${SUB_QOS:-standard}
TIME=${SUB_TIME:-71:59:00}
CPN=${SUB_CORES_PER_NODE:-128}
MEM=${SUB_MEM_PER_CPU:-4000M}
DRY=${SUB_DRY:-0}
SETUP=${SUB_SETUP:-1}

ranks_of() {            # ~256 elements per rank: (32·2^L)²/256 = 4·4^L, capped at 1024
    eval "r=\${SUB_RANKS_$1:-}"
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

# the deck of level $1, written to $2
deck() {
    L=$1
    if [ "$CASE" = orszagTangBormanis2024 ]; then
        sed -E "s/^([[:space:]]*)lvl = .*/\1lvl = $L/" $SRC/user_inputs.jl > "$2"
        grep -qE "^[[:space:]]*lvl = $L\$" "$2" || { echo "could not set lvl in $2"; exit 1; }
    else
        dt=$(awk -v d=$DT0 -v l=$L 'BEGIN{printf "%.6g", d/2^l}')
        ref=$([ "$L" -gt 0 ] && echo true || echo false)
        sed -E -e "s/^([[:space:]]*:Δt[[:space:]]*=>)[^,]*,/\1 $dt,/" \
               -e "s/^([[:space:]]*:init_refine_lvl[[:space:]]*=>)[^,]*,/\1 $L,/" \
               -e "s/^([[:space:]]*:linitial_refine[[:space:]]*=>)[^,]*,/\1 $ref,/" $SRC/user_inputs.jl > "$2"
        grep -qE "^[[:space:]]*:Δt[[:space:]]*=> $dt," "$2" && grep -qE "^[[:space:]]*:init_refine_lvl[[:space:]]*=> $L," "$2" ||
            { echo "could not set the level and time step in $2"; exit 1; }
    fi
}

mkdir -p slurm_mhd
dep=""
if [ "$SETUP" = "1" ]; then
    {
        header ${CASE}_setup 1 16
        cat <<'BODY'
export JULIA_PKG_PRECOMPILE_AUTO=1
julia --project=. -e 'using MPIPreferences; MPIPreferences.use_system_binary()'
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
julia --project=. -e 'using MPI; using Jexpresso'
BODY
    } > slurm_mhd/${CASE}_setup.sbatch
    setup=$(submit slurm_mhd/${CASE}_setup.sbatch)
    echo "setup job $setup"
    dep="--dependency=afterok:$setup"
fi

for L in $LEVELS; do
    d=problems/MHD/${CASE}_lvl$L
    mkdir -p "$d"
    cp $SRC/initialize.jl $SRC/user_flux.jl $SRC/user_source.jl $SRC/user_bc.jl $SRC/user_primitives.jl "$d"/
    deck "$L" "$d"/user_inputs.jl
    np=$(ranks_of "$L")
    nodes=$(( (np + CPN - 1) / CPN ))
    tpn=$(( np < CPN ? np : CPN ))
    nel=$(( 32 * 2**L ))
    {
        header ${CASE}_lvl$L $nodes $tpn
        cat <<BODY
export JULIA_PKG_PRECOMPILE_AUTO=0   # ranks must never attempt to precompile
echo "$CASE lvl $L: ${nel}x${nel} elements on $np ranks, started \$(date)"
mpirun -np $np julia --project=. src/Jexpresso.jl MHD ${CASE}_lvl$L
echo "finished \$(date)"
BODY
    } > slurm_mhd/${CASE}_lvl$L.sbatch
    job=$(submit slurm_mhd/${CASE}_lvl$L.sbatch $dep)
    echo "lvl $L: ${nel}x${nel} elements, $np ranks on $nodes node(s), job $job, case MHD ${CASE}_lvl$L"
done
