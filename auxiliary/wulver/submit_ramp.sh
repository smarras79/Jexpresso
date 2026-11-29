#!/bin/bash -l
#SBATCH --job-name=ramp_m7
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --partition=general
#SBATCH --qos=standard
#SBATCH --account=smarras
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=128
#SBATCH --time=71:59:00
#SBATCH --mem-per-cpu=4000M
#
# problems/CompEuler/rampCaoEtAl2021_M7 — the Mach-7.7 15-degree compression ramp
# of Cao, Hao, Klioutchnikov, Olivier & Wen, JFM 912 A3 (2021).
#
#   sbatch --time=00:30:00 auxiliary/wulver/submit_ramp.sh          # the probe (default)
#   sbatch --export=ALL,RAMP_STAGE=coarse  auxiliary/wulver/submit_ramp.sh
#   sbatch --export=ALL,RAMP_STAGE=uniform auxiliary/wulver/submit_ramp.sh
#
# WHY A STAGE SELECTOR. The deck already keeps the mesh and Delta_t together
# (RAMP_MESHES in user_inputs.jl), because Delta_t is set by the wall-normal
# spacing. What it cannot keep together from here is HOW LONG to run: a probe
# asked for as a TIME runs four times more steps on the coarse grid than on the
# uniform one, which is the same coupling leaking back out. So the deck takes
# JEXPRESSO_RAMP_STEPS, a number of time steps, and converts it with whichever
# Delta_t the mesh selected -- and this script only has to name a stage.
#
#   STAGE   | mesh     | elements | dt    | steps   | what it is
#   --------+----------+----------+-------+---------+----------------------------
#   probe   | coarse   |   27 000 | 4e-9  |   5 000 | the diagnostic   <- default
#   coarse  | coarse   |   27 000 | 4e-9  | 500 000 | full tend, coarse grid
#   probeU  | uniform  |  107 869 | 1e-9  |   5 000 | the probe on the fine grid
#   uniform | uniform  |  107 869 | 1e-9  | 2 000 000 | the production run
#
# START WITH probe. Every failure of this case so far has been inside the first few
# hundred steps: the top-boundary shear put the first positivity repair on step 36,
# and the upstream strip killed the case on step 304 (both in README.md). So 5,000
# steps is a generous test of whether the inlet-datum, wall-line and top-boundary
# fixes (README.md, the three starting-field fixes) actually took. It costs minutes, not days, which is why --time is worth overriding on
# the sbatch line for it. Only go to `uniform` once a stage below it survives:
# 2,000,000 steps on 107,869 elements is ~380 core-hours.
#
# Other knobs, all optional, all defaulting to the deck:
#   RAMP_CMAX   DynSGS cap coefficient (deck: 0.1; 0.5 is MEASURED unstable here --
#               viscous CFL 0.582, died at step 597. See README.md)
#   RAMP_HOLD   :dsgs_hold_steps (deck: 0)
#   RAMP_DT     overrides the mesh's paired Delta_t -- see the warning below
#   NRANKS      MPI ranks (default 64; may go to 128 without touching #SBATCH)
#
# OVERRIDING RAMP_DT BREAKS THE PAIRING the deck exists to maintain, and it also
# rescales what RAMP_STEPS means. Use it only to walk Delta_t up deliberately
# after a stage survives: the headroom is CFL 0.30 at 4e-9 on the uniform grid
# and 8e-9 on the coarse one (README.md, "The C_max correction").

module load Julia/1.11.9
module load GCC MPICH

cd /project/smarras/smarras/Jexpresso/

export JULIA_NUM_THREADS=1          # avoid 64x64 thread oversubscription
export JULIA_PKG_PRECOMPILE_AUTO=1  # allow precompile during setup only

echo "--- 1. MPI preferences FIRST (before any compilation) ---"
julia --project=. -e 'using MPIPreferences; MPIPreferences.use_system_binary()'

echo "--- 2. Serial precompile (one process, many cores internally) ---"
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

echo "--- 3. Serial warm-up: exercise the real load path ---"
julia --project=. -e 'using MPI; using Jexpresso' 2>/dev/null || \
  julia --project=. -e 'include("src/Jexpresso.jl")' --warmup-only

#------------------------------------------------------------------------------
# The case configuration.
#
# Read AT INCLUDE TIME inside each rank's Julia process (user_inputs.jl and
# initialize.jl), so they have to be in the RANKS' environment: exported here,
# before mpirun. MPICH's Hydra propagates the whole environment by default, so
# `export` is enough. OpenMPI does NOT -- there it would need
# `mpirun -x JEXPRESSO_RAMP_MESH -x ...`; the MPICH-explicit form is
# `-genv JEXPRESSO_RAMP_MESH coarse`.
#------------------------------------------------------------------------------
RAMP_STAGE="${RAMP_STAGE:-probe}"

# GENARGS travels with the mesh name so the two cannot drift apart: it is what
# regenerates exactly the .msh the stage selects, and the guard below prints it.
case "$RAMP_STAGE" in
  probe)   export JEXPRESSO_RAMP_MESH=coarse  JEXPRESSO_RAMP_STEPS=5000 ;;
  coarse)  export JEXPRESSO_RAMP_MESH=coarse                           ;;
  probeU)  export JEXPRESSO_RAMP_MESH=uniform JEXPRESSO_RAMP_STEPS=5000 ;;
  uniform) export JEXPRESSO_RAMP_MESH=uniform                          ;;
  *) echo "ERROR: RAMP_STAGE='$RAMP_STAGE' is not one of probe coarse probeU uniform" >&2
     exit 1 ;;
esac

case "$JEXPRESSO_RAMP_MESH" in
  coarse)  GENARGS="--nx-plate  69 --nx-ramp  66 --ny 200 --py 1.0" ;;   # 135x200
  uniform) GENARGS="--nx-plate 137 --nx-ramp 132 --ny 401 --py 1.0" ;;   # 269x401
esac

# Optional overrides, exported only when asked so the log stays honest.
[ -n "${RAMP_CMAX:-}" ] && export JEXPRESSO_RAMP_CMAX="$RAMP_CMAX"
[ -n "${RAMP_HOLD:-}" ] && export JEXPRESSO_RAMP_HOLD="$RAMP_HOLD"
if [ -n "${RAMP_DT:-}" ]; then
  export JEXPRESSO_RAMP_DT="$RAMP_DT"
  echo "WARNING: RAMP_DT=$RAMP_DT overrides the Delta_t paired with the mesh, and"
  echo "         rescales what RAMP_STEPS means. Deliberate? See the header."
fi

# DELIBERATELY NOT SET: JEXPRESSO_DSGS_DEBUG. Its @printf in
# kernel/physics/SGS.jl has no rank guard, so on 64 ranks it is 64 interleaved
# streams of RANK-LOCAL numbers that read like global ones. The thing it is
# usually wanted for -- has nu saturated its cap? -- is already in every CFL block
# as "max nu", which soundSpeed.jl MPI.Allreduce(..., MAX)es and prints from
# rank 0. Compare it with Cmax*(Delem/5)*(|u|+c): equal means the cap binds and
# RAMP_CMAX is the lever; below it means :dsgs_CR binds and raising the cap does
# nothing. Use DSGS_DEBUG on a short 1-rank run if the per-equation residual
# breakdown and the argmax node are actually needed.

MESH_FILE="problems/CompEuler/rampCaoEtAl2021/ramp15_${JEXPRESSO_RAMP_MESH}.msh"
if [ ! -f "$MESH_FILE" ]; then
  echo "ERROR: $MESH_FILE is missing. Regenerate it with" >&2
  echo "  cd problems/CompEuler/rampCaoEtAl2021 && python3 generate_mesh.py \\" >&2
  echo "       $GENARGS -o ramp15_${JEXPRESSO_RAMP_MESH}.msh" >&2
  exit 1
fi

#------------------------------------------------------------------------------
# What ran, in the log. These runs differ only by environment, and a .out file
# that does not name its own configuration cannot be compared with the next one.
#------------------------------------------------------------------------------
NRANKS="${NRANKS:-64}"
echo "--- rampCaoEtAl2021_M7: stage $RAMP_STAGE on $NRANKS ranks ---"
env | grep '^JEXPRESSO_RAMP' | sort
echo "--- mesh file: $MESH_FILE ---"
echo "-------------------------------------------------------"

export JULIA_PKG_PRECOMPILE_AUTO=0  # ranks must never attempt to precompile

mpirun -np "$NRANKS" julia --project=. src/Jexpresso.jl CompEuler rampCaoEtAl2021_M7

#
# READING THE RESULT (problems/CompEuler/rampCaoEtAl2021_M7/README.md):
#
#   initialize.jl prints, every run:
#     delta_floor = ... = 4 x mesh.Delta_elem_s ... floor/ref = X
#         X < 1 is wanted. The coarse grid gives 0.87, so its boundary layer is
#         floor-dominated: that stage is a STABILITY test, not the bubble.
#     inlet datum = the profile at s = 0: u(0) = 0, T(0) = 293.0 K (the wall)
#         this line is the fix -- the inlet and the wall now ask for the same
#         thing at the corner instead of fighting across one LGL gap.
#
#   POSITIVITY REPAIR ENGAGED ... GLOBAL first repair at (x, y) on RHS call N
#     N <= 5          the FIRST time step: a boundary datum, not propagation
#     (0, 0) or y = 0 an inlet/wall datum is STILL inconsistent
#     the shocks      physics -- the starting-field fixes did their job
#     injected energy compare with the domain's own; much larger means the repair
#                     wrote the answer rather than corrected it
#
#   Viscous CFL / max nu  equal to Cmax*(Delem/5)*(|u|+c) means the cap binds
#
#   "100.0% of local entries non-finite" on every rank is :dsgs_norms => "domain"
#   globalizing a LOCAL defect through its two Allreduce per RHS call. The field
#   is gone; the first-repair coordinate is the locator.
#
