#!/bin/bash
# Orszag-Tang at several resolutions, one Slurm job each: tools/mhd_submit_levels.sh for this case.
# The OT_* settings of the first version of this script are passed on as SUB_*.
for v in LEVELS DRY ACCOUNT PARTITION QOS TIME CORES_PER_NODE MEM_PER_CPU RANKS_0 RANKS_1 RANKS_2 RANKS_3 RANKS_4; do
    eval "x=\${OT_$v:-}"; [ -n "$x" ] && export SUB_$v="$x"
done
exec "$(dirname "$0")/mhd_submit_levels.sh" orszagTangBormanis2024
