#!/bin/bash
# Prepare an output dir for a benchmark restart at t=13200 (iter_45) from the
# M0_WEAKFILT production dump: hard-linked VTU pieces, the static p4est forest
# (iter_19 is the only checkpoint the run ever wrote; the mesh is static), and a
# one-entry simulation.pvd whose last/only entry is iter_45 @ 13200.
set -euo pipefail
TAG=${1:?}
SRC=/home/hang/gigales_imex_out/giga_les_MOST_unif60x60_imex_imex_dt2.0_M0_WEAKFILT/CompEuler/giga_les_MOST_unif60x60_imex/output
OUT=/home/hang/gigales_imex_out/giga_les_MOST_unif60x60_imex_imex_dt2.0_$TAG/CompEuler/giga_les_MOST_unif60x60_imex/output
if [ -d "$OUT/iter_45" ]; then echo "already prepared: $OUT"; exit 0; fi
mkdir -p "$OUT/iter_45"
for f in "$SRC"/iter_45/iter_45_*.vtu; do ln "$f" "$OUT/iter_45/"; done
ln "$SRC/iter_45.pvtu" "$OUT/iter_45.pvtu"
cp "$SRC/iter_19/iter_19.p4est" "$OUT/iter_45/iter_45.p4est"
cat > "$OUT/simulation.pvd" <<EOF
<?xml version="1.0"?>
<VTKFile type="Collection" version="0.1">
  <Collection>
    <DataSet timestep="13200.0" file="iter_45.pvtu"/>
  </Collection>
</VTKFile>
EOF
echo "prepared: $OUT"
