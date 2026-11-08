#!/usr/bin/env python3
"""Convert snap_stats.py output (.npz, fields (z, x)) to a ParaView-readable
rectilinear grid (.vtr) on the same x-z plane as les_proj_<k>_xz_tavg.vtr.

Usage: python3 tools/npz_to_vtr.py snap_icp1.npz [out.vtr]
"""
import sys
import numpy as np
import pyvista as pv

src = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else src.replace('.npz', '.vtr')
d = np.load(src)
x, z = d['x'], d['z']
g = pv.RectilinearGrid(x, np.array([0.0]), z)          # dims (nx, 1, nz)
for k in d.files:
    if k in ('x', 'z', 'n_samples'):
        continue
    F = d[k]                                           # (nz, nx)
    g.point_data[k] = F.ravel(order='C')               # VTK order: x fastest, then z
g.field_data['n_samples'] = np.array([int(d['n_samples'])])
g.save(out)
print(f'wrote {out}: {len(x)} x {len(z)}, {len(g.point_data)} fields')
