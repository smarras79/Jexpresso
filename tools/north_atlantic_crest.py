"""Measure the first outgoing tsunami crest. Run with pvpython --no-mpi and the solver log."""
import re
import sys
from pathlib import Path

import matplotlib.tri as tri
import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader


def read_grid(path):
    reader = vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.Update()
    return reader.GetOutput()


def transects(grid):
    # Azimuthal equidistant coordinates put the four great-circle rays on the
    # coordinate axes. Use the output's own subcells so land stays masked.
    xyz = vtk_to_numpy(grid.GetPoints().GetData())
    radius = np.linalg.norm(xyz, axis=1)
    unit = xyz / radius[:, None]
    lat, lon = np.deg2rad([30, -40])
    center = [np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)]
    east = np.array([-np.sin(lon), np.cos(lon), 0.0])
    north = np.cross(center, east)
    x, y = unit @ east, unit @ north
    sine = np.hypot(x, y)
    scale = radius * np.arctan2(sine, unit @ center) / np.maximum(sine, 1e-15)
    quads = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).reshape(-1, 4)
    triangles = np.concatenate([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])
    mesh = tri.Triangulation(x * scale, y * scale, triangles)
    distance = np.arange(0., 6e6, 1000.)
    rays = {}
    for name, dx, dy in [('east',1,0), ('west',-1,0), ('north',0,1), ('south',0,-1)]:
        inside = mesh.get_trifinder()(dx*distance, dy*distance) >= 0
        stop = next((i for i, ok in enumerate(inside) if not ok), len(inside))
        rays[name] = (distance[:stop], dx, dy)
    return mesh, rays


def main(logfile):
    writes = re.findall(r'writing (.+?/sphere_(?:grid_ho|\d+)\.vtu) at t = ([\d.]+) s', logfile.read_text())
    mesh, rays = transects(read_grid(writes[0][0]))
    speed = np.sqrt(9.80616*4000)
    samples = {name: [] for name in rays}
    for path, time in writes:
        t = float(time)
        if not 2*3600 <= t <= 4*3600+15:
            continue
        grid = read_grid(path)
        height = vtk_to_numpy(grid.GetPointData().GetArray('h'))
        interpolate = tri.LinearTriInterpolator(mesh, height)
        for name, (distance, dx, dy) in rays.items():
            # Allow one Gaussian e-folding width between the estimated front and
            # the first land/basin edge to limit contamination by reflected waves.
            if distance[-1] - t*speed < 0.1*6.37122e6:
                continue
            h = interpolate(dx*distance, dy*distance)
            peak = distance[np.argmax(h)]
            # Local quadratic over ±100 km resolves the smooth crest between
            # output nodes. The Gaussian e-folding width is 637 km.
            near = np.abs(distance - peak) <= 100e3
            a, b, _ = np.polyfit(distance[near] - peak, h[near] - 4000, 2)
            offset = -b / (2*a)
            if a >= 0 or abs(offset) > 100e3:
                raise ValueError(f'Unresolved {name} crest at {t} s')
            crest = peak + offset
            samples[name].append((t, crest))
    for name, rows in samples.items():
        if len(rows) < 2:
            raise ValueError(f'{name} has only {len(rows)} pre-reflection samples')
        t, d = np.array(rows).T
        slope = np.polyfit(t, d, 1)[0]
        method = 'two-point estimate' if len(t) == 2 else 'linear fit'
        print(f'{name:5s} {slope:6.2f} m/s   {100*(slope/speed-1):+5.2f}%   '
              f'{len(t)} outputs   {t[0]/3600:.3f}–{t[-1]/3600:.3f} h   {method}')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
