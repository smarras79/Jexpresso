"""Compare one serial .vtu with the same-time .pvtu, including mirrored coastal nodes.

Run both NorthAtlanticReducedGravity decks with identical inputs, then run
pvpython --no-mpi test/check_north_atlantic_mpi_walls.py serial.vtu parallel.pvtu
on the corresponding first or second day of output.
"""
import argparse
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader


def fields(path):
    if not path.is_file():
        raise FileNotFoundError(path)
    reader = vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.Update()
    grid = reader.GetOutput()
    coordinates = vtk_to_numpy(grid.GetPoints().GetData()).copy()
    data = grid.GetPointData()
    state = np.column_stack([vtk_to_numpy(data.GetArray(k)) for k in ('h', 'u', 'v', 'w')])
    return coordinates, state


def compare(serial_path, parallel_path):
    coordinates, reference = fields(serial_path)
    # Partitions can number nodes differently. Match locations to 1 mm on a
    # grid with kilometre-scale minimum spacing, keeping every copy on a seam.
    lookup = {tuple(x): i for i, x in enumerate(coordinates.round(3))}
    assert len(lookup) == len(coordinates)
    seen = set()
    error = np.zeros(4)
    for piece in ET.parse(parallel_path).findall('.//Piece'):
        xyz, state = fields(parallel_path.parent / piece.attrib['Source'])
        ids = [lookup[tuple(x)] for x in xyz.round(3)]
        seen.update(ids)
        error = np.maximum(error, np.max(np.abs(state - reference[ids]), axis=0))
    assert len(seen) == len(reference), 'Parallel output is missing serial nodes'
    print(f'{len(seen)} nodes; maximum errors [h, u, v, w] = {error}')
    assert np.all(error < [1e-9, 1e-11, 1e-11, 1e-11]), 'Partition-dependent solution'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('serial', type=Path)
    parser.add_argument('parallel', type=Path)
    args = parser.parse_args()
    compare(args.serial, args.parallel)
