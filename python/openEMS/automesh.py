# -*- coding: utf-8 -*-
"""
Created on Sun Feb 19 20:29:25 2017

@author: thorsten
"""

import sys
import numpy as np

from CSXCAD import CSPrimitives
from CSXCAD.Utilities import CheckNyDir, GetMultiDirs
from openEMS.physical_constants import C0

def mesh_combine(mesh1, mesh2, sort=True):
    mesh = [None, None, None]
    for ny in range(3):
        if mesh1[ny] is None and mesh2[ny] is None:
            continue
        elif mesh1[ny] is None:
            mesh[ny] = mesh2[ny]
        elif mesh2[ny] is None:
            mesh[ny] = mesh1[ny]
        else:
            mesh[ny] = list(sorted(mesh1[ny] + mesh2[ny]))
    return mesh

def mesh_hint_from_primitive(primitive, dirs, **kw):
    if primitive.GetType() == CSPrimitives.PrimitiveType.POINT:
        return mesh_hint_from_point(primitive, dirs, **kw)
    if primitive.GetType() == CSPrimitives.PrimitiveType.BOX:
        return mesh_hint_from_box(primitive, dirs, **kw)
    else:
        return None

def mesh_hint_from_point(point, dirs, **kw):
    """ mesh_hint_from_point(point, dirs)

    Get a grid hint for the coordinates of the point.

    :param dirs: str -- 'x','y','z' or 'xy', 'yz' or 'xyz' or 'all'
    :param mesh: combine mesh hint to existing mesh
    :returns: (3,) list of mesh hints
    """
    hint = [None, None, None]
    coord = point.GetCoord()
    for ny in GetMultiDirs(dirs):
        hint[ny] = [coord[ny],]
    if 'mesh' in kw:
        return mesh_combine(hint, kw['mesh'])
    return hint

def mesh_hint_from_box(box, dirs, **kw):
    """ mesh_hint_from_box(box, dirs, metal_edge_res=None, **kw)

    Get a grid hint for the edges of the given box with an an optional 2D metal
    edge resolution.

    :param dirs: str -- 'x','y','z' or 'xy', 'yz' or 'xyz' or 'all'
    :param metal_edge_res: float -- 2D flat edge resolution
    :param up_dir: bool -- Enable upper edge
    :param down_dir: bool -- Enable lower edge
    :param mesh: combine mesh hint to existing mesh
    :returns: (3,) list of mesh hints
    """
    metal_edge_res = kw.get('metal_edge_res', None)
    up_dir   = kw.get('up_dir'  , True)
    down_dir = kw.get('down_dir', True)

    if metal_edge_res is None:
        mer = 0
    else:
        mer = np.array([-1.0, 2.0])/3 * metal_edge_res
    if box.HasTransform():
        sys.stderr.write('FDTD::automesh: Warning, cannot add edges to grid with transformations enabled\n')
        return
    hint = [None, None, None]
    start = np.fmin(box.GetStart(), box.GetStop())
    stop  = np.fmax(box.GetStart(), box.GetStop())
    for ny in GetMultiDirs(dirs):
        hint[ny] = []
        if metal_edge_res is not None and stop[ny]-start[ny]>metal_edge_res:
            if down_dir:
                hint[ny].append(start[ny]-mer[0])
                hint[ny].append(start[ny]-mer[1])
            if up_dir:
                hint[ny].append(stop[ny]+mer[0])
                hint[ny].append(stop[ny]+mer[1])
        elif stop[ny]-start[ny]:
            if down_dir:
                hint[ny].append(start[ny])
            if up_dir:
                hint[ny].append(stop[ny])
        else:
            hint[ny].append(start[ny])
    if 'mesh' in kw:
        return mesh_combine(hint, kw['mesh'])
    return hint

def _cell_sizes(mesh):
    """ Smallest and largest cell of each line interval, per direction.

    On a cylindrical mesh the azimuthal cells are arc lengths: smallest at the
    innermost radius (other than 0), largest at the outermost.
    """
    from CSXCAD.CSRectGrid import CoordinateSystem
    sizes = []
    for ny in range(3):
        d = np.diff(mesh.GetLines(ny))
        if len(d) == 0:
            raise ValueError('mesh direction {} has fewer than 2 lines'.format(ny))
        sizes.append((d, d))
    if int(mesh.GetMeshType()) == int(CoordinateSystem.CYLINDRICAL):
        rho = np.asarray(mesh.GetLines(0))
        d = sizes[1][0]
        sizes[1] = (d*rho[rho > 0].min(), d*rho.max())
    return sizes

def mesh_estimate_cfl_timestep(mesh):
    """ mesh_estimate_cfl_timestep(mesh)

    Estimate the maximum CFL time step of the given mesh needed to ensure numerical stability,
    assuming propagation in pure vacuum.

    :returns: the maximum CFL time step, in seconds
    """
    from CSXCAD.CSRectGrid import CoordinateSystem
    inv_sq = [np.min(d_min)**-2.0 for d_min, _ in _cell_sizes(mesh)]
    if int(mesh.GetMeshType()) == int(CoordinateSystem.CYLINDRICAL) and mesh.GetLine(0, 0) == 0:
        inv_sq[1] *= 8   # the cells at the axis, as found by the solver
    return mesh.GetDeltaUnit() / (C0 * np.sqrt(np.sum(inv_sq)))


class MeshQuality:
    """ Result of :func:`mesh_quality`, print it for a readable report.

    Attributes
    ----------
    directions : list of dict
        Per direction `name`, `n_lines`, `d_min`, `d_max`, `max_ratio`, the
        coordinates `d_min_pos`, `d_max_pos` and `max_ratio_pos` where they
        occur, and `ratio_counts`, the number of neighbouring cells above each
        of `thresholds`. Sizes are in drawing units.
    total_cells : int
    time_step : float
        Estimated CFL time step in seconds, see :func:`mesh_estimate_cfl_timestep`.
    """
    def __init__(self, mesh, ratio, min_res, max_res, thresholds):
        from CSXCAD.CSRectGrid import CoordinateSystem
        self.ratio      = ratio
        self.min_res    = min_res
        self.max_res    = max_res
        self.thresholds = tuple(thresholds)
        self.time_step  = mesh_estimate_cfl_timestep(mesh)
        self.directions = []
        self._issues    = []
        cyl = int(mesh.GetMeshType()) == int(CoordinateSystem.CYLINDRICAL)
        tol = 1 + 1e-6   # a cell exactly at a limit meets it, despite rounding
        for ny, (small, large) in enumerate(_cell_sizes(mesh)):
            name  = ('rho', 'alpha', 'z')[ny] if cyl else 'xyz'[ny]
            lines = np.asarray(mesh.GetLines(ny))
            d = np.diff(lines)
            if cyl and ny == 1 and np.isclose(lines[-1]-lines[0], 2*np.pi):
                d = np.append(d, d[0])   # closed: the last cell meets the first
            r = np.maximum(d[1:]/d[:-1], d[:-1]/d[1:]) if len(d) > 1 else np.ones(1)
            i_min, i_max, i_r = np.argmin(small), np.argmax(large), np.argmax(r)
            q = dict(name=name, n_lines=len(lines),
                     d_min=float(small[i_min]), d_min_pos=float(lines[i_min]),
                     d_max=float(large[i_max]), d_max_pos=float(lines[i_max]),
                     max_ratio=float(r[i_r]), max_ratio_pos=float(lines[i_r+1]),
                     ratio_counts=[int(np.sum(r > t*tol)) for t in self.thresholds])
            self.directions.append(q)

            msg = '{0}: {1} {2:.4g} {3} {4:.4g} at {0}={5:.6g} ({6} in total)'
            n = np.sum(r > ratio*tol)
            if n:
                self._issues.append(msg.format(name, 'cell ratio', q['max_ratio'], '>', ratio, q['max_ratio_pos'], n))
            limit = min_res
            if min_res is None and max_res is not None and name != 'alpha':
                limit = max_res/100   # not alpha: tiny near the axis, what a multi-grid is for
            n = 0 if limit is None else np.sum(small*tol < limit)
            if n:
                self._issues.append(msg.format(name, 'cell size', q['d_min'], '<', limit, q['d_min_pos'], n))
            n = 0 if max_res is None else np.sum(large > max_res*tol)
            if n:
                self._issues.append(msg.format(name, 'cell size', q['d_max'], '>', max_res, q['d_max_pos'], n))
        self.total_cells = int(np.prod([q['n_lines']-1 for q in self.directions], dtype=np.int64))

    def Issues(self):
        """ One line of text per limit that is not met, empty for a good mesh. """
        return list(self._issues)

    def IsGood(self):
        """ True if all limits are met. """
        return not self._issues

    def __str__(self):
        row = '{:>5s} {:>7} {:>11} {:>11} {:>10}' + ' {:>7}'*len(self.thresholds)
        out = [row.format('dir', 'lines', 'min cell', 'max cell', 'max ratio',
                          *['> {:g}'.format(t) for t in self.thresholds])]
        for q in self.directions:
            out.append(row.format(q['name'], q['n_lines'], '{:.4g}'.format(q['d_min']),
                                  '{:.4g}'.format(q['d_max']), '{:.2f}'.format(q['max_ratio']),
                                  *q['ratio_counts']))
        out.append('cells: {:.3g}, time step: {:.4g} s'.format(self.total_cells, self.time_step))
        out.append('mesh ok' if self.IsGood() else 'mesh NOT ok:')
        out += ['  ' + i for i in self._issues]
        return '\n'.join(out)


def mesh_quality(mesh, ratio=2.0, min_res=None, max_res=None, thresholds=(1.5, 2.0, 3.0)):
    """ mesh_quality(mesh, ratio=2.0, min_res=None, max_res=None, thresholds=(1.5, 2.0, 3.0))

    Check the cell sizes and the grading of a mesh before running a simulation.
    Only the mesh lines are looked at, not the geometry or its materials.

    :param mesh: CSRectGrid -- the mesh, e.g. `CSX.GetGrid()`
    :param ratio: float -- largest allowed size ratio of neighbouring cells. A
                  ratio of 2 can always be reached by halving cells, without
                  making the smallest one smaller.
    :param min_res: float -- smallest allowed cell in drawing units, a smaller
                    one costs time step. Default is `max_res`/100 if that is
                    given, except for the azimuthal cells; 0 for no limit
    :param max_res: float -- largest allowed cell in drawing units
    :param thresholds: tuple -- the cell ratios counted in the report
    :returns: :class:`MeshQuality`

    Examples
    --------
    >>> q = mesh_quality(CSX.GetGrid(), max_res=res)
    >>> if not q.IsGood():
    ...     print(q)

    On a cylindrical mesh the azimuthal sizes are arc lengths, the smallest at
    the innermost radius (other than 0), the largest at the outermost.
    """
    return MeshQuality(mesh, ratio, min_res, max_res, thresholds)
