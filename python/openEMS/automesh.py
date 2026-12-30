# -*- coding: utf-8 -*-
"""
Mesh lines from the geometry, see
:meth:`openEMS.openEMS.AddEdges2Grid`.
"""

import warnings
import numpy as np

from typing import TYPE_CHECKING, Optional, Sequence

from CSXCAD.CSRectGrid import CSRectGrid

if TYPE_CHECKING:
    from openEMS._types import Lines, MeshHint

from CSXCAD import CSPrimitives
from CSXCAD.Utilities import CheckNyDir, GetMultiDirs
from openEMS.physical_constants import C0

def _MultiDirs(dirs):
    ny = GetMultiDirs(dirs)
    if ny is None:
        raise ValueError("directions must be 'x', 'y', 'z', a combination like 'xy' or 'all', got {!r}".format(dirs))
    return ny

def mesh_combine(mesh1: 'Sequence[Optional[Lines]]', mesh2: 'Sequence[Optional[Lines]]',
                 sort: bool=True) -> 'MeshHint':
    """
    Join two sets of mesh hints.

    Parameters
    ----------
    mesh1, mesh2 : list of 3
        Per direction a sequence of lines, or None.
    sort : bool, optional
        Sort the joined lines, default True.

    Returns
    -------
    list of 3
        Per direction the lines of both, None if both are None.

    Examples
    --------
    >>> from openEMS.automesh import mesh_combine
    >>> mesh_combine([[3, 1], None, None], [[2], [0], None])
    [[1, 2, 3], [0], None]
    """
    mesh = [None, None, None]
    for ny in range(3):
        if mesh1[ny] is None and mesh2[ny] is None:
            continue
        elif mesh1[ny] is None:
            mesh[ny] = mesh2[ny]
        elif mesh2[ny] is None:
            mesh[ny] = mesh1[ny]
        else:
            # not with +, which adds numpy arrays element by element
            mesh[ny] = list(mesh1[ny]) + list(mesh2[ny])
            if sort:
                mesh[ny].sort()
    return mesh

def _has_transform(primitive):
    # its coordinates are those before the transform, no place for a mesh line
    if primitive.HasTransform():
        warnings.warn('no mesh lines for a {} with a transform (property "{}")'.format(
            primitive.GetTypeName(), primitive.GetProperty().GetName()), stacklevel=3)   # the caller of the hint function
        return True
    return False

def mesh_hint_from_primitive(primitive: CSPrimitives.CSPrimitives, dirs: str, *,
                             metal_edge_res: Optional[float]=None, up_dir: bool=True,
                             down_dir: bool=True,
                             mesh: 'Sequence[Optional[Lines]] | None'=None) -> 'MeshHint | None':
    """
    Mesh hints for a primitive, see :func:`mesh_hint_from_box`,
    :func:`mesh_hint_from_polygon` and :func:`mesh_hint_from_point`.

    Parameters
    ----------
    primitive : CSXCAD primitive
        A box, a point, a polygon or a linear polygon. Others, and ones with a
        transformation, give a warning and no hint.
    dirs : str
        'x', 'y', 'z', a combination like 'xy', or 'all'.
    metal_edge_res, up_dir, down_dir, mesh : optional
        See :func:`mesh_hint_from_box`; the first three do not apply to a point.

    Returns
    -------
    list of 3 or None
        Per direction the mesh lines in drawing units, or None for a direction
        without any. Add them with ``grid.AddLine(n, hint[n])``.
    """
    prim_type = primitive.GetType()
    if prim_type not in (
        CSPrimitives.PrimitiveType.POINT,
        CSPrimitives.PrimitiveType.BOX,
        CSPrimitives.PrimitiveType.POLYGON,
        CSPrimitives.PrimitiveType.LINPOLY,
    ):
        warnings.warn('no mesh lines for a {} (property "{}"), only for boxes, points and polygons'.format(
            primitive.GetTypeName(), primitive.GetProperty().GetName()), stacklevel=2)
        return None
    if _has_transform(primitive):
        return None
    if prim_type == CSPrimitives.PrimitiveType.POINT:
        return mesh_hint_from_point(primitive, dirs, mesh=mesh)
    if prim_type == CSPrimitives.PrimitiveType.BOX:
        return mesh_hint_from_box(primitive, dirs, metal_edge_res=metal_edge_res,
                                  up_dir=up_dir, down_dir=down_dir, mesh=mesh)
    return mesh_hint_from_polygon(primitive, dirs, metal_edge_res=metal_edge_res,
                                  up_dir=up_dir, down_dir=down_dir, mesh=mesh)

def mesh_hint_from_point(point: CSPrimitives.CSPrimPoint, dirs: str, *,
                         mesh: 'Sequence[Optional[Lines]] | None'=None) -> 'MeshHint | None':
    """
    The mesh lines through a point.

    Parameters
    ----------
    point : CSXCAD.CSPrimitives.CSPrimPoint
        The point.
    dirs : str
        'x', 'y', 'z', a combination like 'xy', or 'all'.
    mesh : list of 3, optional
        Further hints to join with these.

    Returns
    -------
    list of 3 or None
        Per direction the mesh lines in drawing units, or None for a direction
        without any. Add them with ``grid.AddLine(n, hint[n])``.
    """
    if _has_transform(point):
        return None
    hint = [None, None, None]
    coord = point.GetCoord()
    for ny in _MultiDirs(dirs):
        hint[ny] = [coord[ny],]
    if mesh is not None:
        return mesh_combine(hint, mesh)
    return hint

def mesh_hint_from_box(box: CSPrimitives.CSPrimBox, dirs: str, *, metal_edge_res: Optional[float]=None,
                       up_dir: bool=True, down_dir: bool=True,
                       mesh: 'Sequence[Optional[Lines]] | None'=None) -> 'MeshHint | None':
    """
    The mesh lines at the edges of a box.

    Parameters
    ----------
    box : CSXCAD.CSPrimitives.CSPrimBox
        The box.
    dirs : str
        'x', 'y', 'z', a combination like 'xy', or 'all'.
    metal_edge_res : float, optional
        Resolution at the edge of flat metal, in drawing units: two lines per edge,
        a third of it inside and two thirds outside the box, instead of one line on
        the edge. Only in the directions in which the box is wider than it.
    up_dir, down_dir : bool, optional
        Lines at the upper and at the lower edges, both by default.
    mesh : list of 3, optional
        Further hints to join with these.

    Returns
    -------
    list of 3 or None
        Per direction the mesh lines in drawing units, or None for a direction
        without any. Add them with ``grid.AddLine(n, hint[n])``.
    """
    if metal_edge_res is None:
        mer = 0
    else:
        mer = np.array([-1.0, 2.0])/3 * metal_edge_res
    if _has_transform(box):
        return None
    hint = [None, None, None]
    start = np.fmin(box.GetStart(), box.GetStop())
    stop  = np.fmax(box.GetStart(), box.GetStop())
    for ny in _MultiDirs(dirs):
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
    if mesh is not None:
        return mesh_combine(hint, mesh)
    return hint

def _polygon_edge_lines(x, y):
    # the edges at a constant x and the bounding box; the corners of a curved
    # or slanted outline would only give tiny cells
    tol = 1e-6*max(np.ptp(x), np.ptp(y))
    dx, dy = np.abs(np.roll(x, -1)-x), np.abs(np.roll(y, -1)-y)
    lines = np.sort(np.concatenate([[x.min(), x.max()], x[(dx<=tol) & (dy>tol)]]))
    return lines[np.r_[True, np.diff(lines)>tol]].tolist()

def mesh_hint_from_polygon(polygon: CSPrimitives.CSPrimPolygon, dirs: str, *,
                           metal_edge_res: Optional[float]=None, up_dir: bool=True,
                           down_dir: bool=True,
                           mesh: 'Sequence[Optional[Lines]] | None'=None) -> 'MeshHint | None':
    """
    The mesh lines of a polygon or a linear polygon: at the edges parallel to an
    axis, around its bounding box and in its plane, or at both ends of its
    length. Slanted and curved edges get no lines of their own.

    Parameters
    ----------
    polygon : CSXCAD.CSPrimitives.CSPrimPolygon
        The polygon or linear polygon.
    dirs : str
        'x', 'y', 'z', a combination like 'xy', or 'all'.
    metal_edge_res : float, optional
        Not supported for a polygon, ignored with a warning.
    up_dir, down_dir : bool, optional
        Lines at the upper and at the lower end of a linear polygon, both by
        default.
    mesh : list of 3, optional
        Further hints to join with these.

    Returns
    -------
    list of 3 or None
        Per direction the mesh lines in drawing units, or None for a direction
        without any. Add them with ``grid.AddLine(n, hint[n])``.
    """
    if _has_transform(polygon):
        return None
    if metal_edge_res is not None:
        warnings.warn('metal_edge_res is ignored for a {} (property "{}")'.format(
            polygon.GetTypeName(), polygon.GetProperty().GetName()), stacklevel=2)

    norm_dir = polygon.GetNormDir()
    dir_p  = (norm_dir + 1) % 3
    dir_pp = (norm_dir + 2) % 3

    x0, x1 = polygon.GetCoords()
    elevation = float(polygon.GetElevation())

    if polygon.GetType() == CSPrimitives.PrimitiveType.LINPOLY:
        length = float(polygon.GetLength())
        start, stop = sorted((elevation, elevation + length))
        if stop - start:
            norm_lines = []
            if down_dir:
                norm_lines.append(start)
            if up_dir:
                norm_lines.append(stop)
        else:
            norm_lines = [elevation]
    else:
        norm_lines = [elevation]

    axis_lines = [None, None, None]
    axis_lines[norm_dir] = norm_lines
    axis_lines[dir_p]    = _polygon_edge_lines(x0, x1)
    axis_lines[dir_pp]   = _polygon_edge_lines(x1, x0)

    hint = [None, None, None]
    for ny in _MultiDirs(dirs):
        hint[ny] = axis_lines[ny]
    if mesh is not None:
        return mesh_combine(hint, mesh)
    return hint

def mesh_estimate_cfl_timestep(mesh: CSRectGrid) -> float:
    """
    The CFL timestep limit of a mesh in vacuum, from the smallest cell per
    direction.

    Parameters
    ----------
    mesh : CSXCAD.CSRectGrid.CSRectGrid
        A Cartesian mesh with lines in all three directions.

    Returns
    -------
    float
        Timestep in s. openEMS computes its own, which is usually not smaller.
    """
    invMinDiff = [None, None, None]
    for ny in range(3):
        invMinDiff[ny] = np.min(np.diff(mesh.GetLines(ny))) ** -2

    delta_t = mesh.GetDeltaUnit() / (C0 * np.sqrt(np.sum(invMinDiff)))

    return delta_t

