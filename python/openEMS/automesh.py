# -*- coding: utf-8 -*-
"""
Created on Sun Feb 19 20:29:25 2017

@author: thorsten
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

def mesh_combine(mesh1: 'Sequence[Optional[Lines]]', mesh2: 'Sequence[Optional[Lines]]',
                 sort: bool=True) -> 'MeshHint':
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
    if primitive.GetType() not in (CSPrimitives.PrimitiveType.POINT, CSPrimitives.PrimitiveType.BOX):
        warnings.warn('no mesh lines for a {} (property "{}"), only for boxes and points'.format(
            primitive.GetTypeName(), primitive.GetProperty().GetName()), stacklevel=2)
        return None
    if _has_transform(primitive):
        return None
    if primitive.GetType() == CSPrimitives.PrimitiveType.POINT:
        return mesh_hint_from_point(primitive, dirs, mesh=mesh)
    return mesh_hint_from_box(primitive, dirs, metal_edge_res=metal_edge_res,
                              up_dir=up_dir, down_dir=down_dir, mesh=mesh)

def mesh_hint_from_point(point: CSPrimitives.CSPrimPoint, dirs: str, *,
                         mesh: 'Sequence[Optional[Lines]] | None'=None) -> 'MeshHint | None':
    """
    Get a grid hint for the coordinates of the point.

    :param dirs: str -- 'x','y','z' or 'xy', 'yz' or 'xyz' or 'all'
    :param mesh: combine mesh hint to existing mesh
    :returns: (3,) list of mesh hints
    """
    if _has_transform(point):
        return None
    hint = [None, None, None]
    coord = point.GetCoord()
    for ny in GetMultiDirs(dirs):
        hint[ny] = [coord[ny],]
    if mesh is not None:
        return mesh_combine(hint, mesh)
    return hint

def mesh_hint_from_box(box: CSPrimitives.CSPrimBox, dirs: str, *, metal_edge_res: Optional[float]=None,
                       up_dir: bool=True, down_dir: bool=True,
                       mesh: 'Sequence[Optional[Lines]] | None'=None) -> 'MeshHint | None':
    """
    Get a grid hint for the edges of the given box with an an optional 2D metal
    edge resolution.

    :param dirs: str -- 'x','y','z' or 'xy', 'yz' or 'xyz' or 'all'
    :param metal_edge_res: float -- 2D flat edge resolution
    :param up_dir: bool -- Enable upper edge
    :param down_dir: bool -- Enable lower edge
    :param mesh: combine mesh hint to existing mesh
    :returns: (3,) list of mesh hints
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
    if mesh is not None:
        return mesh_combine(hint, mesh)
    return hint

def mesh_estimate_cfl_timestep(mesh: CSRectGrid) -> float:
    """
    Estimate the maximum CFL time step of the given mesh needed to ensure numerical stability,
    assuming propagation in pure vacuum.

    :returns: the maximum CFL time step, in seconds
    """
    invMinDiff = [None, None, None]
    for ny in range(3):
        invMinDiff[ny] = np.min(np.diff(mesh.GetLines(ny))) ** -2

    delta_t = mesh.GetDeltaUnit() / (C0 * np.sqrt(np.sum(invMinDiff)))

    return delta_t

