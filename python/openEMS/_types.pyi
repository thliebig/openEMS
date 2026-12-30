"""
Type names in the signatures of openEMS, for type checkers only.

The annotations in the .pyx files are documentation: Cython 3 keeps them
as text (annotation_typing is off), so nothing imports this module at run
time; a docstring spells out each type in its parameter description. In a
plain .py module, which Python 3.6 runs, quote these names
(``x: 'Vec3'``) and import them under ``if TYPE_CHECKING:``.
"""

from typing import Any, Literal, Sequence, TypeAlias

import numpy as np
import numpy.typing as npt

from CSXCAD._types import CoordSystemType as CoordSystemType
from CSXCAD._types import Direction as Direction
from CSXCAD._types import Lines as Lines
from CSXCAD._types import PathLike as PathLike
from CSXCAD._types import Vec3 as Vec3

# one boundary condition: 0 or 'PEC', 1 or 'PMC', 2 or 'MUR', 3 or 'PML_8'
# (a PML of 8 cells), 4 or 'IMP'; the value is checked at run time
BoundaryCond: TypeAlias = int | np.integer | str
# six of them: xmin, xmax, ymin, ymax, zmin, zmax
BoundaryConds: TypeAlias = Sequence[BoundaryCond] | npt.NDArray[np.integer]
# how the time signals of the probes are transformed, see DFT_time2freq
SignalType: TypeAlias = Literal['pulse', 'periodic']
# one frequency in Hz, or several
Frequencies: TypeAlias = float | Lines
# one angle in degrees, or several
Angles: TypeAlias = float | Lines
# an on/off switch per face of a box: xmin, xmax, ymin, ymax, zmin, zmax
FaceSwitches: TypeAlias = Sequence[bool | int] | npt.NDArray[np.bool_ | np.integer]
# mirroring per face of a box: 0 none, 1 PEC, 2 PMC
FaceMirror: TypeAlias = Sequence[int] | npt.NDArray[np.integer]
# mesh lines to add per direction, None for a direction without
MeshHint: TypeAlias = list[Any]
# a mode profile: three fparser expressions (or 0), one per component
ModeFunction: TypeAlias = list[Any]
FloatArray: TypeAlias = npt.NDArray[np.floating[Any]]
ComplexArray: TypeAlias = npt.NDArray[np.complexfloating[Any, Any]]
# the reference impedance of a port, per frequency or one for all
Impedance: TypeAlias = float | complex | npt.NDArray[np.floating | np.complexfloating]
