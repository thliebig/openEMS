# -*- coding: utf-8 -*-
"""
openEMS, an electromagnetic field solver (FDTD). CSXCAD describes the geometry,
the materials and the mesh, see ``help(CSXCAD)``; openEMS adds the excitation,
the boundary conditions and the ports, runs the simulation and evaluates it.

A script, in this order::

    FDTD = openEMS(EndCriteria=1e-5)            # -50 dB
    FDTD.SetGaussExcite(f0, fc)                 # f0-fc to f0+fc
    FDTD.SetBoundaryCond(['PML_8']*6)           # default: a PEC box
    CSX = CSXCAD.ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)                     # drawing unit: mm
    metal = CSX.AddMetal('metal')               # CSXCAD: properties, primitives
    metal.AddBox(start, stop, priority=10)
    mesh.AddLine('x', lines)                    # y, z: before the ports
    port = FDTD.AddLumpedPort(1, 50, p1, p2, 'z', excite=1)
    FDTD.Run(sim_path)                          # changes into sim_path
    port.CalcPort(sim_path, freq)               # freq in Hz
    s11 = port.uf_ref/port.uf_inc

``openEMS.ports``: lumped, microstrip, stripline, coplanar, coaxial and
waveguide ports, created by the ``Add...Port`` methods. ``openEMS.nf2ff``: far
field, from ``CreateNF2FFBox``. ``openEMS.automesh``, ``openEMS.utilities``
(field dump reader), ``openEMS.sar_calculation.SAR_Calculation``.

Units: coordinates and lengths are in drawing units (``SetDeltaUnit``, default
metres), also port positions. Frequencies are in Hz, times in s, ``kappa`` in
S/m. In m, not in drawing units: the sizes of a waveguide port, and the phase
center and radius of ``CalcNF2FF``. Its angles are in degrees, those of the
result in radians.

What commonly goes wrong:

* Cells of at most a tenth of the shortest wavelength in the densest material,
  neighbouring cells differing by a factor of 1.5 at most. The smallest cell
  sets the timestep.
* A metal sheet needs a mesh line exactly in its plane, and ports need mesh
  lines at their position. Ignored primitives are reported as "unused".
* Where primitives overlap the higher `priority` wins: give metal a higher one
  than the substrate.
* Antennas need 'MUR', 'IMP' or 'PML_8' on all open sides, a PML at least a
  quarter wavelength from the structure.
* One run excites one port and gives one column of the S-matrix.
* Curve, microstrip, stripline, coplanar and coaxial ports look up mesh lines,
  so add them after the mesh.
"""
#
# Shortcut openEMS import
from __future__ import absolute_import

# try to import CSXCAD, e.g. make sure the (windows) dll path are set
import CSXCAD

# openEMS is built against an installed CSXCAD library. A self-contained
# CSXCAD (a wheel from PyPI) carries a library of its own, and the CSXCAD
# objects handed to openEMS would cross from one library to the other.
if getattr(CSXCAD, '_BUNDLED', False):
    raise ImportError(
        "CSXCAD %s is the self-contained package (e.g. from PyPI), but "
        "openEMS is built against an installed CSXCAD library. Install "
        "CSXCAD from source like openEMS, e.g. with update_openEMS.sh "
        "--python or 'CSXCAD_INSTALL_PATH=<prefix> pip install "
        "CSXCAD/python'." % CSXCAD.__version__)

try:
    from importlib.metadata import version
    __version__ = version("openEMS")
except ImportError:
    try:
        from openEMS.__fallback_version__ import __fallback_version__
        __version__ = __fallback_version__
    except ImportError:
        __version__ = "0.0.0"

from openEMS.openEMS import openEMS as openEMS   # exported, also for type checkers
