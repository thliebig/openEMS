# -*- coding: utf-8 -*-
#
# Copyright (C) 2026 Thorsten Liebig (Thorsten.Liebig@gmx.de)
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
"""
Calls as scripts write them. CI also type checks this file against the
stubs, so a type in a signature that is too narrow fails there:

    mypy --strict test_typing.py
"""

import os
import tempfile
import unittest

import numpy as np

from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.automesh import mesh_combine, mesh_estimate_cfl_timestep, mesh_hint_from_box
from openEMS.ports import LumpedPort, Port


def evaluate(port: Port, sim_path: str) -> float:
    freq = np.linspace(1e9, 3e9, 5)
    port.CalcPort(sim_path, freq)
    port.CalcPort(sim_path, [1e9, 2e9], ref_impedance=50)
    s11 = port.uf_ref / port.uf_inc
    s11_dB = 20*np.log10(np.abs(s11))
    power = port.P_acc / port.P_inc
    t, u = port.u_time, port.ut_tot
    assert len(t) == len(u) and len(power) == 2
    return float(np.min(s11_dB))


class Test_Typing(unittest.TestCase):
    def test_common_calls(self) -> None:
        FDTD = openEMS(NrTS=100, EndCriteria=1e-4)
        FDTD.SetGaussExcite(2e9, 1e9)
        FDTD.SetBoundaryCond(['MUR']*6)
        FDTD.SetBoundaryCond([0, 1, 2, 3, 'PML_8', 'PEC'])
        FDTD.SetBoundaryCond(('MUR', 'MUR', 'MUR', 'MUR', 'MUR', 'MUR'))

        CSX = ContinuousStructure()
        FDTD.SetCSX(CSX)
        mesh = CSX.GetGrid()
        mesh.SetDeltaUnit(1e-3)
        for direction in 'xyz':
            mesh.SetLines(direction, np.arange(-20, 21, 2))

        metal = CSX.AddMetal('metal')
        box = metal.AddBox([-10, -10, 2], np.array([10, 10, 2]), priority=10)
        FDTD.AddEdges2Grid('xy', properties=metal)
        FDTD.AddEdges2Grid(dirs='all', primitives=box, metal_edge_res=1.0)
        FDTD.AddEdges2Grid('xy', primitives=[box], properties=[metal])

        port = FDTD.AddLumpedPort(1, 50, [0, 0, -2], np.array([0, 0, 2]), 'z', excite=1,
                                  priority=5, edges2grid='xy')
        ports: 'list[Port]' = [port]
        ports.append(FDTD.AddLumpedPort(2, 50.0, (4, 0, -2), (4, 0, 2), 2))
        ports.append(FDTD.AddMSLPort(3, metal, [-20, -2, 2], [0, 2, 0], 'x', 'z', excite=-1,
                                     FeedShift=4, MeasPlaneShift=10, Feed_R=50))
        ports.append(FDTD.AddRectWaveGuidePort(4, [-20, -20, 10], [20, 20, 14], 'z',
                                               40e-3, 40e-3, 'TE10', excite=True))
        port.SetEnabled(False)
        port.SetEnabled(True)

        nf2ff = FDTD.CreateNF2FFBox()
        FDTD.CreateNF2FFBox('fd', frequency=2e9, directions=[1, 1, 1, 1, 1, 0])

        hint = mesh_hint_from_box(box, 'xy', metal_edge_res=1.0)
        assert hint is not None
        more = mesh_hint_from_box(box, 'z', mesh=hint)
        assert more is not None
        self.assertEqual(len(mesh_combine(hint, more)), 3)
        self.assertGreater(mesh_estimate_cfl_timestep(mesh), 0)

        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as sim_path:
            FDTD.Run(sim_path, cleanup=True, verbose=0, numThreads=1)
            os.chdir(cwd)
            evaluate(port, sim_path)
            assert isinstance(port, LumpedPort)
            theta = np.arange(0, 181, 45)
            result = nf2ff.CalcNF2FF(sim_path, 2e9, theta, [0, 90], center=[0, 0, 0])
            D_dBi = 10*np.log10(result.Dmax[0])
            pattern = result.E_norm[0][:, 0]
            self.assertEqual(len(pattern), len(theta))
            self.assertTrue(np.isfinite(D_dBi))


if __name__ == '__main__':
    unittest.main()
