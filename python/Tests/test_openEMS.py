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

import os
import inspect
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import h5py
import numpy as np

from CSXCAD import ContinuousStructure
from CSXCAD.CSProperties import ABCtype, CSPropDebyeMaterial, CSPropLorentzMaterial
from openEMS import ports
from openEMS.openEMS import openEMS
from openEMS.physical_constants import C0, EPS0


def _make_csx_with_grid():
    csx = ContinuousStructure()
    grid = csx.GetGrid()
    grid.SetDeltaUnit(1e-3)
    grid.SetLines('x', np.linspace(-50, 50, 11))
    grid.SetLines('y', np.linspace(-50, 50, 11))
    grid.SetLines('z', np.linspace(-5, 5, 5))
    return csx


class Test_Constructor(unittest.TestCase):
    def test_default(self):
        fdtd = openEMS()
        self.assertIsNotNone(fdtd)

    def test_nrts(self):
        fdtd = openEMS(NrTS=1e4)
        self.assertIsNotNone(fdtd)

    def test_end_criteria(self):
        fdtd = openEMS(EndCriteria=1e-6)
        self.assertIsNotNone(fdtd)

    def test_max_time(self):
        fdtd = openEMS(MaxTime=1e-9)
        self.assertIsNotNone(fdtd)

    def test_oversampling(self):
        fdtd = openEMS(OverSampling=10)
        self.assertIsNotNone(fdtd)

    def test_coord_system_cartesian(self):
        fdtd = openEMS(CoordSystem=0)
        self.assertIsNotNone(fdtd)

    def test_coord_system_cylindrical(self):
        fdtd = openEMS(CoordSystem=1)
        self.assertIsNotNone(fdtd)

    def test_timestep_factor(self):
        fdtd = openEMS(TimeStepFactor=0.9)
        self.assertIsNotNone(fdtd)

    def test_timestep_method(self):
        fdtd = openEMS(TimeStepMethod=1)
        self.assertIsNotNone(fdtd)

    def test_cell_constant_material(self):
        fdtd = openEMS(CellConstantMaterial=1)
        self.assertIsNotNone(fdtd)

    def test_seamless_metal(self):
        fdtd = openEMS(SeamlessMetal=True)
        self.assertIsNotNone(fdtd)

    def test_multigrid(self):
        fdtd = openEMS(MultiGrid=[10.0])
        self.assertIsNotNone(fdtd)

    def test_unknown_kwarg_raises(self):
        with self.assertRaises(TypeError):
            openEMS(UnknownOption=42)

    def test_subclass_settings(self):
        """A subclass gets its settings, without passing them on to __init__()."""
        class Simulation(openEMS):
            def __init__(self, **kw):
                super().__init__()
        FDTD = Simulation(NrTS=1234, EndCriteria=1e-3)
        FDTD.SetGaussExcite(1e9, 1e9)
        FDTD.SetCSX(ContinuousStructure())
        with tempfile.TemporaryDirectory() as path:
            fn = os.path.join(path, 'setup.xml')
            self.assertTrue(FDTD.Write2XML(fn))
            with open(fn) as f:
                xml = f.read()
        self.assertIn('NumberOfTimesteps="1234"', xml)
        self.assertIn('endCriteria="0.001', xml)

    def test_positional_argument_raises(self):
        with self.assertRaises(TypeError):
            openEMS(1000)

    def test_multiple_kwargs(self):
        fdtd = openEMS(NrTS=5e4, EndCriteria=1e-5, TimeStepFactor=0.95)
        self.assertIsNotNone(fdtd)


class Test_CoordSystem(unittest.TestCase):
    def setUp(self):
        self.fdtd = openEMS()

    def test_cartesian(self):
        self.fdtd.SetCoordSystem(0)

    def test_cylindrical(self):
        self.fdtd.SetCoordSystem(1)

    def test_invalid_raises(self):
        with self.assertRaises(Exception):
            self.fdtd.SetCoordSystem(2)

    def test_negative_raises(self):
        with self.assertRaises(Exception):
            self.fdtd.SetCoordSystem(-1)


class Test_MultiGrid(unittest.TestCase):
    def setUp(self):
        self.fdtd = openEMS()

    def test_valid(self):
        self.fdtd.SetMultiGrid([10.0, 20.0])

    def test_empty_raises(self):
        with self.assertRaises(Exception):
            self.fdtd.SetMultiGrid([])

    def test_debye_in_pml(self):
        # the outer grid is built twice, as the inner one allows a longer timestep: the pole of 4 ps
        # is long enough only for the second one. The run ends with an error if the fields overflow
        fdtd = openEMS(NrTS=300, EndCriteria=0, CoordSystem=1, MultiGrid=[7.5])
        fdtd.SetGaussExcite(5e9, 5e9)
        fdtd.SetBoundaryCond(['PEC']*4 + ['PML_8']*2)
        csx = ContinuousStructure(CoordSystem=1)
        fdtd.SetCSX(csx)
        grid, alpha = csx.GetGrid(), np.linspace(0, 2*np.pi, 33)
        grid.SetDeltaUnit(1e-3)
        grid.SetLines('x', [4, 5, 6, 7, 8, 8.4, 8.8, 9.2, 9.6, 10, 10.4, 10.8])
        grid.SetLines('y', alpha)
        grid.SetLines('z', np.arange(21))
        for name, poles, a in (('one', [4e-12], [3, 9]), ('two', [4e-12, 50e-12], [12, 16])):
            mat = CSPropDebyeMaterial(csx.GetParameterSet(), order=len(poles), epsilon=4)
            mat.SetName(name)
            csx.AddProperty(mat)
            for o, tau in enumerate(poles):
                mat.SetDispersiveMaterialProperty(o, eps_delta=400, eps_relax=tau)
            mat.AddBox([8.4, alpha[a[0]], 3], [10, alpha[a[1]], 9])
        csx.AddExcitation('ex', 0, [0, 0, 1]).AddBox([9.2, alpha[6], 9], [9.2, alpha[6], 11])
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmp:
            fdtd.Run(os.path.join(tmp, 'sim'), verbose=0)
            os.chdir(cwd)     # Run() changed into the folder that is deleted here


class Test_BoundaryConditions(unittest.TestCase):
    def setUp(self):
        self.fdtd = openEMS()

    def test_int_all_pec(self):
        self.fdtd.SetBoundaryCond([0, 0, 0, 0, 0, 0])

    def test_int_mixed(self):
        self.fdtd.SetBoundaryCond([0, 1, 2, 3, np.int64(0), np.int32(1)])

    def test_string_pec(self):
        self.fdtd.SetBoundaryCond(['PEC', 'PEC', 'PEC', 'PEC', 'PEC', 'PEC'])

    def test_string_pmc(self):
        self.fdtd.SetBoundaryCond(['PMC', 'PMC', 'PMC', 'PMC', 'PMC', 'PMC'])

    def test_string_mur(self):
        self.fdtd.SetBoundaryCond(['MUR', 'MUR', 'MUR', 'MUR', 'MUR', 'MUR'])

    def test_string_pml(self):
        self.fdtd.SetBoundaryCond(['PML_8', 'PML_8', 'PML_8', 'PML_8', 'PML_8', 'PML_8'])

    def test_pml_custom_size(self):
        self.fdtd.SetBoundaryCond(['PML_16', 'PML_16', 'PML_8', 'PML_8', 'PEC', 'PEC'])

    def test_mixed_int_string(self):
        self.fdtd.SetBoundaryCond([0, 'PMC', 'MUR', 'PML_8', 'PEC', 1])

    def test_wrong_length_short_raises(self):
        with self.assertRaises(Exception):
            self.fdtd.SetBoundaryCond([0, 0, 0, 0, 0])

    def test_wrong_length_long_raises(self):
        with self.assertRaises(Exception):
            self.fdtd.SetBoundaryCond([0, 0, 0, 0, 0, 0, 0])

    def test_invalid_raises(self):
        for bc in ('UNKNOWN', 'PML', 'PML_x', 'PML_-8', 'mur', -1, 5, 2.0, None):
            with self.subTest(bc=bc), self.assertRaisesRegex(ValueError, "ymin.*'PML_8'"):
                self.fdtd.SetBoundaryCond(['PEC', 'PEC', bc, 'PEC', 'PEC', 'PEC'])

    def test_invalid_impedance_or_velocity_raises(self):
        for bc, other, name in (('IMP', 'MUR', 'IMP_Impedance'), ('MUR', 'IMP', 'MUR_PhaseVelocity')):
            for val, text in ((0, 'xmin'), (-50, 'xmin'), (float('nan'), 'xmin'), ([50]*5, '6'), ([None, 50] + [None]*4, 'xmax')):
                with self.subTest(name=name, val=val), self.assertRaisesRegex(ValueError, name + '.*' + text):
                    self.fdtd.SetBoundaryCond([bc, 'PEC', 'PEC', 'PEC', 'PEC', 'PEC'], **{name: val})
            with self.assertRaisesRegex(ValueError, name):
                self.fdtd.SetBoundaryCond([other]*6, **{name: 50})


class Test_ExcitationMaxFreq(unittest.TestCase):
    def test_fmax_is_kept(self):
        # the maximum frequency given with a signal is still there after the setup,
        # e.g. for a second run, and in the written file
        cwd = os.getcwd()
        for name, args, fmax in (('SetCustomExcite', ('sin(2*pi*1e9*t)', 1e9, 3e9), 3e9),
                                 ('SetDiracExcite', (2e9,), 2e9),
                                 ('SetStepExcite', (2e9,), 2e9)):
            with self.subTest(name), tempfile.TemporaryDirectory() as sim_path:
                FDTD = openEMS(NrTS=100)    # a custom signal is tabulated for all timesteps
                getattr(FDTD, name)(*args)
                CSX = ContinuousStructure()    # deleted with its openEMS
                for direction in 'xyz':
                    CSX.GetGrid().SetLines(direction, np.arange(0, 0.05, 0.005))
                FDTD.SetCSX(CSX)
                FDTD.Run(sim_path, setup_only=True, verbose=0)
                os.chdir(cwd)
                fn = os.path.join(sim_path, 'setup.xml')
                self.assertTrue(FDTD.Write2XML(fn))
                with open(fn) as f:
                    f_max = re.search(r'f_max="([^"]+)"', f.read()).group(1)
                self.assertEqual(float(f_max), fmax)


class Test_InvalidSettings(unittest.TestCase):
    def test_over_sampling_of_one_from_xml(self):
        # 1 was taken for no setting, so the default of 4 samples was used
        with tempfile.TemporaryDirectory() as path:
            fn = os.path.join(path, 'setup.xml')
            FDTD = openEMS(OverSampling=1)
            FDTD.SetGaussExcite(1e9, 0.5e9)
            CSX = ContinuousStructure()    # deleted with its openEMS
            for direction in 'xyz':
                CSX.GetGrid().SetLines(direction, np.arange(0, 0.05, 0.005))
            FDTD.SetCSX(CSX)
            self.assertTrue(FDTD.Write2XML(fn))
            FDTD = openEMS()
            self.assertTrue(FDTD.ReadFromXML(fn))
            self.assertIn('OverSampling=1', repr(FDTD))

    def test_over_sampling_of_a_box_below_one(self):
        # a model can say so, it divided by zero in the setup
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as sim_path:
            FDTD = openEMS(NrTS=10)
            FDTD.SetGaussExcite(1e9, 0.5e9)
            CSX = ContinuousStructure()
            for direction in 'xyz':
                CSX.GetGrid().SetLines(direction, np.arange(0, 0.05, 0.005))
            FDTD.SetCSX(CSX)
            CSX.AddProbe('u', 0, over_sampling=0).AddBox([0.01, 0.01, 0.01], [0.01, 0.01, 0.02])
            CSX.AddDump('et', over_sampling=0).AddBox([0, 0, 0.02], [0.04, 0.04, 0.02])
            try:
                FDTD.Run(sim_path, setup_only=True, verbose=0)
            finally:
                os.chdir(cwd)

    def test_solver_settings(self):
        # these were ignored, or ended the interpreter in Run()
        fdtd = openEMS()
        for setter, value in (('SetOverSampling', 0), ('SetSinusExcite', 0), ('SetTimeStepFactor', 2),
                              ('SetTimeStepFactor', 0), ('SetTimeStepMethod', 7), ('SetEndCriteria', -40),
                              ('SetMaxTime', -1e-9), ('SetTimeStep', -1e-12)):
            with self.subTest(setter, value=value), self.assertRaisesRegex(ValueError, setter):
                getattr(fdtd, setter)(value)
        self.assertEqual(repr(fdtd), 'openEMS()')

    def test_far_field(self):
        fdtd = openEMS()
        fdtd.SetCSX(_make_csx_with_grid())
        for name, value in (('over_sampling', 0), ('mirror', [0, 0, 0, 0, 3, 0])):
            with self.subTest(name), self.assertRaisesRegex(ValueError, name):
                fdtd.CreateNF2FFBox(start=[0, 0, 0], stop=[1, 1, 1], **{name: value})
        box = fdtd.CreateNF2FFBox(start=[0, 0, 0], stop=[1, 1, 1])
        with self.assertRaisesRegex(ValueError, 'center'):
            box.CalcNF2FF('.', 1e9, 0, 0, center=[0, 0])


class Test_Repr(unittest.TestCase):
    def test_settings_are_those_in_use(self):
        self.assertEqual(repr(openEMS()), 'openEMS()')
        FDTD = openEMS(NrTS=100, TimeStepFactor=0.5)
        FDTD.SetBoundaryCond(['IMP', 'PMC', 'MUR', 'PML_8', 'PML_12', 'IMP'], IMP_Impedance=[None]*5 + [500.5], MUR_PhaseVelocity=4e8)
        FDTD.SetSinusExcite(1e9)
        FDTD.SetCSX(ContinuousStructure())
        text = ("openEMS(NrTS=100, TimeStepFactor=0.5, BC=['IMP', 'PMC', 'MUR', 'PML_8', 'PML_12', 'IMP'], "
                "IMP_Impedance=[None, None, None, None, None, 500.5], "
                "MUR_PhaseVelocity=[None, None, 4e+08, None, None, None], excite=Sine(f0=1e+09))")
        self.assertEqual(repr(FDTD), text)
        # a file sets them without a call from here
        with tempfile.TemporaryDirectory() as tmp:
            fn = os.path.join(tmp, 'setup.xml')
            FDTD.Write2XML(fn)
            read = openEMS()
            read.ReadFromXML(fn)
        self.assertEqual(repr(read), text)


class Test_LibraryArguments(unittest.TestCase):
    def test_false_option_does_not_hide_the_following_ones(self):
        # an option that is switched off must not end the option list: what
        # follows it, here an invalid option, still has to be looked at
        with self.assertRaisesRegex(RuntimeError, 'not-an-option'):
            openEMS()._SetLibraryArguments({'debug_PEC': False, 'not_an_option': True})

    def test_no_abbreviated_option(self):
        # the documented names are complete, and a part of one is a typo, not the option
        names = [n for n, p in inspect.signature(openEMS.Run).parameters.items() if p.kind == p.KEYWORD_ONLY]
        self.assertIn('verbose', names)
        for name in names:
            openEMS()._SetLibraryArguments({name: {'engine': 'fastest', 'verbose': 0}.get(name, 1)})
        with self.assertRaisesRegex(RuntimeError, 'verbos'):
            openEMS()._SetLibraryArguments({'verbos': 1})

    def test_unknown_engine(self):
        # a typo must not silently run the default engine
        with self.assertRaisesRegex(RuntimeError, "'cuda'.*engine"):
            openEMS()._SetLibraryArguments({'engine': 'cuda'})


class Test_Excitation(unittest.TestCase):
    def setUp(self):
        self.fdtd = openEMS()

    def test_gauss(self):
        self.fdtd.SetGaussExcite(f0=1e9, fc=500e6)

    def test_gauss_zero_center(self):
        self.fdtd.SetGaussExcite(f0=0, fc=10e9)

    def test_sinus(self):
        self.fdtd.SetSinusExcite(2.4e9)

    def test_dirac(self):
        self.fdtd.SetDiracExcite(10e9)

    def test_step(self):
        self.fdtd.SetStepExcite(10e9)

    def test_custom(self):
        self.fdtd.SetCustomExcite('sin(2*pi*1e9*t)', f0=1e9, fmax=2e9)


class Test_SetCSX(unittest.TestCase):
    def setUp(self):
        self.fdtd = openEMS()
        self.csx  = ContinuousStructure()

    def test_set_and_get(self):
        self.fdtd.SetCSX(self.csx)
        self.assertIs(self.fdtd.GetCSX(), self.csx)

    def test_get_without_set_returns_none(self):
        self.assertIsNone(self.fdtd.GetCSX())

    def test_lumped_port_without_csx_raises(self):
        with self.assertRaises(Exception):
            self.fdtd.AddLumpedPort(1, 50, [0, 0, -1], [0, 0, 1], 'z', excite=1)

    def test_rect_wg_port_without_csx_raises(self):
        with self.assertRaises(Exception):
            self.fdtd.AddRectWaveGuidePort(1, [0, 0, 0], [0, 0, 10], 'z', 20e-3, 10e-3, 'TE10', excite=0)

    def test_msl_port_without_csx_raises(self):
        with self.assertRaises(Exception):
            metal = ContinuousStructure().AddMetal('metal')
            self.fdtd.AddMSLPort(1, metal, [0, 0, 0], [100, 0, 10], 'x', 'z', excite=0)

    def test_nf2ff_without_csx_raises(self):
        with self.assertRaises(Exception):
            self.fdtd.CreateNF2FFBox()


class Test_AbsorbingSheet(unittest.TestCase):
    """A local absorbing sheet reads the fields in front of it: these lines must exist, else it is skipped."""

    def _is_used(self, line, positive, abc_type):
        """ Does openEMS use a sheet on this z line of a mesh with the z lines 0 to 5? If not, it has to say so. """
        fdtd = openEMS(NrTS=100)
        fdtd.SetGaussExcite(10e6, 9e6)
        fdtd.SetBoundaryCond(['PEC']*6)
        csx = ContinuousStructure()
        fdtd.SetCSX(csx)
        for n in range(3):
            csx.GetGrid().SetLines(n, np.arange([7, 8, 6][n]))
        csx.AddExcitation('src', exc_type=0, exc_val=[1, 0, 0]).AddBox([1, 1, 3], [4, 4, 3])
        sheet = csx.AddAbsorbingBC('sheet', NormalSignPositive=positive, AbsorbingBoundaryType=abc_type,
                                   PhaseVelocity=C0).AddBox([0, 0, line], [5, 5, line])
        cwd, stderr = os.getcwd(), os.dup(2)   # Run() changes into the simulation path
        with tempfile.TemporaryDirectory() as path, tempfile.TemporaryFile() as log:
            os.dup2(log.fileno(), 2)
            try:
                self.assertEqual(fdtd.Run(path, setup_only=True, verbose=0), 0)
            finally:
                os.dup2(stderr, 2)
                os.close(stderr)
                os.chdir(cwd)
            log.seek(0)
            self.assertEqual(b'faces the outside' in log.read(), not sheet.GetPrimitiveUsed())
        return sheet.GetPrimitiveUsed()

    def test_echo_on_a_graded_mesh(self):
        """ A wave in a channel between two sheets, with a larger cell in front of each. Its field differs
            from that in a long channel by their echo. """
        fields = []
        cwd = os.getcwd()   # Run() changes into the simulation path
        graded = np.r_[-32, -31, np.arange(-29, 30), 31, 32]
        for y, abc_type in ((np.arange(-200, 201), None), (graded, ABCtype.MUR_1ST), (graded, ABCtype.MUR_1ST_SA)):
            fdtd = openEMS(NrTS=600, EndCriteria=0, TimeStep=1.8e-12)
            fdtd.SetGaussExcite(5e9, 4e9)
            fdtd.SetBoundaryCond(['PMC', 'PMC', 'PEC', 'PEC', 'PEC', 'PEC'])
            csx = ContinuousStructure()
            fdtd.SetCSX(csx)
            csx.GetGrid().SetDeltaUnit(1e-3)
            for n, lines in enumerate((np.arange(3), y, np.arange(3))):
                csx.GetGrid().SetLines(n, lines)
            csx.AddExcitation('src', exc_type=0, exc_val=[0, 0, 1]).AddBox([0, 0, 0], [2, 0, 2])
            csx.AddProbe('et', p_type=2).AddPoint([1, 2, 1])
            for line, positive in ((-31, True), (31, False)) if abc_type is not None else ():
                sheet = csx.AddAbsorbingBC('sheet', NormalSignPositive=positive, PhaseVelocity=C0,
                                           AbsorbingBoundaryType=abc_type)
                sheet.AddBox([0, line, 0], [2, line, 2])
            with tempfile.TemporaryDirectory() as path:
                try:
                    fdtd.Run(path, verbose=0)
                    fields.append(np.loadtxt('et', comments='%', usecols=3))
                finally:
                    os.chdir(cwd)
        for name, field in zip(('MUR_1ST', 'MUR_1ST_SA'), fields[1:]):
            with self.subTest(name):
                np.testing.assert_allclose(field, fields[0], rtol=0, atol=0.02*abs(fields[0]).max())

    def test_sheet_at_the_edge(self):
        mur, super_abs = ABCtype.MUR_1ST, ABCtype.MUR_1ST_SA
        for positive, abc_type, lines in ((False, mur, [1, 2, 3, 4, 5]), (False, super_abs, [2, 3, 4, 5]),
                                          (True, mur, [0, 1, 2, 3, 4]), (True, super_abs, [0, 1, 2, 3, 4])):
            used = [line for line in range(6) if self._is_used(line, positive, abc_type)]
            self.assertEqual(used, lines, f'normal positive: {positive}, type: {abc_type}')


class Test_CreateNF2FFBox(unittest.TestCase):
    """The recording directions are derived from the boundary conditions, but
    must be overridable: an antenna whose feed crosses one face needs that
    face left out of the Huygens surface (see Tutorials/Conical_Horn_Antenna).
    """

    def setUp(self):
        self.fdtd = openEMS()
        self.fdtd.SetCSX(_make_csx_with_grid())
        self.start = [-40, -40, -4]
        self.stop  = [ 40,  40,  4]

    def test_explicit_directions_override_the_derived_ones(self):
        self.fdtd.SetBoundaryCond(['PML_8']*6)
        nf2ff = self.fdtd.CreateNF2FFBox('nf2ff', self.start, self.stop,
                                         directions=[1, 1, 1, 1, 0, 1])
        self.assertEqual(list(nf2ff.directions), [1, 1, 1, 1, 0, 1])

    def test_directions_still_derived_from_boundary_conditions(self):
        # a PEC boundary disables its direction and mirrors instead
        self.fdtd.SetBoundaryCond(['PML_8', 'PML_8', 'PML_8', 'PML_8', 'PEC', 'PML_8'])
        nf2ff = self.fdtd.CreateNF2FFBox('nf2ff', self.start, self.stop)
        self.assertEqual(list(nf2ff.directions), [True]*4 + [False, True])
        self.assertEqual(list(nf2ff.mirror), [0, 0, 0, 0, 1, 0])

    def test_default_box_keeps_off_an_absorbing_boundary(self):
        # on a MUR or IMP boundary itself the fields are not recorded in full
        x = self.fdtd.GetCSX().GetGrid().GetLines('x')
        for bc in ('MUR', 'IMP'):
            self.fdtd.SetBoundaryCond([bc, bc, 'PEC', 'PEC', 'PEC', 'PEC'])
            nf2ff = self.fdtd.CreateNF2FFBox('nf2ff_' + bc)
            with self.subTest(bc=bc):
                self.assertEqual([nf2ff.start[0], nf2ff.stop[0]], [x[2], x[-3]])


class Test_LumpedRLC(unittest.TestCase):
    """Series elements and parallel ones with an L.
    They have no PML version: one that touches the PML is skipped."""

    def _is_skipped(self, fdtd):
        """ Set openEMS up without a run: does it say that it skips the element 'rlc'? """
        cwd, stderr = os.getcwd(), os.dup(2)   # Run() changes into the simulation path
        with tempfile.TemporaryDirectory() as path, tempfile.TemporaryFile() as log:
            os.dup2(log.fileno(), 2)
            try:
                self.assertEqual(fdtd.Run(path, setup_only=True, verbose=0), 0)
            finally:
                os.dup2(stderr, 2)
                os.close(stderr)
                os.chdir(cwd)
            log.seek(0)
            return re.search(rb'touches the PML.* ID: \d+ @ Property: rlc', log.read()) is not None

    def _is_used(self, n, line, bc):
        """ Does openEMS use an element along x that starts at this line of axis n, 2 cells long and 1 cell wide?
            If not, it has to say so. bc: the lower and upper boundary """
        fdtd = openEMS(NrTS=100)
        fdtd.SetGaussExcite(1e9, 1e9)
        fdtd.SetBoundaryCond(bc*3)
        csx = ContinuousStructure()
        fdtd.SetCSX(csx)
        csx.GetGrid().SetDeltaUnit(1e-3)
        for a in range(3):
            csx.GetGrid().SetLines(a, np.arange(17))
        csx.AddExcitation('src', exc_type=0, exc_val=[0, 0, 1]).AddBox([8, 8, 8], [8, 8, 9])
        start = np.array([8, 7, 7])
        start[n] = line
        element = csx.AddLumpedElement('rlc', ny='x', R=50, L=1e-9).AddBox(start, start + [2, 1, 1])
        self.assertEqual(self._is_skipped(fdtd), not element.GetPrimitiveUsed())
        return element.GetPrimitiveUsed()

    def test_element_at_the_pml(self):
        # PML_4: the lines 0 to 4 or 12 to 16; two PML_8 do not fit into the mesh and are dropped
        for bc, lines in ((['PML_4', 'MUR'], range(5, 15)), (['PEC', 'PML_4'], range(0, 11)),
                          (['PML_8', 'PML_8'], range(0, 15))):
            for n in range(3):
                used = [line for line in range(15) if self._is_used(n, line, bc)]
                self.assertEqual(used, list(lines), f'axis {n}, {bc}')

    def test_element_at_the_pml_of_the_inner_grid(self):
        # a cylindrical multi-grid: its inner grid, here up to r=10, has PML extensions of its own
        for line, skipped in ((4, True), (5, False), (11, False), (12, True)):
            fdtd = openEMS(NrTS=100, CoordSystem=1, MultiGrid=[10])
            fdtd.SetGaussExcite(1e9, 1e9)
            fdtd.SetBoundaryCond(['PEC', 'MUR', 'PEC', 'PEC', 'PML_4', 'PML_4'])
            csx = ContinuousStructure(CoordSystem=1)
            fdtd.SetCSX(csx)
            csx.GetGrid().SetDeltaUnit(1e-3)
            csx.GetGrid().SetLines('r', np.arange(4, 21))
            csx.GetGrid().SetLines('a', np.linspace(-np.pi, np.pi, 33))
            csx.GetGrid().SetLines('z', np.arange(17))
            csx.AddExcitation('src', exc_type=0, exc_val=[0, 0, 1]).AddBox([7, 0, 8], [7, 0, 9])
            csx.AddLumpedElement('rlc', ny='z', R=50, L=1e-9).AddBox([6, 0, line], [6, 0, line+1])
            self.assertEqual(self._is_skipped(fdtd), skipped, f'z line {line}')

    def test_series_element_in_small_cells(self):
        """ In cells of 50 um (timestep 0.1 ps) the voltage and the current of lumped elements
        fit their circuits """
        elements = (dict(R=.5, L=4e-10, C=1e-9), dict(C=3e-9), dict(R=.1, L=1e-13, C=2e-14),
                    dict(R=200, C=1e-12), dict(L=3e-5), dict(L=4e-10, LEtype=0), dict(R=0))
        for engine in ('cpu', 'gpu-reference'):
            fdtd = openEMS(NrTS=10000, EndCriteria=0)
            fdtd.SetGaussExcite(6e9, 6e9)
            fdtd.SetOverSampling(1000)   # every timestep
            fdtd.SetBoundaryCond(['PEC']*6)
            csx = ContinuousStructure()
            fdtd.SetCSX(csx)
            csx.GetGrid().SetDeltaUnit(5e-5)
            for axis, n_lines in zip('xyz', (4, 3, len(elements) + 1)):
                csx.GetGrid().SetLines(axis, np.arange(n_lines))
            source = [1, 1, 0], [1, 1, len(elements)]
            csx.AddExcitation('src', 0, [0, 0, 1]).AddBox(*source)
            csx.AddLumpedElement('parallel', ny='z', caps=False, L=2e-10).AddBox(*source)
            for k, values in enumerate(elements):   # each in a closed box of its own, beside the source
                csx.AddMetal('floor').AddBox([0, 0, k], [3, 2, k])
                csx.AddLumpedElement(f'rlc{k}', ny='z', caps=False, **{'LEtype': 1, **values}
                                     ).AddBox([2, 1, k], [2, 1, k+1])
                csx.AddProbe(f'u{k}', 0).AddBox([2, 1, k], [2, 1, k+1])
                csx.AddProbe(f'i{k}', 1, norm_dir=2).AddBox([1.6, .6, k+.5], [2.4, 1.4, k+.5])
            cwd = os.getcwd()
            with tempfile.TemporaryDirectory() as path:
                try:
                    fdtd.Run(path, verbose=0, engine=engine, numThreads=1)
                    signals = [[np.loadtxt(f'{p}{k}', comments='%').T for p in 'ui']
                               for k in range(len(elements))]
                finally:
                    os.chdir(cwd)
            for values, ((t, u), (_, i)) in zip(elements, signals):
                if values == dict(R=0):   # a short
                    self.assertLess(np.abs(u).max(), 1e-6*np.abs(signals[0][0][1]).max(), engine)
                    continue
                def integral(x):
                    return np.cumsum(x)*t[1]
                q = integral(i) - EPS0*5e-5*u   # without the charge of the cell itself
                # u = L*q" + R*q' + q/C, integrated twice
                left = (values.get('L', 0)*q + values.get('R', 0)*integral(q)
                        + integral(integral(q))/values.get('C', np.inf))
                right = integral(integral(u))
                error = np.abs(left - right).max()/np.abs(right).max()
                self.assertLess(error, .02, f'{engine}, {values}')


class Test_AddLumpedPort(unittest.TestCase):
    def setUp(self):
        self.fdtd = openEMS()
        self.csx  = _make_csx_with_grid()
        self.fdtd.SetCSX(self.csx)

    def test_passive_port(self):
        port = self.fdtd.AddLumpedPort(1, 50, [0, 0, -1], [0, 0, 1], 'z', excite=0)
        self.assertIsNotNone(port)

    def test_active_port(self):
        port = self.fdtd.AddLumpedPort(1, 50, [0, 0, -1], [0, 0, 1], 'z', excite=1)
        self.assertIsNotNone(port)

    def test_short_port_r_zero(self):
        port = self.fdtd.AddLumpedPort(2, 0, [-5, 0, -1], [-5, 0, 1], 'z', excite=0)
        self.assertIsNotNone(port)

    def test_edges2grid(self):
        n_lines_before = self.csx.GetGrid().GetQtyLines('z')
        self.fdtd.AddLumpedPort(1, 50, [0, 0, -2], [0, 0, 2], 'z', excite=0, edges2grid='z')
        n_lines_after = self.csx.GetGrid().GetQtyLines('z')
        self.assertGreaterEqual(n_lines_after, n_lines_before)


class Test_AddEdges2Grid(unittest.TestCase):
    def test_unknown_directions(self):
        fdtd = openEMS()
        fdtd.SetCSX(_make_csx_with_grid())
        for call in (lambda: fdtd.AddEdges2Grid('XY'),
                     lambda: fdtd.AddLumpedPort(1, 50, [0, 0, 0], [0, 0, 1], 'z', edges2grid='XY')):
            with self.assertRaisesRegex(ValueError, "directions must be .*got 'XY'"):
                call()

    def test_tuples(self):
        fdtd = openEMS()
        csx = ContinuousStructure()
        fdtd.SetCSX(csx)
        metal = csx.AddMetal('m')
        box = metal.AddBox([1, 0, 0], [2, 0, 0])
        for name, value in (('primitives', (box,)), ('properties', (metal,))):
            with self.subTest(name):
                csx.GetGrid().ClearLines('x')
                fdtd.AddEdges2Grid('x', **{name: value})
                self.assertEqual(csx.GetGrid().GetLines('x').tolist(), [1, 2])


class Test_AddPort_Arguments(unittest.TestCase):
    """Each Add...Port() names the keyword arguments of its port and passes them on."""

    PORTS = {'AddLumpedPort': 'LumpedPort', 'AddCurvePort': 'CurvePort',
             'AddWaveGuidePort': 'WaveguidePort', 'AddRectWaveGuidePort': 'RectWGPort',
             'AddCircWaveGuidePort': 'CircWGPort', 'AddCoaxialPort': 'CoaxialPort',
             'AddMSLPort': 'MSLPort', 'AddStripLinePort': 'StripLinePort', 'AddCPWPort': 'CPWPort'}

    def test_forwarded(self):
        fdtd = openEMS()
        fdtd.SetCSX(_make_csx_with_grid())
        for method, cls in self.PORTS.items():
            with self.subTest(method=method):
                params = inspect.signature(getattr(fdtd, method)).parameters.values()
                required = [None for p in params if p.default is p.empty and p.kind != p.KEYWORD_ONLY]
                named = {p.name: object() for p in params
                         if p.kind == p.KEYWORD_ONLY and p.name != 'edges2grid'}
                port_params = inspect.signature(getattr(ports, cls)).parameters.values()
                missing = {p.name for p in port_params if p.kind == p.KEYWORD_ONLY} - set(named)
                self.assertEqual(missing - {'U_filenames', 'I_filenames'}, set())
                with mock.patch.object(ports, cls) as port:
                    getattr(fdtd, method)(*required, **named)
                for name, value in named.items():
                    self.assertIs(port.call_args[1][name], value, name)

    def test_misspelled_raises(self):
        fdtd = openEMS()
        fdtd.SetCSX(_make_csx_with_grid())
        with self.assertRaises(TypeError):
            fdtd.AddLumpedPort(1, 50, [0, 0, -1], [0, 0, 1], 'z', priorty=5)


class Test_ImpedanceBoundary(unittest.TestCase):
    """ The 'IMP' boundary takes its material and metal from the model as the mesh next to it does. All in mm. """

    def _run(self, BC, lines, build, CoordSystem=0, dT=0, Z=None, **kw):
        """ Run the model that build(csx) fills, returns the probe values by name. Fields that overflow raise. """
        fdtd = openEMS(EndCriteria=0, CoordSystem=CoordSystem, **kw)
        if dT:
            fdtd.SetTimeStep(dT)
        fdtd.SetGaussExcite(10e9, 5e9)
        fdtd.SetBoundaryCond(BC, IMP_Impedance=Z)
        csx = ContinuousStructure(CoordSystem=CoordSystem)
        fdtd.SetCSX(csx)
        csx.GetGrid().SetDeltaUnit(1e-3)
        for n in range(3):
            csx.GetGrid().SetLines(n, lines[n])
        build(csx)
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as sim_path:
            try:
                fdtd.Run(sim_path, verbose=0)
                return {prop.GetName(): np.loadtxt(prop.GetName(), comments='%')[:, 1]
                        for prop in csx.GetAllProperties() if prop.GetTypeString() == 'ProbeBox'}
            finally:
                os.chdir(cwd)

    def test_does_not_grow(self):
        def model(eps, block, source, exc_val=(1, 1, 1), gap=None):
            def build(csx):
                csx.AddMaterial('block', epsilon=eps).AddBox(*block)
                if gap:
                    csx.AddMaterial('gap', epsilon=1).AddBox(*gap, priority=1)
                csx.AddExcitation('exc', exc_type=0, exc_val=exc_val).AddBox(source, np.add(source, [0, 0, 2]))
            return build
        n = np.arange(25.)
        with self.subTest('dielectric that also runs into a PML'):
            self._run(['PML_8', 'PEC', 'PEC', 'PEC', 'PEC', 'IMP'], [n]*3, model(4, ([0, 6, 0], [24, 18, 24]), [12, 12, 11]), NrTS=2500)
        with self.subTest('air gap of one cell in a dielectric'):
            self._run(['PEC', 'IMP', 'PEC', 'PEC', 'PEC', 'PEC'], [2*n[:13], np.concatenate((n[:6], [5.9, 6.1], n[7:13])), 2*n[:13]],
                      model(12, ([0, 0, 0], [24, 12, 24]), [12, 9, 12], gap=([0, 5.9, 0], [24, 6.1, 24])), NrTS=2000)
        with self.subTest('wedge from r=0'):
            self._run(['PEC', 'PEC', 'IMP', 'IMP', 'PEC', 'PEC'], [np.arange(41.), np.arange(-10, 11)*0.04, n[:13]],
                      model(2, ([0, -1, 0], [40, 1, 5]), [20, 0, 5], (0, 0, 1)), NrTS=2000, CoordSystem=1)
        with self.subTest('beside a Mur boundary'):
            self._run(['MUR', 'PEC', 'IMP', 'PEC', 'PEC', 'PEC'], [n[:13]]*3, model(1, ([0]*3, [1]*3), [6, 6, 5]), NrTS=6000, TimeStepFactor=0.5)
        with self.subTest('multi-grid'):
            # nearly without loss, so that nothing hides what the walls of the two grids do to each other
            self._run(['PEC']*4 + ['IMP']*2, [n[3:21], np.arange(-10, 11)*np.pi/10, np.concatenate(([0], n[8:15], [22]))],
                      model(1, ([0]*3, [1]*3), [15, 0, 9]), NrTS=15000, CoordSystem=1, MultiGrid=[12], Z=1e12)

    def test_does_not_grow_along_a_pml(self):
        # slower than the cases above: the wall has to be the same resistor inside of the PML
        def build(csx):
            csx.AddExcitation('exc', exc_type=0, exc_val=[1, 1, 1]).AddBox([11, 10, 1], [11, 11, 2])
            csx.AddProbe('u', p_type=0).AddBox([11, 16, 0], [11, 16, 2])
        u = np.abs(self._run(['PML_8', 'PML_8', 'PEC', 'PEC', 'PEC', 'IMP'], [np.arange(n + 1.) for n in (22, 30, 2)], build, NrTS=30000)['u'])
        self.assertGreater(u.max(), 0)
        self.assertLess(u[-len(u)//10:].max(), 1e-2*u.max())

    def test_absorbs_a_plane_wave(self):
        # between a short and the boundary, everything has left after a few passes
        def channel(csx, source=20, metal=False, **material):
            csx.AddMaterial('fill', **material).AddBox([0, 0, 0], [4, 4, 60], priority=1)
            if metal:
                csx.AddMetal('covered').AddBox([0, 0, 50], [4, 4, 60])
            csx.AddExcitation('exc', exc_type=0, exc_val=[1, 0, 0]).AddBox([0, 0, source], [4, 4, source])
            csx.AddProbe('u', p_type=0).AddBox([0, 2, 40], [4, 2, 40])
        def wedge(csx):
            csx.AddMaterial('fill', epsilon=4).AddBox([100, 0, 0], [104, 0.4, 4])
            csx.AddExcitation('exc', exc_type=0, exc_val=[0, 0, 1]).AddBox([100, 0.1, 0], [104, 0.1, 4])
            csx.AddProbe('u', p_type=0).AddBox([102, 0.3, 0], [102, 0.3, 4])
        z = [np.arange(5.), np.arange(5.), np.arange(61.)]
        BC = ['PEC', 'PEC', 'PMC', 'PMC', 'PEC', 'IMP']
        for name, args in (('metal below a material of higher priority', (BC, z, lambda csx: channel(csx, metal=True))),
                           ('source on the wall', (BC, z, lambda csx: channel(csx, source=60))),
                           ('anisotropic', (BC, z, lambda csx: channel(csx, mue=[1, 4, 1]))),
                           ('wedge', (['PMC', 'PMC', 'PEC', 'IMP', 'PEC', 'PEC'], [np.arange(100, 105.), np.arange(41)*0.01, np.arange(5.)], wedge, 1))):
            with self.subTest(name):
                u = np.abs(self._run(*args, NrTS=1200)['u'])
                self.assertGreater(u.max(), 0)
                self.assertLess(u[-len(u)//8:].max(), 5e-3*u.max())

    def test_material_ends_on_the_wall(self):
        # what is drawn outside of the mesh does not matter
        def build(csx, end):
            csx.AddMaterial('fill', epsilon=4).AddBox([0, 0, 0], [4, 4, end])
            csx.AddExcitation('exc', exc_type=0, exc_val=[1, 0, 0]).AddBox([0, 0, 20], [4, 4, 20])
            csx.AddProbe('u', p_type=0).AddBox([0, 2, 40], [4, 2, 40])
        for cell_constant in (False, True):
            at_wall, beyond = [self._run(['PEC', 'PEC', 'PMC', 'PMC', 'PEC', 'IMP'], [np.arange(5.), np.arange(5.), np.arange(61.)],
                                         lambda csx: build(csx, end), NrTS=600, CellConstantMaterial=cell_constant)['u'] for end in (60, 65)]
            with self.subTest(CellConstantMaterial=cell_constant):
                self.assertGreater(np.abs(beyond).max(), 0)
                np.testing.assert_allclose(at_wall, beyond, atol=1e-5*np.abs(beyond).max())

    def test_metal_on_the_wall(self):
        # no voltage along it, whatever kind of metal it is
        def build(csx):
            csx.AddMetal('box').AddBox([1, 2, 0], [3, 2, 4])
            csx.AddMetal('wire').AddCurve([[1, 3], [6, 6], [0, 0]])
            csx.AddMetal('seamless', seamless=True).AddBox([1, 10.3, 0], [3, 10.3, 4])   # between two lines
            csx.AddConductingSheet('sheet', conductivity=56e6, thickness=18e-6).AddBox([1, 13, 0], [3, 15, 0])
            csx.AddConductingSheet('rough', conductivity=56e6, thickness=18e-6, roughness=1e-6).AddBox([1, 18, 0], [3, 20, 0])
            csx.AddExcitation('exc', exc_type=0, exc_val=[1, 0, 0]).AddBox([0, 0, 8], [4, 26, 8])
            for name, y in (('box', 2), ('wire', 6), ('seamless', 10), ('sheet', 14), ('rough', 19), ('none', 24)):
                csx.AddProbe('u_' + name, p_type=0).AddBox([1, y, 0], [3, y, 0])
        u = self._run(['PEC', 'PEC', 'PMC', 'PMC', 'IMP', 'PEC'], [np.arange(5.), np.arange(27.), np.arange(17.)], build, NrTS=300)
        peak = {name: np.abs(val).max() for name, val in u.items()}
        self.assertGreater(peak['u_none'], 0)
        for name in ('box', 'wire', 'seamless'):
            self.assertLess(peak['u_' + name], 1e-6*peak['u_none'], name)
        for name in ('sheet', 'rough'):   # copper of 1 mOhm per square
            self.assertLess(peak['u_' + name], 1e-5*peak['u_none'], name)

    def test_film_on_the_wall(self):
        # a film is in parallel to the wall: 377 Ohm per square leave 2/3 of the voltage of a wave. So does a better one on
        # 4 of the 7 cells between the magnetic walls, as these are far smaller than the wavelength
        def build(csx, film):
            if film:
                csx.AddConductingSheet('film', conductivity=7/4/376.73/1e-6, thickness=1e-6).AddBox([0, 0.2, 0], [0.4, 0.6, 0])
            csx.AddExcitation('exc', exc_type=0, exc_val=[1, 0, 0]).AddBox([0, 0, 1], [0.4, 0.8, 1])
            csx.AddProbe('u', p_type=0).AddBox([0, 0.4, 0], [0.4, 0.4, 0])
        lines = [np.arange(5)*0.1, np.arange(9)*0.1, np.arange(21)*0.1]
        free, film = [self._run(['PEC', 'PEC', 'PMC', 'PMC', 'IMP', 'IMP'], lines, lambda csx: build(csx, film), NrTS=3000)['u']
                      for film in (False, True)]
        self.assertGreater(np.abs(free).max(), 0)
        np.testing.assert_allclose(film, 2/3*free, atol=2e-2*np.abs(free).max())

    def test_film_on_the_wall_of_a_closed_cylinder(self):
        # nothing depends on the angle here, also not where the alpha mesh starts and ends
        def build(csx):
            csx.AddConductingSheet('film', conductivity=1/50/1e-6, thickness=1e-6).AddBox([5, 0, 0], [10, 2*np.pi, 0])
            csx.AddExcitation('exc', exc_type=0, exc_val=[1, 0, 0]).AddBox([5, 0, 5], [10, 2*np.pi, 5])
            for name, a in (('seam', 0), ('beside', np.pi/8), ('opposite', np.pi)):
                csx.AddProbe(name, p_type=0).AddBox([5, a, 0], [10, a, 0])
        u = self._run(['PEC']*4 + ['IMP', 'PEC'], [np.arange(5, 11.), np.arange(17)*np.pi/8, np.arange(11.)], build, CoordSystem=1, NrTS=500)
        peak = np.abs(u['opposite']).max()
        self.assertGreater(peak, 0)
        for name in ('seam', 'beside'):
            np.testing.assert_allclose(u[name], u['opposite'], atol=1e-4*peak, err_msg=name)

    def test_beside_a_magnetic_wall(self):
        # a plane wave has the same voltage next to it as in the middle
        for wall in (0, 30):
            def build(csx):
                csx.AddExcitation('exc', exc_type=0, exc_val=[1, 0, 0]).AddBox([0, 0, 15], [4, 8, 15])
                for name, y in (('beside', 1), ('middle', 4)):
                    csx.AddProbe(name, p_type=0).AddBox([1, y, wall], [2, y, wall])
            u = self._run(['PEC', 'PEC', 'PMC', 'PMC'] + (['IMP', 'PEC'] if wall == 0 else ['PEC', 'IMP']),
                          [np.arange(5.), np.arange(9.), np.arange(31.)], build, NrTS=400)
            peak = np.abs(u['middle']).max()
            with self.subTest(wall=wall):
                self.assertGreater(peak, 0)
                np.testing.assert_allclose(u['beside'], u['middle'], atol=1e-3*peak)

    def test_multi_grid(self):
        # at the split radius the wall needs a current of the sub-grid's wall
        def build(csx):
            csx.AddExcitation('exc', exc_type=0, exc_val=[0, 1, 0]).AddBox([21, -0.25, 7], [21, 0.25, 7])
            csx.AddProbe('u', p_type=0).AddBox([18, 0, 10], [18, 4*np.pi/96, 10])
        lines = [np.arange(8, 29.), (np.arange(97) - 48)*2*np.pi/96, np.arange(11.)]
        plain, multi = [self._run(['PEC']*5 + ['IMP'], lines, build, CoordSystem=1, dT=5e-13, NrTS=700, **kw)['u']
                        for kw in ({}, dict(MultiGrid=[18.]))]
        peak = np.abs(plain).max()
        self.assertGreater(peak, 0)
        self.assertLess(np.abs(plain - multi).max(), 0.02*peak)


class Test_Run(unittest.TestCase):
    # Run() changes into sim_path, so every test starts and ends in a known directory
    def setUp(self):
        self.cwd = os.getcwd()
        self.tmp = tempfile.TemporaryDirectory()
        os.chdir(self.tmp.name)
        self.fdtd = openEMS(NrTS=10)
        self.fdtd.SetGaussExcite(1e9, 1e9)
        self.fdtd.SetBoundaryCond(['PEC'] * 6)
        self.fdtd.SetCSX(_make_csx_with_grid())

    def tearDown(self):
        os.chdir(self.cwd)
        self.tmp.cleanup()

    def assertInDir(self, path):
        self.assertEqual(Path(os.getcwd()).resolve(), Path(path).resolve())

    def test_relative_sim_path(self):
        self.fdtd.Run('sim', setup_only=True, verbose=0)
        self.assertInDir(os.path.join(self.tmp.name, 'sim'))

    def test_sim_path_with_missing_parents(self):
        self.fdtd.Run(os.path.join('a', 'b'), setup_only=True, verbose=0)
        self.assertInDir(os.path.join(self.tmp.name, 'a', 'b'))

    def test_sim_path_through_symlink(self):
        os.mkdir('real')
        try:
            os.symlink('real', 'link')
        except OSError:  # Windows without developer mode
            self.skipTest('cannot create symlinks')
        self.fdtd.Run(os.path.join(self.tmp.name, 'link'), setup_only=True, verbose=0)
        self.assertInDir(os.path.join(self.tmp.name, 'real'))

    def test_memory_check(self):
        # too little free memory for the fields of the mesh stops the setup before the build, unless told not to check
        os.environ['OPENEMS_AVAILABLE_MEMORY'] = '1000'   # bytes; the 605 nodes need at least 24 each
        try:
            with self.assertRaisesRegex(RuntimeError, 'GiB of memory'):
                self.fdtd.Run(os.path.join(self.tmp.name, 'a'), setup_only=True, verbose=0)
            fdtd = openEMS(NrTS=10)
            fdtd.SetGaussExcite(1e9, 1e9)
            fdtd.SetBoundaryCond(['PEC'] * 6)
            fdtd.SetCSX(_make_csx_with_grid())
            self.assertEqual(fdtd.Run(os.path.join(self.tmp.name, 'b'), setup_only=True, verbose=0, no_memory_check=True), 0)
        finally:
            os.environ.pop('OPENEMS_AVAILABLE_MEMORY', None)

    def test_failed_setup_raises(self):
        # with the reason, and not as a return value a script does not look at
        def run(excite=True, csx=None, NrTS=10, **kw):
            fdtd = openEMS(NrTS=NrTS, **kw)
            if excite:
                fdtd.SetGaussExcite(1e9, 1e9)
            if csx is not None:
                fdtd.SetCSX(csx)
            fdtd.Run('sim', verbose=0)
        flat = _make_csx_with_grid()
        flat.GetGrid().SetLines('y', [0, 1])
        coarse = _make_csx_with_grid()
        coarse.GetGrid().SetDeltaUnit(1)    # cells of meters at 1 GHz
        negative = ContinuousStructure(CoordSystem=1)
        for d in 'raz':
            negative.GetGrid().SetLines(d, [-1, 0, 1, 2])
        rough = _make_csx_with_grid()
        rough.AddConductingSheet('cu', conductivity=5.8e7, roughness=1).AddBox([0, 0, 0], [1, 1, 1])   # meant as 1 um
        for reason, kw in (('geometry',               dict()),
                           ('excitation',             dict(csx=_make_csx_with_grid(), excite=False)),
                           ('timestep.*too large',    dict(csx=coarse)),
                           ('number of timesteps',    dict(csx=_make_csx_with_grid(), NrTS=0)),
                           ('3 mesh lines.*y',        dict(csx=flat)),
                           ('radius.*negative',       dict(csx=negative, CoordSystem=1)),
                           ('roughness.*"cu"',        dict(csx=rough))):
            with self.subTest(reason), self.assertRaisesRegex(RuntimeError, reason):
                run(**kw)
        self.assertEqual(self.fdtd.Run(self.tmp.name, no_simulation=True, verbose=0), 0)

    def test_multi_grid_keeps_the_mesh(self):
        # the setup of the inner grid cuts the mesh of the user, who gets it back, also after a failure
        csx = ContinuousStructure(CoordSystem=1)
        lines = (np.linspace(0, 20, 21), np.linspace(0, 2*np.pi, 17), np.linspace(-10, 10, 5))
        for n in range(3):
            csx.GetGrid().SetLines(n, lines[n])
        csx.GetGrid().SetDeltaUnit(1e-3)
        fdtd = openEMS(NrTS=10, CoordSystem=1, MultiGrid=[1, 10])   # too few lines inside of 1
        fdtd.SetGaussExcite(1e9, 1e9)
        fdtd.SetCSX(csx)
        with self.assertRaisesRegex(RuntimeError, 'multi grid'):
            fdtd.Run(self.tmp.name, setup_only=True, verbose=0)
        fdtd.SetMultiGrid([10])
        fdtd.Run(self.tmp.name, setup_only=True, verbose=0)
        for n in range(3):
            np.testing.assert_array_equal(csx.GetGrid().GetLines(n), lines[n])

    def test_one_timestep_in_all_grids(self):
        def run(fine=8.4, f0=None, NrTS=300, **options):
            fdtd = openEMS(NrTS=NrTS, EndCriteria=0, CoordSystem=1, **options)
            if f0:
                fdtd.SetSinusExcite(f0)
            else:
                fdtd.SetGaussExcite(20e9, 19e9)
            fdtd.SetBoundaryCond(['PEC'] * 6)
            csx = ContinuousStructure(CoordSystem=1)
            fdtd.SetCSX(csx)
            grid = csx.GetGrid()
            grid.SetDeltaUnit(1e-3)
            grid.SetLines('r', sorted([*range(2, 16), fine]))   # the smallest cells limit the timestep
            grid.SetLines('a', np.linspace(0, 2*np.pi, 17))
            grid.SetLines('z', np.arange(9))
            csx.AddExcitation('exc', 0, [1, 1, 1]).AddBox([3, 0, 2], [14, 2*np.pi, 3])
            # with a pole that needs at least 3 timesteps: the inner grids alone would allow larger ones
            debye = CSPropDebyeMaterial(csx.GetParameterSet(), order=1, epsilon=2)
            debye.SetDispersiveMaterialProperty(0, eps_delta=4, eps_relax=4.4e-12)
            csx.AddProperty(debye)
            debye.AddBox([2, 0, 4], [15, 2*np.pi, 6])
            # without conductivity it is metal
            csx.AddConductingSheet('sheet', conductivity=0, thickness=1e-5).AddBox([4, 0, 5], [12, 2*np.pi, 5])
            csx.AddDump('Et', dump_type=0, file_type=1).AddBox([2, 0, 0], [15, 2*np.pi, 8])
            fdtd.Run('sim', verbose=0)
            with h5py.File('Et.h5', 'r') as h:
                step, field = list(h['FieldData/TD'].items())[-1]
                return field[...], field.attrs['time'][0]/int(step)
        # Without a dependence on alpha the fields of a multi-grid are those of a single grid. The sine gets
        # 54 timesteps per period, but 55 if a period/54 is rounded once more: period/(period/54) > 54
        # without either, the outermost grid has the smallest cells
        for fine, options in (8.4, dict(TimeStepFactor=0.5)), (8.4, dict(f0=13.1e9)), (14.4, dict()):
            multi, dt = run(fine, MultiGrid=[6, 10], **options)
            options.update(TimeStep=dt*(1 + 1e-6), TimeStepFactor=1)
            single, _ = run(fine, **options)
            np.testing.assert_allclose(multi, single, atol=1e-3*np.abs(single).max())
        # a forced timestep is never above the limit, here that of the innermost grid
        for grids in dict(), dict(MultiGrid=[6, 10]):
            limit, forced = (run(2.4, NrTS=10, TimeStep=dt, **grids)[1] for dt in (0, 1))
            self.assertAlmostEqual(forced/limit, 1, 5)

    def test_statistics_of_a_multi_grid(self):
        # every grid has the same timestep, without a limit in brackets as none was forced, and its own PEC dump
        csx = ContinuousStructure(CoordSystem=1)
        for n, lines in enumerate((np.arange(2, 16), np.linspace(0, 2*np.pi, 17), np.arange(5))):
            csx.GetGrid().SetLines(n, lines)
        csx.GetGrid().SetDeltaUnit(1e-3)
        fdtd = openEMS(NrTS=10, CoordSystem=1, MultiGrid=[8], TimeStepFactor=0.5)
        fdtd.SetGaussExcite(1e9, 1e9)
        fdtd.SetCSX(csx)
        stdout = os.dup(1)
        with tempfile.TemporaryFile() as log:
            os.dup2(log.fileno(), 1)
            try:
                fdtd.Run(self.tmp.name, setup_only=True, debug_PEC=True, verbose=1)
            finally:
                os.dup2(stdout, 1)
                os.close(stdout)
            log.seek(0)
            times = re.findall(rb'Timestep \(s\)\s*: (.*)', log.read())
        self.assertEqual(times, times[:1]*2)
        self.assertNotIn(b'(', times[0])
        self.assertEqual({path.name for path in Path().glob('PEC_dump*')}, {'PEC_dump_S0.vtp', 'PEC_dump_S1.vtp'})

    def test_max_time(self):
        # a time, so another number of timesteps on every mesh, and at most NrTS
        fdtd = openEMS(NrTS=100, EndCriteria=0, MaxTime=200e-12)
        fdtd.SetGaussExcite(1e9, 1e9)
        fdtd.SetCSX(_make_csx_with_grid())
        def run():
            fdtd.Run(self.tmp.name, dump_statistics=True, verbose=0)
            _, dt, steps = np.loadtxt('openEMS_stats.txt', comments='%')[:3]
            return dt, steps
        dt_coarse, steps = run()
        self.assertEqual(steps, int(200e-12/dt_coarse))
        fdtd.GetCSX().GetGrid().SetLines('z', np.linspace(-5, 5, 9))
        dt, steps = run()
        self.assertLess(dt, 0.7*dt_coarse)
        self.assertEqual(steps, int(200e-12/dt))
        fdtd.SetMaxTime((2**32 + 5)*dt)   # more timesteps than an int can count
        self.assertEqual(run()[1], 100)

    def test_closed_alpha_dump(self):
        # a dump of a closed cylindrical mesh says if it goes once around, the NF2FF needs it
        fdtd = openEMS(NrTS=10, EndCriteria=0, CoordSystem=1)
        fdtd.SetGaussExcite(1e9, 1e9)
        fdtd.SetBoundaryCond(['PEC'] * 6)
        csx = ContinuousStructure(CoordSystem=1)
        fdtd.SetCSX(csx)
        grid = csx.GetGrid()
        grid.SetDeltaUnit(1e-3)
        grid.SetLines('r', np.arange(11))
        grid.SetLines('a', np.linspace(-np.pi, np.pi, 17))
        grid.SetLines('z', np.arange(11))
        csx.AddExcitation('ex', 0, [0, 0, 1]).AddBox([3, 0, 3], [3, 0, 5])
        for name, a0, a1 in (('circle', -np.pi, np.pi), ('circle_0', 0, 2*np.pi), ('half', -np.pi/2, np.pi/2)):
            csx.AddDump(name, dump_type=0, dump_mode=1, file_type=1).AddBox([1, a0, 2], [8, a1, 2])
        fdtd.Run('sim', verbose=0)
        for name, lines, closed in (('circle', 16, True), ('circle_0', 16, True), ('half', 9, False)):
            with h5py.File(name + '.h5', 'r') as h:
                self.assertEqual(len(h['Mesh/alpha']), lines)
                self.assertEqual(bool(h['Mesh'].attrs['closed_alpha']), closed)

    def test_flat_dump_lines(self):
        # the faces of a NF2FF box between the mesh lines have to meet at their edges,
        # other dumps contain their box
        csx = self.fdtd.GetCSX()
        csx.AddExcitation('exc', exc_type=0, exc_val=[0, 0, 1]).AddBox([0, 0, -2], [0, 0, 2])
        self.fdtd.CreateNF2FFBox('nf2ff', [-23, -23, -3], [17, 17, 2], directions=[True]*6)
        csx.AddDump('volume', dump_mode=1, file_type=1).AddBox([-23, -23, -3], [23, 23, 3])
        csx.AddDump('cells', dump_mode=2, file_type=1).AddBox([-20, -20, 0], [20, 20, 0])
        csx.AddDump('sub', file_type=1, sub_sampling=[3, 5, 1]).AddBox([-50, -50, 0], [50, 50, 0])
        csx.AddDump('opt', file_type=1, opt_resolution=[10]*3).AddBox([-50, -50, -5], [50, 50, -5])
        self.fdtd.Run('sim', verbose=0)
        faces = [(f'nf2ff_E_{n}', [20, 20, 2.5]) for n in range(6)]
        for name, lines in faces + [('volume', [30, 30, 5]), ('cells', [25, 25, 1.25])]:
            with self.subTest(name), h5py.File(name + '.h5', 'r') as h:
                first, last = zip(*[h['Mesh'][axis][:][[0, -1]]*1e3 for axis in 'xyz'])
                np.testing.assert_allclose(np.abs([first, last]), [lines, lines], rtol=1e-6)
        with h5py.File('sub.h5', 'r') as h:   # every n-th line, and always the last one
            for axis, lines in (('x', [-50, -20, 10, 40, 50]), ('y', [-50, 0, 50])):
                np.testing.assert_allclose(h['Mesh'][axis][:]*1e3, lines, atol=1e-5)
        with h5py.File('opt.h5', 'r') as h:   # flat, also on the first mesh line
            np.testing.assert_allclose(h['Mesh/z'][:]*1e3, [-5], rtol=1e-6)

    def test_option_of_one_run_only(self):
        # an option is off again in the next run, also of the same object
        csx = self.fdtd.GetCSX()
        csx.AddExcitation('exc', exc_type=0, exc_val=[0, 0, 1]).AddBox([0, 0, -2], [0, 0, 2])
        csx.AddDump('Et', dump_type=0, file_type=1).AddBox([-2, -2, 0], [2, 2, 0])
        def output(sim, **kw):
            self.fdtd.Run(os.path.join(self.tmp.name, sim), **kw)
            legacy = None
            if os.path.exists('Et.h5'):
                with h5py.File('Et.h5', 'r') as h:
                    legacy = bool(h.attrs.get('legacy_fmt', False))
            return sorted(os.listdir()), legacy
        plain = output('plain')
        self.assertIn('Et.h5', plain[0])
        for option in ('legacyHDF5Dumps', 'no_simulation', 'disable_dumps', 'debug_material', 'debug_PEC',
                       'debug_operator', 'debug_boxes', 'debug_CSX', 'dump_statistics'):
            with self.subTest(option):
                self.assertNotEqual(output(option, **{option: True}), plain)
                self.assertEqual(output(option + '_off'), plain)

    def test_flush_to_zero_restored(self):
        # the engines flush denormals to zero during the run only, not in the calling process
        tiny = np.float32(1e-39)   # a float32 denormal
        if not tiny*np.float32(2) > 0:
            self.skipTest('denormals are flushed already')
        csx = self.fdtd.GetCSX()
        csx.AddExcitation('exc', exc_type=0, exc_val=[0, 0, 1]).AddBox([0, 0, -2], [0, 0, 2])
        self.fdtd.Run('sim', verbose=0)
        self.assertGreater(tiny*np.float32(2), 0)

    def test_hard_magnetic_source(self):
        # the field of the source is its signal, also where an extension has changed the edge at the same node
        def source(name, add=None):
            csx = ContinuousStructure()
            csx.GetGrid().SetDeltaUnit(1e-3)
            for ny in 'xyz':
                csx.GetGrid().AddLine(ny, np.arange(9))
            self.fdtd.SetCSX(csx)
            csx.AddExcitation('source', exc_type=3, exc_val=[0, 0, 1]).AddBox([4.4, 4.4, 3.9], [4.6, 4.6, 4.1])
            csx.AddDump('Ht', dump_type=1, dump_mode=0, file_type=1).AddBox([4.5, 4.5, 4.5], [4.5, 4.5, 4.5])
            if add:
                add(csx)
            self.fdtd.Run(os.path.join(self.tmp.name, name), verbose=0)
            with h5py.File('Ht.h5', 'r') as h:
                return np.array([h['FieldData/TD'][k][2].item() for k in sorted(h['FieldData/TD'])])
        self.fdtd.SetGaussExcite(10e9, 9e9)
        self.fdtd.SetNumberOfTimeSteps(100)
        signal = source('alone')
        self.assertAlmostEqual(np.abs(signal).max(), 1, delta=0.05)   # the dump is at the source
        for name, add in (('element', lambda csx: csx.AddLumpedElement('e', ny='z', caps=False, R=50, L=1e-9, LEtype=1).AddBox([4, 4, 4], [4, 4, 5])),
                          ('sheet', lambda csx: csx.AddConductingSheet('c', conductivity=1e4, thickness=1e-5).AddBox([2, 4, 2], [7, 4, 7]))):
            with self.subTest(name):
                np.testing.assert_allclose(source(name, add), signal, atol=1e-6)

    def test_mur_boundaries_that_meet(self):
        # where two Mur walls meet, E along the shared line must be close to E one cell further
        # on the wall
        self.fdtd.SetNumberOfTimeSteps(500)
        self.fdtd.SetBoundaryCond(['MUR', 'PEC', 'MUR', 'PEC', 'PEC', 'MUR'])
        csx = self.fdtd.GetCSX()
        csx.GetGrid().SetLines('z', np.linspace(-40, 40, 9))
        csx.AddExcitation('exc', exc_type=0, exc_val=[1, 1, 1]).AddBox([-10]*3, [10]*3)
        # points on the shared line along each axis, and a cell further on the wall
        points = [(0, [45, -50, 40], [45, -50, 30]),     # in the last cell of the line
                  (0, [-45, -50, 40], [-45, -50, 30]),   # in the first one
                  (1, [-50, 45, 40], [-40, 45, 40]),
                  (1, [-50, -45, 40], [-40, -45, 40]),
                  (2, [-50, -50, -15], [-50, -40, -15])]
        for k, (_, *pair) in enumerate(points):
            for i in range(2):
                csx.AddProbe('e{}_{}'.format(k, i), p_type=2).AddPoint(pair[i])
        self.fdtd.Run('sim', verbose=0)
        for k, (n, point, _) in enumerate(points):
            line, further = [np.abs(np.loadtxt('e{}_{}'.format(k, i), comments='%')[:, 1+n]).max() for i in range(2)]
            with self.subTest(point=point):
                self.assertAlmostEqual(line/further, 1, delta=0.02)

    def test_soft_source_on_a_conductor(self):
        # it gives the same voltage as on seamless metal: drawn on it, or beside it with a higher priority
        shapes = {'on a strip': (0, 1, 4), 'beside a body': (10, 9, 12), 'with the same priority': (10, 8, 12),
                  'a curve beside a body': (10, 9, 6), 'a curve with the same priority': (10, 8, 6)}

        def voltages(name, add_conductor):
            csx = _make_csx_with_grid()
            self.fdtd.SetCSX(csx)
            conductor = add_conductor(csx)
            source = csx.AddExcitation('source', exc_type=0, exc_val=[0, 0, 1])
            water = CSPropDebyeMaterial(csx.GetParameterSet(), order=1, epsilon=2, name='water')
            water.SetDispersiveMaterialProperty(0, eps_delta=70, eps_relax=1e-10)
            csx.AddProperty(water)
            for k, (shape, (beside, prio, w)) in enumerate(shapes.items()):
                x, y, h = 30-30*(k % 3), 40*(k//3)-20, 6 if beside else 0
                conductor.AddBox([x-w, y-h, -5], [x+w, y, 5], priority=5)
                conductor.AddBox([x-w, y, -5], [x+w, y+h, 5], priority=8)
                if w>6:
                    water.AddBox([x+6, y-10, -5], [x+14, y+10, 5], priority=9)
                x += beside
                if 'curve' in shape:
                    source.AddCurve([[x, x], [y, y], [0, 2.5]], priority=prio)
                else:
                    source.AddBox([x-1, y-1, 0], [x+1, y+1, 2.5], priority=prio)
                csx.AddProbe('u{}'.format(k), p_type=0).AddBox([x, y, 0], [x, y, 2.5])
            self.fdtd.Run(os.path.join(self.tmp.name, name), verbose=0)
            return [np.loadtxt('u{}'.format(k), comments='%')[:, 1] for k in range(len(shapes))]
        self.fdtd.SetNumberOfTimeSteps(200)
        metal = voltages('metal', lambda csx: csx.AddMetal('c', seamless=True))
        for roughness in (0, 1e-6):
            copper = voltages('copper', lambda csx: csx.AddConductingSheet('c', conductivity=5.8e7, thickness=35e-6, roughness=roughness, seamless=True))
            for shape, u, expected in zip(shapes, copper, metal):
                with self.subTest(shape, roughness=roughness):
                    np.testing.assert_allclose(u, expected, atol=0.01*np.abs(metal[0]).max())
        self.assertGreater(np.abs(metal[1]).max(), 2*np.abs(metal[2]).max())

    def test_unstable_run(self):
        # a run whose fields overflow ends early and with an error, but its results are written
        self.fdtd.SetNumberOfTimeSteps(1000)
        csx = self.fdtd.GetCSX()
        csx.AddMaterial('gain', kappa=-1.5).AddBox([-50]*3, [50]*3)   # the fields grow at any timestep
        csx.AddExcitation('exc', exc_type=0, exc_val=[0, 0, 1]).AddBox([0, 0, -2], [0, 0, 2])
        csx.AddDump('Ef', dump_type=10, frequency=[1e9], file_type=1).AddBox([-50, -50, 0], [50, 50, 0])
        early = r'unstable.* before timestep \d{2,3},'
        with self.assertRaisesRegex(RuntimeError, early):
            self.fdtd.Run('sim', verbose=0)
        with h5py.File(os.path.join(self.tmp.name, 'sim', 'Ef.h5'), 'r') as h:
            self.assertIn('/FieldData/FD/f0', h)   # written after the last timestep
        self.fdtd.SetGaussExcite(1e8, 1e8)   # the energy is NaN already at its first evaluation
        with self.assertRaisesRegex(RuntimeError, early):
            self.fdtd.Run('sim', verbose=0)
        self.fdtd.SetSinusExcite(5e8)   # the overflow is within its first period, before the first steady state check
        with self.assertRaisesRegex(RuntimeError, early):
            self.fdtd.Run('sim', verbose=0)
        self.fdtd.SetNumberOfTimeSteps(90)   # less than one period: the run ends before that check
        with self.assertRaisesRegex(RuntimeError, 'unstable'):
            self.fdtd.Run('sim', verbose=0)


_CONDUCTOR_MODELS_SCRIPT = """
import os, sys
from CSXCAD import ContinuousStructure
from openEMS.openEMS import openEMS

for case in ('smooth', 'polyhedron', 'rough', 'seamless', 'curved', 'tilted', 'body', 'mixed', 'on_body', 'line', 'point'):
    print('CASE ' + case, flush=True)
    fdtd = openEMS(NrTS=10)
    fdtd.SetGaussExcite(1e9, 1e9)
    fdtd.SetBoundaryCond(['PEC'] * 6)
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    grid = csx.GetGrid()
    grid.SetDeltaUnit(1e-3)
    for axis in 'xyz':
        grid.SetLines(axis, range(13))
    csx.AddExcitation('src', 0, [1, 0, 0]).AddBox([1, 1, 1], [2, 1, 1])
    metal = csx.AddConductingSheet('metal', conductivity=5.8e7, thickness=1e-6,
                                  roughness=1e-6 if case=='rough' else 0, seamless=case=='seamless')
    if case=='line':
        metal.AddBox([2, 2, 3], [10, 2, 3])
    elif case=='point':
        metal.AddBox([2.5, 2, 3], [2.5, 2, 3])
    elif case=='curved':
        metal.AddCylindricalShell([6, 6, 2], [6, 6, 10], radius=3, shell_width=0)
    elif case in ('polyhedron', 'tilted'):
        # an open surface, e.g. from an STL file
        sheet = metal.AddPolyhedron()
        for x, y in ((2, 2), (10, 2), (10, 10), (2, 10)):
            sheet.AddVertex(x, y, x if case=='tilted' else 3)
        sheet.AddFace([0, 1, 2])
        sheet.AddFace([0, 2, 3])
    elif case!='body':
        metal.AddBox([2, 2, 3], [10, 10, 3], priority=5)
    if case in ('body', 'mixed'):
        metal.AddBox([2, 2, 6], [10, 10, 9])
    if case=='on_body':     # the sheet is a part of its surface
        metal.AddBox([2, 2, 3], [10, 10, 6])
    if fdtd.Run(os.path.join(sys.argv[1], case), setup_only=True, verbose=1, numThreads=2):
        sys.exit(1)
"""


class Test_ConductorModels(unittest.TestCase):
    def test_setup(self):
        # Capture native operator statistics for all cases in one child process.
        with tempfile.TemporaryDirectory() as tmp:
            result = subprocess.run([sys.executable, '-c', _CONDUCTOR_MODELS_SCRIPT, tmp],
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    universal_newlines=True)
        self.assertEqual(result.returncode, 0, result.stdout)
        logs = dict(part.split('\n', 1) for part in result.stdout.split('CASE ')[1:])
        for name, sheet, surface in [('smooth', True, False), ('polyhedron', True, False),
                                     ('rough', False, True), ('seamless', False, True),
                                     ('curved', False, True), ('tilted', False, True),
                                     ('body', False, True), ('mixed', True, True), ('on_body', False, True),
                                     ('line', False, False), ('point', False, False)]:
            with self.subTest(case=name):
                self.assertEqual('--- Conducting Sheet Extension ---' in logs[name], sheet)
                self.assertEqual('--- Conductor Surface Impedance Extension ---' in logs[name], surface)
                self.assertEqual('fallback to PEC' in logs[name], not (sheet or surface))
        self.assertRegex(logs['line'], r'Number of PEC edges\s*:\s*8\b')
        self.assertRegex(logs['point'], r'Number of PEC edges\s*:\s*1\b')


_NUM_THREADS_SCRIPT = """
import os, sys, time
from CSXCAD import ContinuousStructure
from openEMS.openEMS import openEMS
fdtd = openEMS(NrTS=20, EndCriteria=0)
fdtd.SetGaussExcite(1e9, 1e9)
fdtd.SetBoundaryCond(['PEC'] * 6)
csx = ContinuousStructure()
fdtd.SetCSX(csx)
grid = csx.GetGrid()
grid.SetDeltaUnit(1e-3)
for d in 'xyz':
    grid.SetLines(d, range(40))
csx.AddExcitation('ex', 0, [0, 0, 1]).AddBox([10, 10, 10], [10, 10, 12])
csx.AddDump('Et', dump_type=0, file_type=1).AddBox([0, 0, 0], [39, 39, 39])
before = len(os.listdir('/proc/self/task'))
# a CPU engine: a GPU runtime keeps threads of its own (run_testsuite.py --engine=gpu)
fdtd.Run(sys.argv[1], verbose=0, numThreads=2, engine='multithreaded')
assert os.path.isfile(os.path.join(sys.argv[1], 'Et.h5'))
# a joined thread can still be listed for a moment while the kernel tears it down
for n in range(50):
    extra = len(os.listdir('/proc/self/task')) - before
    if extra <= 2:
        break
    time.sleep(0.02)
print(extra)
"""


@unittest.skipUnless(os.path.isdir('/proc/self/task'), 'needs /proc/self/task')
class Test_NumThreads(unittest.TestCase):
    def test_dump_threads(self):
        # the field dump threads stay alive after the run: with numThreads=2 at most
        # one of them, plus the background dump writer
        with tempfile.TemporaryDirectory() as tmp:
            out = subprocess.run([sys.executable, '-c', _NUM_THREADS_SCRIPT, tmp],
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                 universal_newlines=True, check=True, cwd=tmp)
        self.assertLessEqual(int(out.stdout.split()[-1]), 2)


_FD_DUMP_SCRIPT = """
import os, sys
import numpy as np
from CSXCAD import ContinuousStructure
from openEMS.openEMS import openEMS
fdtd = openEMS(NrTS=100, EndCriteria=0)
fdtd.SetGaussExcite(1e9, 1e9)
fdtd.SetBoundaryCond(['PEC'] * 6)
csx = ContinuousStructure()
fdtd.SetCSX(csx)
grid = csx.GetGrid()
grid.SetDeltaUnit(1e-3)
for d in 'xyz':
    grid.SetLines(d, np.linspace(-50, 50, 11))
csx.AddExcitation('ex', 0, [0, 0, 1]).AddBox([0, 0, -10], [0, 0, 10])
csx.AddDump('Ef', dump_type=10, frequency=[1e9], file_type=1).AddBox([-50, -50, 0], [50, 50, 0])
os.mkdir(sys.argv[1])
if sys.argv[2] == 'request':
    open(os.path.join(sys.argv[1], 'DUMP_FD'), 'w').close()
fdtd.Run(sys.argv[1], verbose=0)
"""


class Test_FDDumpRequest(unittest.TestCase):
    def test_dump_file(self):
        # DUMP_FD in sim_path: the FD dumps are written at the first timesteps and again, in place,
        # at the end, as without the request; the file is removed
        with tempfile.TemporaryDirectory() as tmp:
            f0, ids = [], set()
            for mode in ('request', 'none'):
                sim = os.path.join(tmp, mode)
                out = subprocess.run([sys.executable, '-c', _FD_DUMP_SCRIPT, sim, mode],
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                     universal_newlines=True, check=True, cwd=tmp)
                self.assertEqual('writing the frequency domain dumps' in out.stdout, mode == 'request')
                self.assertFalse(os.path.exists(os.path.join(sim, 'DUMP_FD')))
                with h5py.File(os.path.join(sim, 'Ef.h5'), 'r') as h:
                    f0.append(np.array(h['/FieldData/FD/f0']))
                    ids.add(h.attrs['data_id'])
        np.testing.assert_allclose(f0[0], f0[1], rtol=0, atol=1e-6*np.abs(f0[1]).max())
        self.assertEqual(len(ids), 2)


class Test_PrimitiveLookup(unittest.TestCase):
    def test_same_model(self):
        # The setup looks only at the primitives near a node, by their bounding boxes, and takes the
        # one of the highest priority. The same model in another form gives the same operator, materials
        # and fields: every box moved by nothing, as the bounding box of a transformed one is not used,
        # more boxes hidden below others, and the material around them as the background, not a box
        files = {}
        for other in (False, True):
            rng = np.random.RandomState(1)
            fdtd = openEMS(NrTS=30, EndCriteria=0)
            fdtd.SetGaussExcite(5e9, 5e9)
            fdtd.SetBoundaryCond(['PML_4', 'PEC', 'PEC', 'PML_4', 'PEC', 'PEC'])
            csx = ContinuousStructure()
            fdtd.SetCSX(csx)
            for d in 'xyz':
                csx.GetGrid().SetLines(d, np.linspace(-15, 15, 31) + rng.uniform(-0.2, 0.2, 31))
            csx.GetGrid().SetDeltaUnit(1e-3)
            debye = CSPropDebyeMaterial(csx.GetParameterSet(), order=1, epsilon=2)
            debye.SetDispersiveMaterialProperty(0, eps_delta=2, eps_relax=1e-11)
            lorentz = CSPropLorentzMaterial(csx.GetParameterSet(), order=1, epsilon=3)
            lorentz.SetDispersiveMaterialProperty(0, eps_plasma=5e9, eps_relax=1e-10)
            for prop in (debye, lorentz):
                csx.AddProperty(prop)
            mat, pec = csx.AddMaterial('mat', epsilon=4, kappa=0.1), csx.AddMetal('pec')
            sheet = csx.AddConductingSheet('sheet', conductivity=1e4, thickness=1e-5)
            boxes = []
            for i in range(24):
                start = rng.uniform(-15, 10, 3)
                stop = start + rng.uniform(1, 5, 3)
                boxes.append([debye, lorentz, mat, pec][i % 4].AddBox(start, stop, priority=2*i))
                if other and i % 4 == 2:
                    pec.AddBox(start, stop, priority=2*i - 1)
            for i in range(6):
                # in a mesh plane
                start = rng.uniform(-10, 5, 3)
                stop = start + rng.uniform(3, 8, 3)
                start[i % 3] = stop[i % 3] = csx.GetGrid().GetLine('xyz'[i % 3], 8 + i)
                boxes.append(sheet.AddBox(start, stop, priority=60))
                if other:
                    (debye, lorentz)[i % 2].AddBox(start, stop, priority=59)
            if other:
                z = csx.GetGrid().GetLine('z', 15)
                sheet.AddBox([-3, -3, z], [3, 3, z], priority=70)
                for box in boxes:
                    box.AddTransform('Translate', [0, 0, 0])
            mat.AddBox([-4] * 3, [4] * 3, priority=80)
            if other:
                csx.GetBackgroundMaterial().SetEpsilon(2)
            else:
                csx.AddMaterial('around', epsilon=2).AddBox([-40] * 3, [40] * 3, priority=-1)
            csx.AddExcitation('ex', 0, [0, 0, 1]).AddBox([-2] * 3, [2] * 3)
            csx.AddDump('Et', dump_type=0, dump_mode=0, file_type=1).AddBox([-15] * 3, [15] * 3)
            cwd = os.getcwd()
            with tempfile.TemporaryDirectory() as tmp:
                try:
                    fdtd.Run(tmp, verbose=0, debug_operator=True, debug_material=True, debug_PEC=True)
                finally:
                    os.chdir(cwd)
                files[other] = {f.name: f.read_bytes() for f in Path(tmp).iterdir() if f.suffix != '.h5'}
                with h5py.File(os.path.join(tmp, 'Et.h5'), 'r') as h:
                    td = h['/FieldData/TD']
                    files[other]['Et'] = np.array(td[sorted(td)[-1]]).tobytes()
        self.assertGreater(len(files[False]), 4)
        self.assertEqual(set(files[False]), set(files[True]))
        for name in files[False]:
            self.assertTrue(files[False][name] == files[True][name], name)


_FD_SAMPLING_SCRIPT = """
import sys
import numpy as np
from CSXCAD import ContinuousStructure
from openEMS.openEMS import openEMS
f_max = 3e9
fdtd = openEMS(NrTS=2000, EndCriteria=0, TimeStep=4e-12)
if sys.argv[2] == 'sine':
    fdtd.SetSinusExcite(f_max)
    freq = [1]
else:
    fdtd.SetGaussExcite(0, f_max)
    freq = [0.9]
fdtd.SetBoundaryCond(['PEC', 'PEC', 'PMC', 'PMC', 'PML_8', 'PML_8'])
csx = ContinuousStructure()
fdtd.SetCSX(csx)
grid = csx.GetGrid()
grid.SetDeltaUnit(1e-3)
grid.SetLines('x', [0, 2.5, 5])
grid.SetLines('y', [0, 2.5, 5])
grid.SetLines('z', np.arange(0, 121, 2.5))
csx.AddExcitation('ex', 0, [1, 0, 0]).AddBox([0, 0, 25], [5, 5, 25])
def probe(name, z, freq, factor=None):
    p = csx.AddProbe(name, 0, frequency=np.array(freq)*f_max, over_sampling=factor)
    p.AddBox([0, 2.5, z], [5, 2.5, z])
for z in (40, 50, 65):
    probe('z%d' % z, z, freq)
    probe('ref%d' % z, z, freq, 4)
probe('low_first', 40, [0.3, 1])
probe('high_first', 40, [1, 0.3])
probe('low', 40, [0.04], 1)
probe('above', 40, [1.5], 2)
probe('far_above', 40, [3.7])
probe('every', 40, [0.1], 100)
csx.AddDump('dump', dump_type=10, file_type=1, frequency=[f_max]).AddBox([0, 0, 40], [5, 5, 60])
fdtd.Run(sys.argv[1], verbose=2)
"""


class Test_FDSampling(unittest.TestCase):
    def run_line(self, signal):
        # the largest error of the probes close to the highest excited frequency, and what openEMS prints
        with tempfile.TemporaryDirectory() as tmp:
            sim = os.path.join(tmp, 'sim')
            out = subprocess.run([sys.executable, '-c', _FD_SAMPLING_SCRIPT, sim, signal], stdout=subprocess.PIPE,
                                 stderr=subprocess.PIPE, universal_newlines=True, check=True, cwd=tmp).stdout
            volt = {name: np.loadtxt(os.path.join(sim, name + '_FD'), comments='%')[1:] @ [1, 1j]
                    for name in ('z40', 'ref40', 'z50', 'ref50', 'z65', 'ref65')}
        return max(abs(volt['z' + z] / volt['ref' + z] - 1) for z in ('40', '50', '65')), out

    def test_sine(self):
        error, _ = self.run_line('sine')
        self.assertLess(error, 0.02)

    def test_pulse(self):
        error, out = self.run_line('pulse')
        self.assertLess(error, 0.01)
        # 41 timesteps per Nyquist interval, a time domain sample every 10 of them
        every = dict(re.findall(r"'(\w+)': .*frequency-domain accumulation every (\d+) timestep\(s\)$", out, re.M))
        self.assertEqual(every, {'z40': '20', 'z50': '20', 'z65': '20', 'low_first': '20', 'high_first': '20',
                                 'low': '40', 'above': '13', 'dump': '20'})   # the others: as the time domain


_GPU_ENGINE_SCRIPT = """
import sys
from CSXCAD import ContinuousStructure
from openEMS.openEMS import openEMS
fdtd = openEMS(NrTS=10, EndCriteria=0)
fdtd.SetGaussExcite(1e9, 1e9)
fdtd.SetBoundaryCond(['PEC'] * 6)
csx = ContinuousStructure()
fdtd.SetCSX(csx)
grid = csx.GetGrid()
grid.SetDeltaUnit(1e-3)
for d in 'xyz':
    grid.SetLines(d, range(10))
csx.AddExcitation('ex', 0, [0, 0, 1]).AddBox([4, 4, 4], [4, 4, 6])
fdtd.Run(sys.argv[1], verbose=0, engine='gpu', **eval(sys.argv[2]))
"""


def _run_gpu_engine(tmp, kw, env):
    return subprocess.run([sys.executable, '-c', _GPU_ENGINE_SCRIPT, os.path.join(tmp, 'sim'), repr(kw)],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          universal_newlines=True, env=env, cwd=tmp)


class Test_GPUPlugins(unittest.TestCase):
    def test_broken_plugin_is_reported(self):
        # a file named like a plugin that is none: the GPU engine fails, and says which file and why
        with tempfile.TemporaryDirectory() as tmp:
            plugins = os.path.join(tmp, 'plugins')
            os.mkdir(plugins)
            bogus = os.path.join(plugins, 'openEMS_gpu_bogus' + ('.dll' if os.name == 'nt' else '.so'))
            open(bogus, 'w').close()
            env = dict(os.environ, OPENEMS_PLUGIN_PATH=plugins)
            out = _run_gpu_engine(tmp, {}, env)
        # a backend built into libopenEMS (Metal, HIP with OPENEMS_GPU_PLUGINS=OFF) may run
        if ('backend: Metal' in out.stdout) or ('backend: HIP' in out.stdout):
            self.skipTest('a built-in GPU backend is used')
        self.assertIn(bogus, out.stderr)
        self.assertIn('no GPU backend with a usable device', out.stderr)

    def test_unknown_gpu_device(self):
        # a device number beyond the list is an error that shows the list
        with tempfile.TemporaryDirectory() as tmp:
            out = _run_gpu_engine(tmp, {'gpu_device': 99}, os.environ)
        self.assertIn('--gpu-device=99, but there', out.stderr)


class Test_DebyePML(unittest.TestCase):
    P8 = ['PML_8']*2

    # a model in mm, filled by the bodies (poles as (eps_delta, eps_relax), conductivity, box) and
    # driven along the edges from start to stop; returns the field of each probe
    def run_model(self, bc, lines, steps, bodies, start, stop, probes):
        fdtd = openEMS(NrTS=steps, EndCriteria=0)
        fdtd.SetGaussExcite(5e9, 5e9)
        fdtd.SetBoundaryCond(bc)
        csx = ContinuousStructure()
        fdtd.SetCSX(csx)
        grid = csx.GetGrid()
        grid.SetDeltaUnit(1e-3)
        for d, l in zip('xyz', lines):
            grid.SetLines(d, l)
        for k, (eps, poles, kappa, box) in enumerate(bodies):
            if poles:
                mat = CSPropDebyeMaterial(csx.GetParameterSet(), order=len(poles))
                csx.AddProperty(mat)
            else:
                mat = csx.AddMaterial('plain')
            mat.SetName('body%d' % k)
            mat.SetMaterialProperty(epsilon=eps, kappa=kappa)
            for o, (delta, tau) in enumerate(poles):
                mat.SetDispersiveMaterialProperty(o, eps_delta=delta, eps_relax=tau)
            mat.AddBox(*box)
        csx.AddExcitation('ex', 0, [float(a != b) for a, b in zip(start, stop)]).AddBox(start, stop)
        for k, point in enumerate(probes):
            csx.AddProbe('et%d' % k, p_type=2).AddPoint(point)
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmp:
            fdtd.Run(os.path.join(tmp, 'sim'), verbose=0)
            fields = [np.loadtxt('et%d' % k, comments='%') for k in range(len(probes))]
            os.chdir(cwd)
        return fields

    def test_metal_in_a_pml(self):
        # a pole changes the field at a good conductor by 0.4 %, also in a PML, which leaves these
        # voltages out
        for n in range(3):
            turn = lambda v: v[n:] + v[:n]
            field, other = [self.run_model(
                sum(turn([['PEC']*2]*2 + [self.P8]), []), turn([list(range(9))]*2 + [list(range(21))]),
                400, [(4, poles, 2500, (turn([0, 3, 0]), turn([8, 4, 20])))],
                turn([4, 6, 10]), turn([4, 6, 11]), [turn([4, 4, 14])])[0][:, 1:]
                for poles in ([(40, 50e-12)], [])]
            largest = np.abs(other).max(axis=0)
            np.testing.assert_allclose(field/largest, other/largest, atol=0.01)

    def test_overlapping_pmls(self):
        # a material that fills PMLs along x and y, driven in the middle: the field is the same at
        # mirrored points, also where the PMLs overlap
        xy = list(range(23))
        fields = self.run_model(self.P8*2 + ['PEC']*2, [xy, xy, list(range(4))], 300,
                                [(1.2, [(15, 50e-12)], 0, ([0, 0, 0], [22, 22, 3]))],
                                [11, 11, 1], [11, 11, 2], [[4, 4, 1.5], [18, 4, 1.5], [4, 18, 1.5]])
        for field in fields[1:]:
            np.testing.assert_allclose(field[:, 3], fields[0][:, 3],
                                       atol=1e-5*np.abs(fields[0][:, 3]).max())


if __name__ == '__main__':
    unittest.main()
