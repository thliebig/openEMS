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

import unittest
import numpy as np

from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.automesh import (
    mesh_hint_from_primitive,
    mesh_hint_from_box,
    mesh_hint_from_polygon,
    mesh_combine,
)


class TestMeshCombine(unittest.TestCase):
    def test_arrays_are_joined(self):
        mesh = mesh_combine([np.array([2., 1.]), None, None], [np.array([20., 10.]), None, None])
        self.assertEqual(mesh[0], [1, 2, 10, 20])

    def test_unsorted(self):
        mesh = mesh_combine([[2, 1], None, None], [[0], None, None], sort=False)
        self.assertEqual(mesh[0], [2, 1, 0])


class Test_MeshHintFromBox(unittest.TestCase):
    def setUp(self):
        self.csx = ContinuousStructure()
        self.metal = self.csx.AddMetal('metal')

    def test_basic_hint(self):
        box = self.metal.AddBox([0, 0, 0], [10, 5, 2])
        hint = mesh_hint_from_box(box, 'xyz')
        self.assertIsNotNone(hint)
        self.assertIn(0,  hint[0])
        self.assertIn(10, hint[0])
        self.assertIn(0,  hint[1])
        self.assertIn(5,  hint[1])
        self.assertIn(0,  hint[2])
        self.assertIn(2,  hint[2])

    def test_single_direction(self):
        box = self.metal.AddBox([0, 0, 0], [10, 5, 2])
        hint = mesh_hint_from_box(box, 'x')
        self.assertIsNotNone(hint[0])
        self.assertIsNone(hint[1])
        self.assertIsNone(hint[2])

    def test_two_directions(self):
        box = self.metal.AddBox([0, 0, 0], [10, 5, 2])
        hint = mesh_hint_from_box(box, 'xy')
        self.assertIsNotNone(hint[0])
        self.assertIsNotNone(hint[1])
        self.assertIsNone(hint[2])

    def test_flat_box_single_point(self):
        # z-flat box: start[z]==stop[z], only one hint in z
        box = self.metal.AddBox([0, 0, 3], [10, 5, 3])
        hint = mesh_hint_from_box(box, 'z')
        self.assertEqual(len(hint[2]), 1)
        self.assertAlmostEqual(hint[2][0], 3.0)

    def test_metal_edge_res(self):
        box = self.metal.AddBox([0, 0, 0], [10, 5, 2])
        hint = mesh_hint_from_box(box, 'x', metal_edge_res=1.0)
        # with metal_edge_res we get sub-cell refinement: 4 points per edge
        self.assertGreater(len(hint[0]), 2)

    def test_up_dir_only(self):
        box = self.metal.AddBox([0, 0, 0], [10, 5, 2])
        hint = mesh_hint_from_box(box, 'x', up_dir=True, down_dir=False)
        self.assertIn(10, hint[0])
        self.assertNotIn(0, hint[0])

    def test_down_dir_only(self):
        box = self.metal.AddBox([0, 0, 0], [10, 5, 2])
        hint = mesh_hint_from_box(box, 'x', up_dir=False, down_dir=True)
        self.assertIn(0, hint[0])
        self.assertNotIn(10, hint[0])

    def test_combine_with_existing_mesh(self):
        box = self.metal.AddBox([0, 0, 0], [10, 5, 2])
        existing = [[100.0], None, None]
        hint = mesh_hint_from_box(box, 'x', mesh=existing)
        self.assertIn(100.0, hint[0])
        self.assertIn(0.0,   hint[0])


class Test_MeshHintFromPolygon(unittest.TestCase):
    def setUp(self):
        self.csx = ContinuousStructure()
        self.metal = self.csx.AddMetal('metal')

    def test_polygon_xy_plane(self):
        poly = self.metal.AddPolygon([[20, 30, 30, 20], [0, 0, 5, 5]], 'z', 2.5)
        hint = mesh_hint_from_polygon(poly, 'xyz')
        self.assertEqual(hint[0], [20.0, 30.0])
        self.assertEqual(hint[1], [0.0, 5.0])
        self.assertEqual(hint[2], [2.5])

    def test_polygon_all_norm_dirs(self):
        # norm_dir='x': (y, z) plane; norm_dir='y': (z, x) plane
        poly_x = self.metal.AddPolygon([[1, 4, 4], [2, 2, 6]], 'x', 7.0)
        hint_x = mesh_hint_from_polygon(poly_x, 'xyz')
        self.assertEqual(hint_x, [[7.0], [1.0, 4.0], [2.0, 6.0]])

        poly_y = self.metal.AddPolygon([[3, 8, 8], [1, 1, 5]], 'y', -2.0)
        hint_y = mesh_hint_from_polygon(poly_y, 'xyz')
        self.assertEqual(hint_y, [[1.0, 5.0], [-2.0], [3.0, 8.0]])

    def test_polygon_subset_dirs(self):
        poly = self.metal.AddPolygon([[20, 30, 30, 20], [0, 0, 5, 5]], 'z', 0)
        hint = mesh_hint_from_polygon(poly, 'xy')
        self.assertEqual(hint[0], [20.0, 30.0])
        self.assertEqual(hint[1], [0.0, 5.0])
        self.assertIsNone(hint[2])

    def test_linpoly_positive_negative_and_zero_length(self):
        lp_pos = self.metal.AddLinPoly([[0, 10, 10, 0], [0, 0, 5, 5]], 'z', 1.0, 3.0)
        self.assertEqual(mesh_hint_from_polygon(lp_pos, 'xyz')[2], [1.0, 4.0])

        lp_neg = self.metal.AddLinPoly([[0, 10, 10, 0], [0, 0, 5, 5]], 'z', 4.0, -3.0)
        self.assertEqual(mesh_hint_from_polygon(lp_neg, 'xyz')[2], [1.0, 4.0])

        lp_zero = self.metal.AddLinPoly([[0, 10, 10, 0], [0, 0, 5, 5]], 'z', 1.0, 0.0)
        self.assertEqual(mesh_hint_from_polygon(lp_zero, 'xyz')[2], [1.0])

    def test_linpoly_up_down_dir(self):
        lp = self.metal.AddLinPoly([[0, 10, 10], [0, 0, 5]], 'z', 1.0, 3.0)
        self.assertEqual(mesh_hint_from_polygon(lp, 'xyz', down_dir=False), [[10.0], [5.0], [4.0]])
        self.assertEqual(mesh_hint_from_polygon(lp, 'xyz', up_dir=False), [[0.0], [0.0], [1.0]])

    def test_combine_with_existing_mesh(self):
        poly = self.metal.AddPolygon([[20, 30, 30, 20], [0, 0, 5, 5]], 'z', 0)
        existing = [[0.0, 10.0], None, None]
        hint = mesh_hint_from_polygon(poly, 'xy', mesh=existing)
        self.assertEqual(hint[0], [0.0, 10.0, 20.0, 30.0])
        self.assertEqual(hint[1], [0.0, 5.0])
        self.assertIsNone(hint[2])

    def test_polygon_curved_outline(self):
        theta = np.linspace(0, 2 * np.pi, 101)
        poly = self.metal.AddPolygon([10 * np.cos(theta), 10 * np.sin(theta)], 'z', 0)
        hint = mesh_hint_from_polygon(poly, 'xyz')
        self.assertEqual(len(hint[0]), 2)
        self.assertEqual(len(hint[1]), 2)
        np.testing.assert_allclose(hint[0], [-10.0, 10.0])
        np.testing.assert_allclose(hint[1], [-10.0, 10.0])
        self.assertEqual(hint[2], [0.0])

    def test_polygon_l_shape(self):
        poly = self.metal.AddPolygon([[0, 10, 10, 4, 4, 0], [0, 0, 3, 3, 8, 8]], 'z', 0)
        hint = mesh_hint_from_polygon(poly, 'xy')
        self.assertEqual(hint[0], [0.0, 4.0, 10.0])
        self.assertEqual(hint[1], [0.0, 3.0, 8.0])

    def test_metal_edge_res_warns(self):
        poly = self.metal.AddPolygon([[20, 30, 30, 20], [0, 0, 5, 5]], 'z', 0)
        with self.assertWarnsRegex(UserWarning, 'metal_edge_res.*Polygon.*metal') as warning:
            hint = mesh_hint_from_primitive(poly, 'xyz', metal_edge_res=1.0)
        self.assertEqual(warning.filename, __file__)   # the line of the script
        self.assertEqual(hint[0], [20.0, 30.0])
        self.assertEqual(hint[1], [0.0, 5.0])
        self.assertEqual(hint[2], [0.0])

    def test_cylindrical_mesh_warns(self):
        # x and y of a polygon are no r and alpha
        csx = ContinuousStructure(CoordSystem=1)
        poly = csx.AddMetal('metal').AddPolygon([[20, 30, 30, 20], [0, 0, 5, 5]], 'z', 0)
        fdtd = openEMS(CoordSystem=1)
        fdtd.SetCSX(csx)
        with self.assertWarnsRegex(UserWarning, 'Polygon.*cylindrical'):
            fdtd.AddEdges2Grid('all', primitives=poly)
        self.assertEqual([csx.GetGrid().GetQtyLines(n) for n in range(3)], [0, 0, 0])


class Test_MeshHintFromPrimitive(unittest.TestCase):
    def setUp(self):
        self.csx = ContinuousStructure()
        self.metal = self.csx.AddMetal('metal')

    def test_box_primitive(self):
        box = self.metal.AddBox([1, 2, 3], [4, 5, 6])
        hint = mesh_hint_from_primitive(box, 'xyz')
        self.assertIsNotNone(hint)

    def test_polygon_and_linpoly_add_edges_to_grid(self):
        box = self.metal.AddBox([0, 0, 0], [10, 5, 0])
        poly = self.metal.AddPolygon([[20, 30, 30, 20], [0, 0, 5, 5]], 'z', 0)
        linpoly = self.metal.AddLinPoly([[40, 50, 50, 40], [0, 0, 5, 5]], 'z', 1, 2)
        fdtd = openEMS()
        fdtd.SetCSX(self.csx)
        fdtd.AddEdges2Grid('xyz', primitives=[box, poly, linpoly])
        grid = self.csx.GetGrid()
        self.assertEqual(list(grid.GetLines('x')), [0.0, 10.0, 20.0, 30.0, 40.0, 50.0])
        self.assertEqual(list(grid.GetLines('y')), [0.0, 5.0])
        self.assertEqual(list(grid.GetLines('z')), [0.0, 1.0, 3.0])

    def test_unsupported_primitive_warns(self):
        # no lines without a word: the mesh would miss the edges
        sphere = self.metal.AddSphere([0, 0, 0], 5)
        rotpoly = self.metal.AddRotPoly([[1, 2, 2], [0, 0, 3]], 'x', 0, 'z', [0, np.pi])
        rotated = self.metal.AddBox([1, 2, 3], [4, 5, 6])
        rotated.AddTransform('RotateAxis', 'z', 30)
        moved = self.metal.AddPoint([1, 2, 3])
        moved.AddTransform('Translate', [3, 0, 0])
        moved_poly = self.metal.AddPolygon([[0, 1, 1], [0, 0, 1]], 'z', 0)
        moved_poly.AddTransform('Translate', [5, 0, 0])
        fdtd = openEMS()
        fdtd.SetCSX(self.csx)
        cases = (
            (sphere, 'Sphere.*metal'),
            (rotpoly, 'RotPoly.*metal'),
            (rotated, 'Box.*transform'),
            (moved, 'Point.*transform'),
            (moved_poly, 'Polygon.*transform'),
        )
        for prim, reason in cases:
            with self.subTest(reason), self.assertWarnsRegex(UserWarning, reason) as warning:
                fdtd.AddEdges2Grid('xyz', primitives=prim)
            self.assertEqual(warning.filename, __file__)   # the line of the script, not one in openEMS
        self.assertEqual([self.csx.GetGrid().GetQtyLines(n) for n in range(3)], [0, 0, 0])


class Test_MeshCombine(unittest.TestCase):
    def test_both_none(self):
        result = mesh_combine([None, None, None], [None, None, None])
        self.assertEqual(result, [None, None, None])

    def test_first_none(self):
        result = mesh_combine([None, None, None], [[1, 2], None, None])
        self.assertEqual(result[0], [1, 2])

    def test_second_none(self):
        result = mesh_combine([[1, 2], None, None], [None, None, None])
        self.assertEqual(result[0], [1, 2])

    def test_merge_sorted(self):
        result = mesh_combine([[3, 1], None, None], [[2, 4], None, None])
        self.assertEqual(result[0], [1, 2, 3, 4])


if __name__ == '__main__':
    unittest.main()
