/*
*	Copyright (C) 2026 Thorsten Liebig (Thorsten.Liebig@gmx.de)
*
*	This program is free software: you can redistribute it and/or modify
*	it under the terms of the GNU General Public License as published by
*	the Free Software Foundation, either version 3 of the License, or
*	(at your option) any later version.
*
*	This program is distributed in the hope that it will be useful,
*	but WITHOUT ANY WARRANTY; without even the implied warranty of
*	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*	GNU General Public License for more details.
*
*	You should have received a copy of the GNU General Public License
*	along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

/*
  Tests for tools/exact_predicates: the signs are exact, so the identities of a determinant hold
  also for points that are nearly or exactly collinear (coplanar), where plain floating point
  breaks them: swapping two points flips the sign, a cyclic shift keeps it, and exactly
  degenerate input gives zero.

  Build with -DOPENEMS_BUILD_TESTS=ON and run it through ctest. Exits non-zero and prints
  "FAIL: ..." per failed check.
*/

#include "tools/exact_predicates.h"

#include <iostream>
#include <random>

using namespace ExactPredicates;

static int failures = 0;

static void check(bool ok, const char* what)
{
	if (!ok)
	{
		++failures;
		std::cout << "FAIL: " << what << std::endl;
	}
}

int main()
{
	// an exact sum where every plain one loses the 1
	Expansion e(1e100);
	e.Add(1.0);
	e.Add(-1e100);
	check(e.Sign()==1, "expansion: 1e100 + 1 - 1e100 is positive");
	check(Difference(0.1, 0.1).Sign()==0, "expansion: x - x is zero");

	check(Orient2D(0, 0, 1, 0, 0, 1)==1, "orient2d: counter-clockwise");
	check(Orient2D(0, 0, 0, 1, 1, 0)==-1, "orient2d: clockwise");
	double a3[3] = {0, 0, 0}, b3[3] = {1, 0, 0}, c3[3] = {0, 1, 0}, d3[3] = {0.3, 0.2, 1};
	check(Orient3D(a3, b3, c3, d3)==-1, "orient3d: d on the side of the normal is negative");

	// points near a line and near a plane: the rounded points of an exact line or plane
	std::mt19937_64 rng(42);
	std::uniform_real_distribution<double> uni(-1, 1);
	int bad2 = 0, bad3 = 0, zero2 = 0;
	for (int i=0; i<20000; ++i)
	{
		double ax = uni(rng), ay = uni(rng), bx = uni(rng), by = uni(rng);
		double t = uni(rng)*3;
		double cx = ax + t*(bx-ax), cy = ay + t*(by-ay);
		int s = Orient2D(ax, ay, bx, by, cx, cy);
		bad2 += (Orient2D(bx, by, ax, ay, cx, cy)!=-s) || (Orient2D(bx, by, cx, cy, ax, ay)!=s) || (Orient2D(cx, cy, ax, ay, bx, by)!=s);
		// exactly on a line through the origin along an axis-aligned direction
		zero2 += (Orient2D(ax, 0, bx, 0, cx, 0)!=0);

		double A[3] = {uni(rng), uni(rng), uni(rng)}, B[3] = {uni(rng), uni(rng), uni(rng)}, C[3] = {uni(rng), uni(rng), uni(rng)};
		double p = uni(rng), q = uni(rng), D[3];
		for (int m=0; m<3; ++m)
			D[m] = A[m] + p*(B[m]-A[m]) + q*(C[m]-A[m]);
		int o = Orient3D(A, B, C, D);
		bad3 += (Orient3D(B, A, C, D)!=-o) || (Orient3D(B, C, A, D)!=o) || (Orient3D(A, C, B, D)!=-o);
	}
	check(bad2==0, "orient2d: antisymmetric and cyclic near a line");
	check(zero2==0, "orient2d: zero on a line");
	check(bad3==0, "orient3d: antisymmetric and cyclic near a plane");

	if (failures)
		std::cout << failures << " check(s) failed" << std::endl;
	else
		std::cout << "all checks passed" << std::endl;
	return failures ? 1 : 0;
}
