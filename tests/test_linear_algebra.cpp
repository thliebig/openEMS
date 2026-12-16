/*
*	Copyright (C) 2026 Roel Budé (roel.bude@proton.me)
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

#include "tools/linear_algebra.h"

#include <cmath>
#include <iostream>

static bool Close(const std::vector<double>& actual, const std::vector<double>& expected)
{
	if (actual.size()!=expected.size())
		return false;
	for (std::size_t i=0; i<actual.size(); ++i)
		if (!(std::abs(actual[i]-expected[i])<1e-12))
			return false;
	return true;
}

int main()
{
	using namespace LinearAlgebra;
	// Select the last and first columns. The residual is orthogonal to both.
	const std::vector<double> A = {1,0,1, 0,0,0, 0,1,1};
	const std::vector<double> b = {2,3,2};
	std::vector<double> z;
	if (!SolveLeastSquares(A, b, 3, {2,0}, z) || !Close(z, {2,1}))
	{
		std::cerr << "Wrong least-squares solution or column order\n";
		return 1;
	}
	if (SolveLeastSquares(A, b, 3, {0,1}, z))
	{
		std::cerr << "Accepted a zero column\n";
		return 1;
	}

	// Two distinct right-hand sides catch transposed output.
	std::vector<double> rhs = {4,7, 7,11};
	if (!SolvePositiveDefinite({2,1,1,3}, rhs, 2) || !Close(rhs, {1,2, 2,3}))
	{
		std::cerr << "Wrong positive definite solution\n";
		return 1;
	}
	if (SolvePositiveDefinite({1,2,2,1}, rhs, 2))
	{
		std::cerr << "Accepted an indefinite matrix\n";
		return 1;
	}
	return 0;
}
