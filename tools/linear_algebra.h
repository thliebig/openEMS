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

#ifndef OPENEMS_LINEAR_ALGEBRA_H
#define OPENEMS_LINEAR_ALGEBRA_H

#include <cstddef>
#include <vector>

namespace LinearAlgebra
{
//! Minimize ||A(:,cols) z - b|| for a column-major matrix with m rows.
//! Return false if the selected columns cannot be solved independently.
bool SolveLeastSquares(const std::vector<double>& A, const std::vector<double>& b, int m,
                       const std::vector<int>& cols, std::vector<double>& z);
}

#endif
