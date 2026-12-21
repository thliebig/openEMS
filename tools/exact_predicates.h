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

#ifndef EXACT_PREDICATES_H
#define EXACT_PREDICATES_H

#include <vector>

//! On which side of a line or a plane is a point? Never wrong by rounding.
/*!
  The exact signs of geometric determinants of double coordinates ("predicates").
  A floating-point filter with Shewchuk's error bound decides almost every case; the rest is
  evaluated exactly as a sum of non-overlapping doubles (an expansion), with products split
  exactly by fma. A zero is exact, so that ties can be broken consistently by the caller.

  J. R. Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
  Predicates", Discrete & Computational Geometry 18 (1997) 305-363.
  */
namespace ExactPredicates
{
//! sign of (b-a) x (c-a): +1 if a, b, c run counter-clockwise
int Orient2D(double ax, double ay, double bx, double by, double cx, double cy);

//! sign of det[a-d; b-d; c-d]; with n = (b-a) x (c-a) this is the sign of -n.(d-a)
int Orient3D(const double a[3], const double b[3], const double c[3], const double d[3]);

//! An exact sum of doubles (non-overlapping, increasing magnitude)
class Expansion
{
public:
	Expansion() {}
	explicit Expansion(double v) {Add(v);}
	//! add a double exactly
	void Add(double v);
	//! add an expansion exactly
	void Add(const Expansion& e);
	//! the product with a double, exactly
	Expansion Scaled(double b) const;
	//! the product with an expansion, exactly
	Expansion Times(const Expansion& e) const;
	//! -1, 0 or +1
	int Sign() const;
protected:
	std::vector<double> m_Terms;
};

//! the difference a - b, exactly
Expansion Difference(double a, double b);
}

#endif // EXACT_PREDICATES_H
