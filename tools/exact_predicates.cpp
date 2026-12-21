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

#include "exact_predicates.h"

#include <cfloat>
#include <cmath>

namespace ExactPredicates
{
namespace
{
const double s_eps = DBL_EPSILON/2;                      // 2^-53
const double s_ccwerr = (3.0 + 16.0*s_eps)*s_eps;        // Shewchuk's ccwerrboundA
const double s_o3derr = (7.0 + 56.0*s_eps)*s_eps;        // Shewchuk's o3derrboundA

// a + b = x + y exactly, |y| <= ulp(x)/2
inline void TwoSum(double a, double b, double& x, double& y)
{
	x = a + b;
	double bv = x - a;
	double av = x - bv;
	y = (a - av) + (b - bv);
}

// a * b = x + y exactly (fma rounds once)
inline void TwoProduct(double a, double b, double& x, double& y)
{
	x = a*b;
	y = std::fma(a, b, -x);
}
}

void Expansion::Add(double b)
{
	// Shewchuk's grow_expansion_zeroelim: the terms stay non-overlapping, in increasing magnitude
	std::vector<double> h;
	h.reserve(m_Terms.size()+1);
	double q = b;
	for (double e : m_Terms)
	{
		double qn, hh;
		TwoSum(q, e, qn, hh);
		q = qn;
		if (hh!=0)
			h.push_back(hh);
	}
	if ((q!=0) || h.empty())
		h.push_back(q);
	m_Terms.swap(h);
}

void Expansion::Add(const Expansion& e)
{
	for (double t : e.m_Terms)
		Add(t);
}

Expansion Expansion::Scaled(double b) const
{
	Expansion r;
	for (double t : m_Terms)
	{
		double x, y;
		TwoProduct(t, b, x, y);
		r.Add(y);
		r.Add(x);
	}
	return r;
}

Expansion Expansion::Times(const Expansion& e) const
{
	Expansion r;
	for (double t : e.m_Terms)
		r.Add(Scaled(t));
	return r;
}

int Expansion::Sign() const
{
	if (m_Terms.empty())
		return 0;
	double top = m_Terms.back();
	return (top>0) - (top<0);
}

Expansion Difference(double a, double b)
{
	double x, y;
	TwoSum(a, -b, x, y);
	Expansion e(y);
	e.Add(x);
	return e;
}

int Orient2D(double ax, double ay, double bx, double by, double cx, double cy)
{
	double detl = (bx-ax)*(cy-ay);
	double detr = (by-ay)*(cx-ax);
	double det = detl - detr;
	double bound = s_ccwerr*(std::fabs(detl) + std::fabs(detr));
	if (det>bound)
		return 1;
	if (-det>bound)
		return -1;
	if (bound==0)
		return 0;     // both products are exactly zero
	Expansion d = Difference(bx, ax).Times(Difference(cy, ay));
	d.Add(Difference(by, ay).Times(Difference(cx, ax)).Scaled(-1));
	return d.Sign();
}

int Orient3D(const double a[3], const double b[3], const double c[3], const double d[3])
{
	double adx = a[0]-d[0], ady = a[1]-d[1], adz = a[2]-d[2];
	double bdx = b[0]-d[0], bdy = b[1]-d[1], bdz = b[2]-d[2];
	double cdx = c[0]-d[0], cdy = c[1]-d[1], cdz = c[2]-d[2];
	double bdxcdy = bdx*cdy, cdxbdy = cdx*bdy;
	double cdxady = cdx*ady, adxcdy = adx*cdy;
	double adxbdy = adx*bdy, bdxady = bdx*ady;
	double det = adz*(bdxcdy-cdxbdy) + bdz*(cdxady-adxcdy) + cdz*(adxbdy-bdxady);
	double perm = (std::fabs(bdxcdy)+std::fabs(cdxbdy))*std::fabs(adz) + (std::fabs(cdxady)+std::fabs(adxcdy))*std::fabs(bdz)
				+ (std::fabs(adxbdy)+std::fabs(bdxady))*std::fabs(cdz);
	double bound = s_o3derr*perm;
	if (det>bound)
		return 1;
	if (-det>bound)
		return -1;
	if (perm==0)
		return 0;     // every term is exactly zero
	Expansion ADX = Difference(a[0], d[0]), ADY = Difference(a[1], d[1]), ADZ = Difference(a[2], d[2]);
	Expansion BDX = Difference(b[0], d[0]), BDY = Difference(b[1], d[1]), BDZ = Difference(b[2], d[2]);
	Expansion CDX = Difference(c[0], d[0]), CDY = Difference(c[1], d[1]), CDZ = Difference(c[2], d[2]);
	Expansion t = BDX.Times(CDY);
	t.Add(CDX.Times(BDY).Scaled(-1));
	Expansion r = ADZ.Times(t);
	t = CDX.Times(ADY);
	t.Add(ADX.Times(CDY).Scaled(-1));
	r.Add(BDZ.Times(t));
	t = ADX.Times(BDY);
	t.Add(BDX.Times(ADY).Scaled(-1));
	r.Add(CDZ.Times(t));
	return r.Sign();
}
}
