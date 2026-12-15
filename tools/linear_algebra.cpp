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

#include "linear_algebra.h"

#include <cmath>

namespace LinearAlgebra
{
bool SolveLeastSquares(const std::vector<double>& A, const std::vector<double>& b, int m,
                       const std::vector<int>& cols, std::vector<double>& z)
{
	if (m<=0 || b.size()!=std::size_t(m) || A.size()%m || cols.size()>b.size())
		return false;
	for (int col : cols)
		if (col<0 || std::size_t(col)>=A.size()/m)
			return false;
	int p = cols.size();
	std::vector<double> R(m*p);
	for (int j=0; j<p; ++j)
		for (int i=0; i<m; ++i)
			R[i+j*m] = A[i+cols[j]*m];
	std::vector<double> y(b);
	for (int k=0; k<p; ++k)
	{
		double norm = 0;
		for (int i=k; i<m; ++i)
			norm += R[i+k*m]*R[i+k*m];
		norm = std::sqrt(norm);
		if (norm==0)
			return false;
		double alpha = (R[k+k*m]>0) ? -norm : norm;
		std::vector<double> v(m, 0.0);
		for (int i=k; i<m; ++i)
			v[i] = R[i+k*m];
		v[k] -= alpha;
		double vnorm = 0;
		for (int i=k; i<m; ++i)
			vnorm += v[i]*v[i];
		if (vnorm==0)
			continue;
		for (int j=k; j<p; ++j)
		{
			double s = 0;
			for (int i=k; i<m; ++i)
				s += v[i]*R[i+j*m];
			s *= 2/vnorm;
			for (int i=k; i<m; ++i)
				R[i+j*m] -= s*v[i];
		}
		double s = 0;
		for (int i=k; i<m; ++i)
			s += v[i]*y[i];
		s *= 2/vnorm;
		for (int i=k; i<m; ++i)
			y[i] -= s*v[i];
	}
	z.assign(p, 0.0);
	for (int k=p-1; k>=0; --k)
	{
		double s = y[k];
		for (int j=k+1; j<p; ++j)
			s -= R[k+j*m]*z[j];
		if (R[k+k*m]==0)
			return false;
		z[k] = s/R[k+k*m];
	}
	return true;
}

bool SolvePositiveDefinite(std::vector<double> M, std::vector<double>& A, std::size_t m)
{
	if (m==0 || M.size()/m!=m || M.size()%m || A.size()!=M.size())
		return false;
	// Gauss-Jordan, M positive definite: no pivoting needed
	for (size_t c=0; c<m; ++c)
	{
		const double piv = M[c*m+c];
		if (!(piv>0) || !std::isfinite(piv))
			return false;
		for (size_t j=0; j<m; ++j)
		{
			M[c*m+j] /= piv;
			A[c*m+j] /= piv;
		}
		for (size_t r=0; r<m; ++r)
		{
			if ((r==c) || (M[r*m+c]==0))
				continue;
			double f = M[r*m+c];
			for (size_t j=0; j<m; ++j)
			{
				M[r*m+j] -= f*M[c*m+j];
				A[r*m+j] -= f*A[c*m+j];
			}
		}
	}
	return true;
}
}
