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

/*
  Tests for the surface impedance of Operator_Ext_SurfaceImpedance
  (FDTD/extensions/surface_impedance.h), without a simulation:

  1. FaceImpedance() of a smooth face against its closed forms: the half
     space, (1+j) sqrt(pi f mu0 / sigma); a thick slab, which equals it; a thin
     slab, 2/(sigma t), half the sheet resistance per face.

  2. FaceImpedance() of the gradient roughness model (Rq the rms height)
     - Rq -> 0 and f -> 0 (skin depth >> Rq) give the smooth face,
     - against the published values for Rq = 1 um copper, read off the figures:
       G. Gold, K. Helmreich, "A Physical Surface Roughness Model and Its
       Applications", IEEE TMTT 65 (2017) 3720-3732: Re(Zs) about 0.47 Ohm at
       100 GHz (Fig. 18) and the effective conductivity sigma_eff, defined by
       Re(Zs) = sqrt(pi f mu0 / sigma_eff), about 9 / 6 / 4 / 2 MS/m at
       10 / 20 / 40 / 100 GHz (Fig. 16);
       B. Lomakin, G. Gold, K. Helmreich, "Analytical Waveguide Model Precisely
       Predicting Loss and Delay Including Surface Roughness", IEEE TMTT 66
       (2018) 2649-2662, Fig. 5: the WR10 loss of Rq = 1 um over smooth copper,
       about 4.9 .. 5.8 at 75 .. 110 GHz, which is Re(Zs)/Rs of the model.
     - Im(Zs) in the mean plane turns negative at high Rq/delta, the reason for
       the reference plane of the fit.

  3. NNLS() (C. L. Lawson, R. J. Hanson, "Solving Least Squares Problems",
     1974, ch. 23): a diagonal problem, an exact positive solution, and the
     optimality (KKT) conditions on a random problem.

  4. FitFace(): passive (all coefficients >= 0), the fitted Re(Zs) within 1.5 %
     (smooth) and 3 % (Rq 1 um) over the fitted band, recomputed here from the
     coefficients; no reference plane shift for a smooth face, and one within
     0 .. 4 Rq for a rough one.

  Run through ctest, see test_engine_plan.cpp. Exits non-zero and prints
  "FAIL: ..." per failed check.
*/

#include "FDTD/extensions/surface_impedance.h"

#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

using namespace SurfaceImpedance;
typedef std::complex<double> cplx;

static const double PI = 3.14159265358979323846;
static const double MU0 = 4e-7*PI;
static const double SIGMA_CU = 5.8e7;

static int g_failures = 0;

static void Check(const std::string& name, bool ok, const std::string& msg)
{
	if (ok)
		return;
	std::cerr << "FAIL: " << name << ": " << msg << std::endl;
	++g_failures;
}

static double RelErr(cplx a, cplx b)
{
	return std::abs(a-b)/std::abs(b);
}

static double Rs(double f, double sigma)
{
	return std::sqrt(PI*f*MU0/sigma);
}

static std::string Num(double v)
{
	return std::to_string(v);
}

static void TestSmooth()
{
	const double inf = std::numeric_limits<double>::infinity();
	for (double f : {1e6, 1e9, 1e11})
	{
		double rs = Rs(f, SIGMA_CU);
		double delta = std::sqrt(2/(2*PI*f*MU0*SIGMA_CU));
		cplx half_space(rs, rs);
		double e = RelErr(FaceImpedance(f, SIGMA_CU, inf, 0), half_space);
		Check("smooth half space", e<1e-12, "f " + Num(f) + ": rel. error " + Num(e));
		e = RelErr(FaceImpedance(f, SIGMA_CU, 100*delta, 0), half_space);
		Check("smooth thick slab", e<1e-9, "f " + Num(f) + ": rel. error " + Num(e));
		// coth(x) = 1/x + x/3 - ..., the relative error is |gamma t/2|^2/3 = (t/delta)^2/6
		double t = delta/100;
		e = RelErr(FaceImpedance(f, SIGMA_CU, t, 0), cplx(2/(SIGMA_CU*t), 0));
		Check("smooth thin slab", e<1e-3, "f " + Num(f) + ": rel. error " + Num(e));
	}
}

static void TestRough()
{
	const double inf = std::numeric_limits<double>::infinity();
	const double rq = 1e-6;

	// Rq -> 0: the smooth face
	for (double f : {1e8, 1e10})
	{
		double rs = Rs(f, SIGMA_CU);
		double e = RelErr(FaceImpedance(f, SIGMA_CU, inf, 1e-10), cplx(rs, rs));
		Check("rough Rq->0", e<0.01, "f " + Num(f) + ": rel. error " + Num(e));
	}
	// skin depth >> Rq: the smooth face (delta 21 um at 10 MHz)
	{
		double f = 1e7;
		double ratio = std::real(FaceImpedance(f, SIGMA_CU, inf, rq))/Rs(f, SIGMA_CU);
		Check("rough low frequency", std::fabs(ratio-1)<0.01, "Re(Zs)/Rs at 10 MHz = " + Num(ratio));
	}
	// a thick rough slab equals the rough half space
	{
		double f = 1e10;
		double e = RelErr(FaceImpedance(f, SIGMA_CU, 100e-6, rq), FaceImpedance(f, SIGMA_CU, inf, rq));
		Check("rough thick slab", e<1e-6, "rel. error " + Num(e));
	}

	// Gold & Helmreich 2017, Fig. 18: Re(Zs) at 100 GHz
	{
		double re = std::real(FaceImpedance(1e11, SIGMA_CU, inf, rq));
		Check("Gold 2017 Fig. 18", std::fabs(re/0.47-1)<0.05, "Re(Zs) at 100 GHz = " + Num(re) + " Ohm, published about 0.47 Ohm");
	}
	// Gold & Helmreich 2017, Fig. 16: sigma_eff, read off a log scale, so 15 %
	{
		const double f[] = {1e10, 2e10, 4e10, 1e11};
		const double pub[] = {9e6, 6e6, 4e6, 2e6};
		for (int i=0; i<4; ++i)
		{
			double re = std::real(FaceImpedance(f[i], SIGMA_CU, inf, rq));
			double s_eff = PI*f[i]*MU0/(re*re);
			Check("Gold 2017 Fig. 16", std::fabs(s_eff/pub[i]-1)<0.15,
				  "sigma_eff at " + Num(f[i]/1e9) + " GHz = " + Num(s_eff/1e6) + " MS/m, published about " + Num(pub[i]/1e6));
		}
	}
	// Lomakin et al. 2018, Fig. 5: the WR10 loss ratio of Rq 1 um
	for (double f : {75e9, 90e9, 110e9})
	{
		double ratio = std::real(FaceImpedance(f, SIGMA_CU, inf, rq))/Rs(f, SIGMA_CU);
		Check("Lomakin 2018 Fig. 5", ratio>4.9*0.95 && ratio<5.8*1.05,
			  "Re(Zs)/Rs at " + Num(f/1e9) + " GHz = " + Num(ratio) + ", published 4.9 .. 5.8 over 75 .. 110 GHz");
	}
	// Im(Zs) in the mean plane: positive at low frequency, negative at high Rq/delta
	{
		double im_lo = std::imag(FaceImpedance(1e9, SIGMA_CU, inf, rq));
		double im_hi = std::imag(FaceImpedance(1e10, SIGMA_CU, inf, rq));
		Check("rough Im(Zs) sign", im_lo>0 && im_hi<0,
			  "Im(Zs) = " + Num(im_lo) + " Ohm at 1 GHz, " + Num(im_hi) + " Ohm at 10 GHz, expected > 0 and < 0");
	}
}

// A x with A m x n column major
static std::vector<double> Mul(const std::vector<double>& A, const std::vector<double>& x, int m, int n)
{
	std::vector<double> y(m, 0.0);
	for (int j=0; j<n; ++j)
		for (int i=0; i<m; ++i)
			y[i] += A[i+j*m]*x[j];
	return y;
}

static void TestNNLS()
{
	// diagonal: the negative component is clipped
	{
		std::vector<double> A = {1,0,0, 0,1,0, 0,0,1}, b = {1,-2,3}, x;
		bool ok = NNLS(A, b, 3, 3, x);
		Check("NNLS diagonal", ok && std::fabs(x[0]-1)<1e-12 && x[1]==0 && std::fabs(x[2]-3)<1e-12,
			  ok ? "x = " + Num(x[0]) + ", " + Num(x[1]) + ", " + Num(x[2]) + ", expected 1, 0, 3" : "no solution");
	}
	std::mt19937 rng(1);
	std::uniform_real_distribution<double> u(-1, 1);
	const int m = 30, n = 8;
	std::vector<double> A(m*n);
	for (double& a : A)
		a = u(rng);
	// an exact positive solution is found
	{
		std::vector<double> xt(n), x;
		for (double& v : xt)
			v = 0.5 + 0.5*std::fabs(u(rng));
		bool ok = NNLS(A, Mul(A, xt, m, n), m, n, x);
		double e = 0;
		for (int j=0; ok && j<n; ++j)
			e = std::max(e, std::fabs(x[j]-xt[j]));
		Check("NNLS exact", ok && e<1e-9, ok ? "max. error " + Num(e) : "no solution");
	}
	// KKT: x >= 0, the gradient A'(b - A x) vanishes where x > 0 and is <= 0 where x = 0
	{
		std::vector<double> b(m), x;
		for (double& v : b)
			v = u(rng);
		bool ok = NNLS(A, b, m, n, x);
		Check("NNLS random", ok, "no solution");
		if (ok)
		{
			std::vector<double> r = Mul(A, x, m, n);
			for (int i=0; i<m; ++i)
				r[i] = b[i]-r[i];
			for (int j=0; j<n; ++j)
			{
				double g = 0;
				for (int i=0; i<m; ++i)
					g += A[i+j*m]*r[i];
				bool kkt = (x[j]>0) ? std::fabs(g)<1e-9 : (x[j]==0 && g<1e-9);
				Check("NNLS KKT", kkt, "x[" + Num(j) + "] = " + Num(x[j]) + ", gradient " + Num(g));
			}
		}
	}
}

// the fit as FitFace() returns it, against FaceImpedance() + j w mu0 d_ref, over f_max/1000 ... f_max
static void TestFit(const std::string& name, double t, double rq, double f_max, double max_err_re)
{
	const Fits fits = FitFace(SIGMA_CU, t, rq, f_max, CornerFrequencies(f_max, 8));
	GridErrors errors;
	errors.Add(fits);
	const Fit& fit = fits[errors.Best()];
	const auto& w_k = fit.w_k;
	if (fit.a.size()!=8 || w_k.size()!=fit.a.size())
	{
		Check(name, false, "the fit failed");
		return;
	}
	for (const Fit& candidate : fits)
		if (!candidate.a.empty())
			Check(name + " fixed reference plane", std::abs(candidate.d_ref-fits[0].d_ref)<1e-15, "grid changed d_ref");
	bool passive = fit.G>=0;
	for (double a : fit.a)
		passive &= (a>=0);
	Check(name + " passive", passive, "a negative coefficient");
	if (rq<=0)
		Check(name + " reference plane", fit.d_ref==0, "d_ref = " + Num(fit.d_ref) + " m for a smooth face");
	else
		Check(name + " reference plane", fit.d_ref>=0 && fit.d_ref<=4*rq+1e-15, "d_ref = " + Num(fit.d_ref/rq) + " Rq, expected 0 .. 4 Rq");

	double err = 0;
	for (int i=0; i<200; ++i)
	{
		double f = f_max/1000*std::pow(1000.0, i/199.0), w = 2*PI*f;
		cplx Y = fit.G;
		for (size_t k=0; k<fit.a.size(); ++k)
			Y += fit.a[k]/cplx(1, w/w_k[k]);
		cplx Zref = FaceImpedance(f, SIGMA_CU, t, rq) + cplx(0, w*MU0*fit.d_ref);
		err = std::max(err, std::fabs(std::real(1.0/Y)/std::real(Zref)-1));
	}
	Check(name + " Re(Zs)", err<max_err_re, "max. error of Re(Zs) " + Num(err*100) + " %, expected < " + Num(max_err_re*100) + " %");
	std::cout << "  " << name << ": d_ref " << fit.d_ref*1e6 << " um, max. error of Re(Zs) " << err*100 << " %" << std::endl;
}

// A corner sums admittances branch by branch. Both faces must meet the
// smooth-fit bound with the same poles, even if they prefer different grids.
static void TestCorner()
{
	const auto poles = CornerFrequencies(10e9, 8);
	const Fits thick = FitFace(SIGMA_CU, std::numeric_limits<double>::infinity(), 0, 10e9, poles);
	const Fits foil = FitFace(SIGMA_CU, 35e-6, 0, 10e9, poles);
	GridErrors errors;
	errors.Add(thick);
	errors.Add(foil);
	const int k = errors.Best();
	Check("corner poles", thick[k].w_k==foil[k].w_k, "different branch frequencies");
	Check("corner fit", errors.worst[k]<0.015, "common grid exceeds 1.5 %");

	const auto rough = FitConnectedFaces(SIGMA_CU, {18e-6, 100e-6}, 1e-6, 95e9, CornerFrequencies(95e9, 8));
	GridErrors shared;
	for (const Fits& face : rough)
		shared.Add(face);
	const int grid = shared.Best();
	Check("rough corner fit", shared.worst[grid]<0.03, "common grid exceeds 3 %");
	Check("rough corner plane", std::abs(rough[0][grid].d_ref-rough[1][grid].d_ref)<1e-15,
	      "different shifts at a shared edge");
}

int main()
{
	const double inf = std::numeric_limits<double>::infinity();
	TestSmooth();
	TestRough();
	TestNNLS();
	TestCorner();
	TestFit("fit smooth", inf, 0, 10e9, 0.015);
	TestFit("fit smooth 35 um", 35e-6, 0, 10e9, 0.015);
	TestFit("fit Rq 1 um", inf, 1e-6, 10e9, 0.03);
	TestFit("fit Rq 1 um 35 um", 35e-6, 1e-6, 10e9, 0.03);
	if (g_failures==0)
		std::cout << "test_surface_impedance: all checks passed" << std::endl;
	return g_failures ? 1 : 0;
}
