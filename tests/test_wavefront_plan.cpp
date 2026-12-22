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
  Unit tests for Engine_WavefrontPlan (disjoint causal-pyramid merging,
  taint coverage, time-level stamp checker including tiny grids nx,ny,nz in
  {2, 3, 4}, and K=1 remainder substep) and for the K=2 2.5D wavefront
  signed-m march stencil with boundary clamping and CM_SKIP copy semantics.
*/

#include "FDTD/engine_plan.h"
#include "FDTD/gpu_backend_reference.h"
#include "FDTD/kernels/cell_update.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <vector>

static int fails = 0;
#define CHECK(cond, msg) do { if (!(cond)) { std::cout << "FAIL: " << msg << "\n"; ++fails; } } while (0)

static bool Overlap(const Engine_Box& a, const Engine_Box& b)
{
	for (int d=0; d<3; ++d)
		if ((a.stop[d]<=b.start[d]) || (b.stop[d]<=a.start[d]))
			return false;
	return true;
}

// Stamp-check Engine_WavefrontPlan:
// 1. All 2K-dilated input bases are pairwise disjoint.
// 2. Every cell reachable by Yee causal taint from any active box over K steps
//    is inside the union of pyramid cores.
// 3. Running each pyramid's SubstepBox(t = 0..K-1) in parallel (batching all
//    pyramids at substep t) advances every core cell to level K with every curl
//    neighbor at the exact required time level and zero cross-pyramid races.
// 4. Running the K=1 remainder substep (t = K-1, r = 0) advances every 1-step
//    tainted cell inside the union of cores with exact neighbor time levels.
static void CheckWavefrontPlan(const unsigned int N[3], unsigned int K, const std::vector<Engine_Box>& active, const std::string& what)
{
	const Engine_WavefrontPlan plan = Engine_WavefrontPlan::Build(N, K, active);
	const size_t cells = (size_t)N[0]*N[1]*N[2];
	auto idx = [&](unsigned int x, unsigned int y, unsigned int z) {return ((size_t)x*N[1] + y)*N[2] + z;};

	// 1. Pairwise disjointness of substep-0 read footprints (which contain all substeps)
	for (size_t i=0; i<plan.cores.size(); ++i)
	{
		Engine_Box bi0;
		for (int a=0; a<3; ++a)
		{
			bi0.start[a] = (plan.cores[i].start[a]>K) ? (plan.cores[i].start[a] - K) : 0;
			bi0.stop[a]  = std::min(N[a], plan.cores[i].stop[a] + K);
		}
		for (size_t j=i+1; j<plan.cores.size(); ++j)
		{
			Engine_Box bj0;
			for (int a=0; a<3; ++a)
			{
				bj0.start[a] = (plan.cores[j].start[a]>K) ? (plan.cores[j].start[a] - K) : 0;
				bj0.stop[a]  = std::min(N[a], plan.cores[j].stop[a] + K);
			}
			CHECK(!Overlap(bi0, bj0), what << ": pyramid bases " << i << " and " << j << " overlap");
		}
	}

	// 2. Exact Yee causal taint propagation over K timesteps
	std::vector<uint8_t> vtaint(cells, 0), itaint(cells, 0);
	std::vector<uint8_t> activeMask(cells, 0);
	for (const Engine_Box& e : active)
		for (unsigned int x=e.start[0]; x<std::min(e.stop[0], N[0]); ++x)
			for (unsigned int y=e.start[1]; y<std::min(e.stop[1], N[1]); ++y)
				for (unsigned int z=e.start[2]; z<std::min(e.stop[2], N[2]); ++z)
					activeMask[idx(x, y, z)] = 1;

	auto propagate_step = [&](std::vector<uint8_t>& vt, std::vector<uint8_t>& it) {
		// PRE/POST/APPLY hooks may touch V or I on activeMask
		for (size_t i=0; i<cells; ++i)
			if (activeMask[i])
			{
				vt[i] = 1;
				it[i] = 1;
			}
		// V^(t+1) reads V^(t)[p] and I^(t)[p, p-e_a]
		std::vector<uint8_t> nvt = vt;
		for (unsigned int x=0; x<N[0]; ++x)
			for (unsigned int y=0; y<N[1]; ++y)
				for (unsigned int z=0; z<N[2]; ++z)
				{
					const size_t i = idx(x, y, z);
					if (it[i] || (x>0 && it[idx(x-1, y, z)]) || (y>0 && it[idx(x, y-1, z)]) || (z>0 && it[idx(x, y, z-1)]))
						nvt[i] = 1;
				}
		vt.swap(nvt);
		for (size_t i=0; i<cells; ++i)
			if (activeMask[i])
				vt[i] = 1;
		// I^(t+1) reads I^(t)[p] and V^(t+1)[p, p+e_a]
		std::vector<uint8_t> nit = it;
		for (unsigned int x=0; x+1<N[0]; ++x)
			for (unsigned int y=0; y+1<N[1]; ++y)
				for (unsigned int z=0; z+1<N[2]; ++z)
				{
					const size_t i = idx(x, y, z);
					if (vt[i] || vt[idx(x+1, y, z)] || vt[idx(x, y+1, z)] || vt[idx(x, y, z+1)])
						nit[i] = 1;
				}
		it.swap(nit);
		for (size_t i=0; i<cells; ++i)
			if (activeMask[i])
				it[i] = 1;
	};

	std::vector<uint8_t> coreMask(cells, 0);
	for (const Engine_Box& c : plan.cores)
		for (unsigned int x=c.start[0]; x<c.stop[0]; ++x)
			for (unsigned int y=c.start[1]; y<c.stop[1]; ++y)
				for (unsigned int z=c.start[2]; z<c.stop[2]; ++z)
					coreMask[idx(x, y, z)] = 1;

	// Check 1-step taint coverage too (for K=1 remainder)
	std::vector<uint8_t> vt1(cells, 0), it1(cells, 0);
	propagate_step(vt1, it1);
	int missed1 = 0;
	for (size_t i=0; i<cells; ++i)
		if ((vt1[i] || it1[i]) && !coreMask[i])
			++missed1;
	CHECK(missed1==0, what << ": " << missed1 << " 1-step tainted cells outside pyramid cores");

	for (unsigned int t=0; t<K; ++t)
		propagate_step(vtaint, itaint);
	int missedK = 0;
	for (size_t i=0; i<cells; ++i)
		if ((vtaint[i] || itaint[i]) && !coreMask[i])
			++missedK;
	CHECK(missedK==0, what << ": " << missedK << " K-step tainted cells outside pyramid cores");

	// 3. Stamp-check batched pyramid substeps t = 0..K-1
	std::vector<int> vlev(cells, 0), ilev(cells, 0);
	int bad = 0;
	for (unsigned int t=0; t<K; ++t)
	{
		std::vector<int> owner(cells, -1);
		// Voltage substep across all disjoint pyramids
		for (size_t p=0; p<plan.cores.size(); ++p)
		{
			const Engine_Box bv = Engine_WavefrontPlan::SubstepBox(plan.cores[p], N, K, t, false);
			for (unsigned int x=bv.start[0]; x<bv.stop[0]; ++x)
				for (unsigned int y=bv.start[1]; y<bv.stop[1]; ++y)
					for (unsigned int z=bv.start[2]; z<bv.stop[2]; ++z)
					{
						const size_t i = idx(x, y, z);
						if ((owner[i]>=0) || (vlev[i]!=(int)t))
							++bad;
						owner[i] = (int)p;
						const unsigned int xm = (x>0) ? x-1 : 0;
						const unsigned int ym = (y>0) ? y-1 : 0;
						const unsigned int zm = (z>0) ? z-1 : 0;
						auto chkI = [&](unsigned int cx, unsigned int cy, unsigned int cz) {
							if ((cx+1<N[0]) && (cy+1<N[1]) && (cz+1<N[2]) && (ilev[idx(cx, cy, cz)]!=(int)t))
								++bad;
						};
						chkI(x, y, z);
						chkI(xm, y, z);
						chkI(x, ym, z);
						chkI(x, y, zm);
						vlev[i] = (int)t + 1;
					}
		}
		// Verify every active cell was updated in V substep
		for (size_t i=0; i<cells; ++i)
			if (activeMask[i] && (vlev[i]!=(int)t+1))
				++bad;

		owner.assign(cells, -1);
		// Current substep across all disjoint pyramids
		for (size_t p=0; p<plan.cores.size(); ++p)
		{
			const Engine_Box bi = Engine_WavefrontPlan::SubstepBox(plan.cores[p], N, K, t, true);
			for (unsigned int x=bi.start[0]; x<bi.stop[0]; ++x)
				for (unsigned int y=bi.start[1]; y<bi.stop[1]; ++y)
					for (unsigned int z=bi.start[2]; z<bi.stop[2]; ++z)
					{
						const size_t i = idx(x, y, z);
						if ((owner[i]>=0) || (ilev[i]!=(int)t))
							++bad;
						owner[i] = (int)p;
						if ((vlev[i]!=(int)t+1) || (vlev[idx(x+1, y, z)]!=(int)t+1)
						    || (vlev[idx(x, y+1, z)]!=(int)t+1) || (vlev[idx(x, y, z+1)]!=(int)t+1))
							++bad;
						ilev[i] = (int)t + 1;
					}
		}
	}
	for (unsigned int x=0; x<N[0]; ++x)
		for (unsigned int y=0; y<N[1]; ++y)
			for (unsigned int z=0; z<N[2]; ++z)
			{
				const size_t i = idx(x, y, z);
				if (!coreMask[i])
					continue;
				if (vlev[i]!=(int)K)
					++bad;
				if ((x+1<N[0]) && (y+1<N[1]) && (z+1<N[2]) && (ilev[i]!=(int)K))
					++bad;
			}
	CHECK(bad==0, what << ": " << bad << " pyramid stamp errors");
}

static void SetEnvStr(const char* name, const char* value)
{
#ifdef _WIN32
	_putenv_s(name, value ? value : "");
#else
	if (value && value[0]!='\0')
		setenv(name, value, 1);
	else
		unsetenv(name);
#endif
}

// Exercise production GPU_Backend_Reference::WavefrontStep(2), WavefrontStep(1), SwapWavefrontBuffers(),
// and ReleaseWavefront() bit-for-bit against flat UpdateVoltages()/UpdateCurrents() on tiny and odd grids.
static void CheckTileMarchBitIdent(unsigned int nx, unsigned int ny, unsigned int nz,
                                   unsigned int TZ, unsigned int TY, unsigned int XC)
{
	const size_t sN = (size_t)nx*ny*nz;
	GPU_CellModel model;
	model.numLines[0] = nx;
	model.numLines[1] = ny;
	model.numLines[2] = nz;

	for (int f=0; f<2; ++f)
	{
		GPU_CellModel::Field& F = model.field[f];
		// Pole 0: Lorentz (k_lor != 0); Pole 1: Debye
		F.poles.push_back({0.85f, 0.12f, 0.25f});
		F.poles.push_back({0.90f, 0.08f, 0.0f});

		// Combo 0: LOSSLESS3
		CM_Combo c0;
		std::memset(&c0, 0, sizeof(c0));
		c0.state = CM_LOSSLESS3;
		for (int n=0; n<3; ++n) { c0.cls[n] = CM_LOSSLESS; c0.m[n] = 0.25f + 0.03f*n + 0.01f*f; c0.vv[n] = 1.0f; }

		// Combo 1: UPML on all 3 components (3 floats)
		CM_Combo c1;
		std::memset(&c1, 0, sizeof(c1));
		c1.state = CM_STATE;
		for (int n=0; n<3; ++n)
		{
			c1.cls[n] = CM_UPML;
			c1.m[n] = 0.2f + 0.02f*n;
			c1.vv[n] = 0.92f;
			c1.c[n].uvv = 0.94f;
			c1.c[n].ufo = 0.45f;
			c1.c[n].ufn = 0.55f;
			c1.c[n].state = (uint16_t)n;
		}

		// Combo 2: DISP (comp 0 Lorentz [2 floats], comp 1 Debye [1 float], comp 2 LOSSY)
		CM_Combo c2;
		std::memset(&c2, 0, sizeof(c2));
		c2.state = CM_STATE;
		c2.cls[0] = CM_DISP; c2.m[0] = 0.18f; c2.vv[0] = 0.96f; c2.c[0].p0 = 0; c2.c[0].nl = 1; c2.c[0].nd = 0; c2.c[0].state = 0;
		c2.cls[1] = CM_DISP; c2.m[1] = 0.21f; c2.vv[1] = 0.95f; c2.c[1].p0 = 1; c2.c[1].nl = 0; c2.c[1].nd = 1; c2.c[1].solve = 0.88f; c2.c[1].state = 2;
		c2.cls[2] = CM_LOSSY; c2.m[2] = 0.19f; c2.vv[2] = 0.91f;

		// Combo 3: CM_SKIP on all 3 (last current line / inert gap)
		CM_Combo c3;
		std::memset(&c3, 0, sizeof(c3));
		for (int n=0; n<3; ++n) c3.cls[n] = CM_SKIP;

		// Combo 4: CM_ZERO on comp 0, CM_SKIP on comp 1, CM_LOSSLESS on comp 2
		CM_Combo c4;
		std::memset(&c4, 0, sizeof(c4));
		c4.cls[0] = CM_ZERO;
		c4.cls[1] = CM_SKIP;
		c4.cls[2] = CM_LOSSLESS; c4.m[2] = 0.22f; c4.vv[2] = 1.0f;

		F.combos = {c0, c1, c2, c3, c4};
		F.index.resize(sN);
		F.slot.assign(sN, UINT32_MAX);
		uint32_t ns = 0;
		for (unsigned int x=0; x<nx; ++x)
			for (unsigned int y=0; y<ny; ++y)
				for (unsigned int z=0; z<nz; ++z)
				{
					const size_t i = ((size_t)x*ny + y)*nz + z;
					uint32_t cid;
					if (f==1 && (x+1==nx || y+1==ny || z+1==nz))
						cid = 3;   // CM_SKIP on last current lines
					else if ((x+y+z)%7==0)
						cid = 1;   // UPML
					else if ((x+2*y+3*z)%11==0)
						cid = 2;   // DISP
					else if ((x+3*y+z)%13==0)
						cid = 4;   // ZERO + SKIP + LOSSLESS
					else
						cid = 0;   // LOSSLESS3
					F.index[i] = cid;
					if (F.combos[cid].state & CM_STATE)
						F.slot[i] = ns++;
				}
		F.numSlots = ns;
		F.slotFloats = 3;
		for (int n=0; n<3; ++n)
		{
			F.gxy[n].resize((size_t)nx*ny);
			for (size_t l=0; l<F.gxy[n].size(); ++l)
				F.gxy[n][l] = 0.9f + 0.01f*(float)(l%7) + 0.02f*n;
			F.gz[n].resize(nz);
			for (unsigned int z=0; z<nz; ++z)
				F.gz[n][z] = 0.85f + 0.02f*(float)(z%5) + 0.01f*n;
		}
	}

	GPU_Backend_Reference refFlat, refWF;
	CHECK(refFlat.Init(NULL, model), "GPU_Backend_Reference::Init(flat) failed");
	CHECK(refWF.Init(NULL, model), "GPU_Backend_Reference::Init(wf) failed");
	for (size_t i=0; i<3*sN; ++i)
	{
		const float v = 0.1f*(float)((int)(i%29) - 14);
		const float c = 0.1f*(float)((int)((i*3 + 7)%23) - 11);
		refFlat.DeviceField(false)[i] = v;
		refWF.DeviceField(false)[i]   = v;
		refFlat.DeviceField(true)[i]  = c;
		refWF.DeviceField(true)[i]    = c;
	}

	std::ostringstream tileEnv;
	tileEnv << TZ << ":" << TY << ":" << XC;
	SetEnvStr("OPENEMS_GPU_WAVEFRONT_TILE", tileEnv.str().c_str());
	GPU_WavefrontPlan plan;
	plan.k = 2;
	CHECK(refWF.PrepareWavefront(plan), "GPU_Backend_Reference::PrepareWavefront failed for tile " << tileEnv.str());
	SetEnvStr("OPENEMS_GPU_WAVEFRONT_TILE", NULL);

	const Engine_Box dom = {{0, 0, 0}, {nx, ny, nz}};
	auto stepFlat = [&](int steps) {
		for (int s=0; s<steps; ++s)
		{
			refFlat.UpdateVoltages(dom);
			refFlat.UpdateCurrents(dom);
		}
	};
	std::ostringstream what;
	what << "ref wavefront " << nx << "x" << ny << "x" << nz << " tile " << TZ << "x" << TY << "x" << XC;

	// 1) First K=2 step (populates UPML & DISP state from zero)
	stepFlat(2);
	refWF.WavefrontStep(2);
	refWF.SwapWavefrontBuffers();
	CHECK(std::memcmp(refFlat.DeviceField(false), refWF.DeviceField(false), 3*sN*sizeof(float))==0, what.str() << ": V mismatch after step 2");
	CHECK(std::memcmp(refFlat.DeviceField(true),  refWF.DeviceField(true),  3*sN*sizeof(float))==0, what.str() << ": I mismatch after step 2");

	// 2) Second K=2 step (exercises non-zero loaded/swapped UPML & DISP states across consecutive K=2 steps)
	stepFlat(2);
	refWF.WavefrontStep(2);
	refWF.SwapWavefrontBuffers();
	CHECK(std::memcmp(refFlat.DeviceField(false), refWF.DeviceField(false), 3*sN*sizeof(float))==0, what.str() << ": V mismatch after step 4");
	CHECK(std::memcmp(refFlat.DeviceField(true),  refWF.DeviceField(true),  3*sN*sizeof(float))==0, what.str() << ": I mismatch after step 4");

	// 3) Odd K=1 remainder step (leaves buffers swapped on an odd count) + ReleaseWavefront() copy-back check
	stepFlat(1);
	refWF.WavefrontStep(1);
	refWF.SwapWavefrontBuffers();
	refWF.ReleaseWavefront();
	CHECK(std::memcmp(refFlat.DeviceField(false), refWF.DeviceField(false), 3*sN*sizeof(float))==0, what.str() << ": V mismatch after K=1 + ReleaseWavefront");
	CHECK(std::memcmp(refFlat.DeviceField(true),  refWF.DeviceField(true),  3*sN*sizeof(float))==0, what.str() << ": I mismatch after K=1 + ReleaseWavefront");
}

//! Bit-identity check of cm_component_reg vs cm_component_value across all classes, MAX_CF (0, 1, 2), and 1-/2-float pole layouts
template <bool HAS_DISP, int MAX_CF>
void CheckRegClass2Step(const char* label, const CM_Combo& cb, const CM_Field& F_base,
                        const std::vector<float>& initState, float x0, float curl0, float curl1)
{
	std::vector<float> st_ref = initState;
	std::vector<float> st_wf = initState;
	std::vector<float> st_out(initState.size(), 0.0f);
	CM_Field Fref = F_base, Fwf = F_base;
	Fref.state = st_ref.empty() ? NULL : st_ref.data();
	Fwf.state = st_wf.empty() ? NULL : st_wf.data();

	// 2 steps via cm_component_value (reference)
	const float r1 = cm_component_value(cb, Fref, 0, 0, 1, x0, curl0, 0, true, Fref.state);
	const float r2 = cm_component_value(cb, Fref, 0, 0, 1, r1, curl1, 0, true, Fref.state);

	// 2 steps via cm_component_reg (LOAD=true, store=false -> LOAD=false, store=true)
	float s0 = 0.0f, s1 = 0.0f;
	const float w1 = cm_component_reg<HAS_DISP, MAX_CF, true>(cb, Fwf, 0, 0, 1, x0, curl0, 0, s0, s1, false, NULL);
	const float w2 = cm_component_reg<HAS_DISP, MAX_CF, false>(cb, Fwf, 0, 0, 1, w1, curl1, 0, s0, s1, true, st_out.empty() ? NULL : st_out.data());

	CHECK(std::memcmp(&r1, &w1, sizeof(float))==0, std::string(label) << ": step 1 mismatch");
	CHECK(std::memcmp(&r2, &w2, sizeof(float))==0, std::string(label) << ": step 2 mismatch");
	if (!st_ref.empty())
		CHECK(std::memcmp(st_ref.data(), st_out.data(), st_ref.size()*sizeof(float))==0, std::string(label) << ": state mismatch");
}

void CheckComponentRegAllClasses()
{
	std::vector<float> gxy(4, 1.15f), gz(4, 0.87f);
	std::vector<float> prof[5];
	for (int q=0; q<5; ++q)
		prof[q] = {0.9f - 0.05f*q, 0.88f - 0.04f*q, 0.85f - 0.03f*q, 0.82f - 0.02f*q};
	// poles: [0]=Drude, [1]=Drude2, [2]=Lorentz, [3]=Debye1, [4]=Debye2
	std::vector<CM_Pole> poles(5);
	poles[0] = {0.92f, 0.04f, 0.0f};
	poles[1] = {0.85f, 0.06f, 0.0f};
	poles[2] = {0.91f, 0.05f, 0.13f};
	poles[3] = {0.84f, 0.07f, 0.0f};
	poles[4] = {0.79f, 0.09f, 0.0f};

	CM_Field F{};
	F.numSlots = 1;
	F.poles = poles.data();
	for (int q=0; q<5; ++q) F.profile[q] = prof[q].data();
	for (int n=0; n<3; ++n) { F.gxy[n] = gxy.data(); F.gz[n] = gz.data(); }

	auto mk = [](uint8_t cls, uint8_t stateFlag, CM_Comp comp = CM_Comp{}) {
		CM_Combo cb{};
		cb.cls[0] = cls; cb.cls[1] = CM_SKIP; cb.cls[2] = CM_SKIP;
		cb.vv[0] = 0.93f;
		cb.m[0] = 0.41f;
		cb.state = stateFlag;
		cb.c[0] = comp;
		return cb;
	};

	const float x0 = 0.37f, c0 = -0.29f, c1 = 0.51f;
	// Stateless classes with MAX_CF = 0, 1, 2
	for (uint8_t cls : {uint8_t(CM_SKIP), uint8_t(CM_ZERO), uint8_t(CM_LOSSLESS), uint8_t(CM_LOSSY)})
	{
		CM_Combo cb = mk(cls, 0);
		CheckRegClass2Step<false, 0>("stateless cf=0", cb, F, {}, x0, c0, c1);
		CheckRegClass2Step<false, 1>("stateless cf=1", cb, F, {}, x0, c0, c1);
		CheckRegClass2Step<true,  2>("stateless cf=2", cb, F, {}, x0, c0, c1);
	}
	// CM_UPML and CM_UPML_PROFILE with MAX_CF = 1 and 2
	{
		CM_Comp u{}; u.uvv = 0.89f; u.ufo = 0.17f; u.ufn = 0.23f; u.state = 0;
		CM_Combo cb = mk(CM_UPML, CM_STATE, u);
		CheckRegClass2Step<false, 1>("upml cf=1", cb, F, {0.11f}, x0, c0, c1);
		CheckRegClass2Step<true,  2>("upml cf=2", cb, F, {0.11f}, x0, c0, c1);
	}
	{
		CM_Comp u{}; u.p0 = 1; u.state = 0;
		CM_Combo cb = mk(CM_UPML_PROFILE, CM_STATE, u);
		CheckRegClass2Step<false, 1>("upml_profile cf=1", cb, F, {-0.14f}, x0, c0, c1);
		CheckRegClass2Step<true,  2>("upml_profile cf=2", cb, F, {-0.14f}, x0, c0, c1);
	}
	// 1-float DISP: Drude (nl=1,nd=0) and Debye (nl=0,nd=1) with MAX_CF=1 and 2
	{
		CM_Comp c{}; c.p0 = 0; c.nl = 1; c.nd = 0; c.state = 0; c.solve = 1.0f;
		CM_Combo cb = mk(CM_DISP, CM_STATE, c);
		CheckRegClass2Step<true, 1>("drude1 cf=1", cb, F, {0.07f}, x0, c0, c1);
		CheckRegClass2Step<true, 2>("drude1 cf=2", cb, F, {0.07f}, x0, c0, c1);
	}
	{
		CM_Comp c{}; c.p0 = 3; c.nl = 0; c.nd = 1; c.state = 0; c.solve = 0.94f;
		CM_Combo cb = mk(CM_DISP, CM_STATE, c);
		CheckRegClass2Step<true, 1>("debye1 cf=1", cb, F, {-0.08f}, x0, c0, c1);
		CheckRegClass2Step<true, 2>("debye1 cf=2", cb, F, {-0.08f}, x0, c0, c1);
	}
	// 2-float DISP: Lorentz (nl=1,k_lor!=0), 2-pole Drude (nl=2,nd=0), Drude+Debye (nl=1,nd=1), 2-pole Debye (nl=0,nd=2)
	{
		CM_Comp c{}; c.p0 = 2; c.nl = 1; c.nd = 0; c.state = 0; c.solve = 1.0f;
		CheckRegClass2Step<true, 2>("lorentz1 cf=2", mk(CM_DISP, CM_STATE, c), F, {0.05f, -0.09f}, x0, c0, c1);
	}
	{
		CM_Comp c{}; c.p0 = 0; c.nl = 2; c.nd = 0; c.state = 0; c.solve = 1.0f;
		CheckRegClass2Step<true, 2>("drude2 cf=2", mk(CM_DISP, CM_STATE, c), F, {0.05f, -0.03f}, x0, c0, c1);
	}
	{
		// p0=1 -> P[0]=poles[1] (Drude), D[0]=poles[2] (used as Debye pole)
		CM_Comp c{}; c.p0 = 1; c.nl = 1; c.nd = 1; c.state = 0; c.solve = 0.91f;
		CheckRegClass2Step<true, 2>("drude_debye cf=2", mk(CM_DISP, CM_STATE, c), F, {0.04f, -0.06f}, x0, c0, c1);
	}
	{
		CM_Comp c{}; c.p0 = 3; c.nl = 0; c.nd = 2; c.state = 0; c.solve = 0.87f;
		CheckRegClass2Step<true, 2>("debye2 cf=2", mk(CM_DISP, CM_STATE, c), F, {0.09f, -0.12f}, x0, c0, c1);
	}
}

void CheckLargeMergePlan()
{
	// 1. Pathological case: 1 disjoint box at boxes[0] ahead of 10,000 connected port boxes
	const unsigned int N[3] = {200, 200, 20};
	std::vector<Engine_Box> boxes;
	boxes.reserve(10001);
	boxes.push_back({{0, 0, 0}, {1, 1, 1}});
	for (unsigned int x=50; x<150; ++x)
		for (unsigned int y=50; y<150; ++y)
			boxes.push_back({{x, y, 8}, {x+1, y+1, 12}});
	const Engine_WavefrontPlan plan = Engine_WavefrontPlan::Build(N, 2, std::move(boxes));
	CHECK(plan.cores.size()==2, "large merge: expected 2 disjoint pyramids, got " << plan.cores.size());

	// 2. Reverse-order interleaved multi-cluster merge (verifies sweep-line sort and multi-pass closure)
	std::vector<Engine_Box> rev;
	for (int x=160; x>=120; --x)
		for (int y=140; y>=100; --y)
			rev.push_back({{(unsigned int)x, (unsigned int)y, 4}, {(unsigned int)x+1, (unsigned int)y+1, 6}});
	for (int x=60; x>=20; --x)
		for (int y=60; y>=20; --y)
			rev.push_back({{(unsigned int)x, (unsigned int)y, 12}, {(unsigned int)x+1, (unsigned int)y+1, 14}});
	// Bridge touching only the low corner of the first cluster in reverse order
	rev.push_back({{116, 100, 4}, {117, 101, 5}});
	const Engine_WavefrontPlan planRev = Engine_WavefrontPlan::Build(N, 2, std::move(rev));
	CHECK(planRev.cores.size()==2, "reverse merge: expected 2 disjoint pyramids, got " << planRev.cores.size());

	// 3. Many scattered disjoint boxes (verifies sweep-line early break along x)
	const unsigned int Nwide[3] = {2000, 20, 20};
	std::vector<Engine_Box> scattered;
	for (unsigned int i=0; i<150; ++i)
		scattered.push_back({{i*12 + 2, 10, 10}, {i*12 + 3, 11, 11}});
	const Engine_WavefrontPlan planScat = Engine_WavefrontPlan::Build(Nwide, 2, std::move(scattered));
	CHECK(planScat.cores.size()==150, "scattered merge: expected 150 disjoint pyramids, got " << planScat.cores.size());
}

int main()
{
	// 1. Tiny grids (low and high walls coincide inside one pyramid) and medium grids
	const unsigned int grids[][3] = {{2, 2, 2}, {2, 3, 4}, {3, 2, 3}, {4, 4, 4}, {15, 13, 11}, {23, 19, 17}};
	for (const auto& N : grids)
		for (unsigned int K : {1u, 2u, 3u})
		{
			std::ostringstream base;
			base << N[0] << "x" << N[1] << "x" << N[2] << " K=" << K;
			// single corner at 0
			CheckWavefrontPlan(N, K, {{{0, 0, 0}, {1, 1, 1}}}, base.str() + " corner0");
			// single corner at N-1
			CheckWavefrontPlan(N, K, {{{N[0]-1, N[1]-1, N[2]-1}, {N[0], N[1], N[2]}}}, base.str() + " cornerN");
			// both opposite corners (merges on tiny grids, disjoint on larger grids)
			CheckWavefrontPlan(N, K, {{{0, 0, 0}, {1, 1, 1}}, {{N[0]-1, N[1]-1, N[2]-1}, {N[0], N[1], N[2]}}}, base.str() + " two_corners");
			// 3-line sheet (MUR_1ST_SA footprint)
			const unsigned int s0 = (N[0]>=3) ? (N[0] - 3) : 0;
			CheckWavefrontPlan(N, K, {{{s0, 0, 0}, {N[0], N[1], N[2]}}}, base.str() + " sheet3");
			// multiple interior scattered + merging boxes
			CheckWavefrontPlan(N, K, {
				{{N[0]/2, N[1]/2, N[2]/2}, {N[0]/2+1, N[1]/2+1, N[2]/2+1}},
				{{std::min(N[0]-1, N[0]/2+2), N[1]/2, N[2]/2}, {std::min(N[0], N[0]/2+3), N[1]/2+1, N[2]/2+1}},
				{{0, N[1]/2, 0}, {1, N[1]/2+1, 1}}
			}, base.str() + " scattered");
		}

	// 2. K=2 tile march bit-identity across tiny grids (2..5) and multi-tile grids
	const unsigned int mgrids[][3] = {{2, 2, 2}, {2, 3, 4}, {3, 4, 2}, {4, 4, 4}, {5, 7, 6}, {11, 9, 13}};
	const unsigned int tiles[][3] = {{4, 4, 1}, {5, 4, 2}, {6, 5, 3}, {8, 6, 4}};
	for (const auto& g : mgrids)
		for (const auto& t : tiles)
			CheckTileMarchBitIdent(g[0], g[1], g[2], t[0], t[1], t[2]);

	// 3. Exhaustive cm_component_reg bit-identity across all classes, MAX_CF, and 1-/2-float pole layouts
	CheckComponentRegAllClasses();

	// 4. Swap-and-pop merge scaling on 10,001 boxes
	CheckLargeMergePlan();

	if (fails==0)
		std::cout << "all Engine_WavefrontPlan checks passed\n";
	return fails ? 1 : 0;
}
