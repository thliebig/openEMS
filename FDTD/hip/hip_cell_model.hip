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

// The main updates on the cell model (GPU_Backend::Init()): the per-node body of
// FDTD/kernels/cell_update.h, one thread per node.

#include "hip/hip_runtime.h"
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

#include "hip_internal.h"
#include "FDTD/gpu_cell_model.h"
#include "tools/global.h"
#include "FDTD/engine_plan.h"
#include <algorithm>

template <typename Index>
__global__ void cm_voltages(float* __restrict__ V, const float* __restrict__ I, const Index* __restrict__ index, CM_Field F, HIP_GridDim N, CM_Box b)
{
	const unsigned int z = b.z0 + blockIdx.x*blockDim.x + threadIdx.x;
	const unsigned int y = b.y0 + blockIdx.y*blockDim.y + threadIdx.y;
	const unsigned int x = b.x0 + blockIdx.z;
	if ((z>=b.z1) || (y>=b.y1))
		return;
	cm_update_voltages<Index>(V, I, index, F, N.nx, N.ny, N.nz, x, y, z);
}

template <typename Index>
__global__ void cm_currents(float* __restrict__ I, const float* __restrict__ V, const Index* __restrict__ index, CM_Field F, HIP_GridDim N, CM_Box b)
{
	const unsigned int z = b.z0 + blockIdx.x*blockDim.x + threadIdx.x;
	const unsigned int y = b.y0 + blockIdx.y*blockDim.y + threadIdx.y;
	const unsigned int x = b.x0 + blockIdx.z;
	if ((z>=b.z1) || (y>=b.y1))
		return;
	cm_update_currents<Index>(I, V, index, F, N.nx, N.ny, N.nz, x, y, z);
}

// The fused step (GPU_Backend::PrepareFused()): the voltages and currents of a timestep in one pass, from the fields
// into the second buffers, swapped after it (the step reads only old values, so the tiles need no order). A block of
// TZ x TY threads walks through the XC lines of its chunk along x: the new voltages of line x+1, then the currents of
// line x from the new voltages of x (shared memory) and x+1 (registers). It owns (TZ-1) x (TY-1) nodes; its last
// thread along z and y computes the voltages next to them, and every thread those of the line after the chunk, which
// the neighbouring tiles own: the same values, without storing the state (cm_apply_component()). The new state of the
// voltages goes to a second buffer too: the neighbouring tiles read the old one. Only the owner computes a current, its
// state stays in place. The late currents are left for SeamUpdate(), after the hooks between the two updates.

//! Whether the current of node \a i waits for SeamUpdate()
__device__ __forceinline__ bool cm_is_late(const uint32_t* late, uint64_t i)
{
	return late && ((late[i>>5]>>(i&31)) & 1u);
}

//! The currents of node \a i at (x, y, z) from \a Iin into \a Iout, as cm_update_currents(), from the new voltages in shared
//! memory at \a s (component stride \a sc, the next node along y at +TZ, along z at +1) and of the next node along x, \a vx1 and
//! \a vx2 (the curls read no x component there).
//! The components written out, a constant n each: no array indexed at run time (local memory on a device)
template <typename Index, typename A>
__device__ __forceinline__ void cm_fused_currents(const float* __restrict__ Iin, float* __restrict__ Iout, const Index* __restrict__ index, const CM_Field& F,
                                                  const HIP_GridDim& N, unsigned int x, unsigned int y, unsigned int z, A i, A sN,
                                                  const float* s, unsigned int sc, unsigned int TZ, float vx1, float vx2, float* __restrict__ istate)
{
	const float o0 = s[0], o1 = s[sc], o2 = s[2*sc];
	const float c0 = o2 - s[2*sc + TZ] - o1 + s[sc + 1];
	const float c1 = o0 - s[1] - o2 + vx2;
	const float c2 = o1 - vx1 - o0 + s[TZ];
	const CM_Combo& cb = F.combos[index[i]];
	const A line = (A)x*N.ny + y;
	if (cb.state & CM_LOSSLESS3)
	{
		const float a0 = CM_FACTOR(cb, F, 0, line), a1 = CM_FACTOR(cb, F, 1, line), a2 = CM_FACTOR(cb, F, 2, line);
		Iout[i]      = Iin[i]      + a0*F.gz[0][z]*c0;
		Iout[sN+i]   = Iin[sN+i]   + a1*F.gz[1][z]*c1;
		Iout[2*sN+i] = Iin[2*sN+i] + a2*F.gz[2][z]*c2;
		return;
	}
	const uint32_t slot = (cb.state & CM_STATE) ? F.slot[i] : 0;
	Iout[i]      = cm_component_value(cb, F, 0, line, z, Iin[i], c0, slot, true, istate);
	Iout[sN+i]   = cm_component_value(cb, F, 1, line, z, Iin[sN+i], c1, slot, true, istate);
	Iout[2*sN+i] = cm_component_value(cb, F, 2, line, z, Iin[2*sN+i], c2, slot, true, istate);
}

template <typename Index, typename A>
__global__ void __launch_bounds__(512) cm_fused(const float* __restrict__ Vin, const float* __restrict__ Iin, float* __restrict__ Vout, float* __restrict__ Iout,
                                                const Index* __restrict__ iv, const Index* __restrict__ ii, CM_Field FV, CM_Field FI, HIP_GridDim N,
                                                unsigned int XC, const uint32_t* __restrict__ late, float* __restrict__ vstate, float* __restrict__ istate)
{
	extern __shared__ float sV[];   // [3][TY][TZ]: the new voltages of line x
	const unsigned int TZ = blockDim.x, TY = blockDim.y, tz = threadIdx.x, ty = threadIdx.y;
	const unsigned int z = blockIdx.x*(TZ-1) + tz, y = blockIdx.y*(TY-1) + ty;
	const unsigned int xs = blockIdx.z*XC, xe = min(xs+XC, N.nx);
	const bool in_grid = (z<N.nz) && (y<N.ny);
	const bool owner = in_grid && (tz+1<TZ) && (ty+1<TY);
	const A sy = N.nz, sx = (A)N.ny*N.nz, sN = (A)N.nx*sx;
	const unsigned int sc = TY*TZ;
	float* s = sV + ty*TZ + tz;
	// the new voltages of line x, stored if owned
	auto volt = [&](unsigned int x, float& v0, float& v1, float& v2) {
		v0 = v1 = v2 = 0;
		if (in_grid && (x<N.nx))
		{
			const bool own = owner && (x<xe);
			cm_voltage_values<Index, A>(Vin, Iin, iv, FV, N.nx, N.ny, N.nz, x, y, z, v0, v1, v2, own, vstate);
			if (own)
			{
				const A i = x*sx + y*sy + z;
				Vout[i] = v0;
				Vout[sN+i] = v1;
				Vout[2*sN+i] = v2;
			}
		}
	};
	float v0, v1, v2;
	volt(xs, v0, v1, v2);
	s[0] = v0;
	s[sc] = v1;
	s[2*sc] = v2;
	__syncthreads();
	for (unsigned int x=xs; x<xe; ++x)
	{
		volt(x+1, v0, v1, v2);
		if (owner)
		{
			const A i = x*sx + y*sy + z;
			if (!cm_is_late(late, i))
				cm_fused_currents<Index, A>(Iin, Iout, ii, FI, N, x, y, z, i, sN, s, sc, TZ, v1, v2, istate);
		}
		__syncthreads();
		s[0] = v0;
		s[sc] = v1;
		s[2*sc] = v2;
		__syncthreads();
	}
}

//! The late currents, after the hooks: in place in the old currents \a I, from the new voltages, then copied to \a Iout
template <typename Index>
__global__ void cm_late_currents(float* __restrict__ I, float* __restrict__ Iout, const float* __restrict__ V, const Index* __restrict__ index, CM_Field F,
                                 HIP_GridDim N, const uint64_t* __restrict__ list, uint64_t count)
{
	const uint64_t n = (uint64_t)blockIdx.x*blockDim.x + threadIdx.x;
	if (n>=count)
		return;
	const uint64_t i = list[n], sN = (uint64_t)N.nx*N.ny*N.nz;
	const unsigned int z = i%N.nz, y = (i/N.nz)%N.ny, x = i/((uint64_t)N.nz*N.ny);
	cm_update_currents<Index>(I, V, index, F, N.nx, N.ny, N.nz, x, y, z);
	Iout[i] = I[i];
	Iout[sN+i] = I[sN+i];
	Iout[2*sN+i] = I[2*sN+i];
}

static void HIP_HostScanState(const GPU_CellModel::Field& src, uint8_t& max_cf, bool& has_disp)
{
	uint8_t m = 0;
	for (const CM_Combo& cb : src.combos)
	{
		if (!(cb.state & CM_STATE))
			continue;
		for (int n=0; n<3; ++n)
		{
			const uint8_t cls = cb.cls[n];
			if ((cls==CM_UPML) || (cls==CM_UPML_PROFILE))
			{
				if (m<1u) m = 1u;
			}
			else if (cls==CM_DISP)
			{
				has_disp = true;
				const CM_Comp& c = cb.c[n];
				unsigned int f = c.nd;
				const CM_Pole* P = src.poles.data() + c.p0;
				for (unsigned int p=0; p<c.nl; ++p)
					f += (P[p].k_lor!=0.0f) ? 2u : 1u;
				if (f>m) m = (uint8_t)std::min(f, 255u);
			}
		}
	}
	max_cf = m;
}

bool GPU_Backend_HIP::Init(const Operator* op, const GPU_CellModel& m)
{
	if (!InitFields(op))
		return false;
	if ((m.numLines[0]!=d->dim.nx) || (m.numLines[1]!=d->dim.ny) || (m.numLines[2]!=d->dim.nz))
		return false;
	d->cm_index16 = m.Index16();
	d->cm_has_disp = false;
	size_t bytes = 0;
	for (int f=0; f<2; ++f)
	{
		const GPU_CellModel::Field& src = m.field[f];
		HIP_HostScanState(src, d->cm_max_cf[f], d->cm_has_disp);
		CM_Field& F = d->cm_field[f];
		if (d->cm_index16)
		{
			// converted in chunks, no host copy of the whole index
			const size_t n = src.index.size();
			uint16_t* dev = d->Alloc<uint16_t>(n);
			const size_t chunk = (size_t)1<<22;
			std::vector<uint16_t> part(std::min(n, chunk));
			for (size_t i=0; i<n; i+=chunk)
			{
				const size_t m = std::min(chunk, n-i);
				std::copy(src.index.begin()+i, src.index.begin()+i+m, part.begin());
				HIP_Check(hipMemcpy(dev+i, part.data(), m*sizeof(uint16_t), hipMemcpyHostToDevice), "hipMemcpy");
			}
			d->cm_index[f] = dev;
			bytes += n*2;
		}
		else
		{
			d->cm_index[f] = d->Alloc<uint32_t>(src.index.size(), src.index.data());
			bytes += src.index.size()*4;
		}
		F.combos = d->Alloc<CM_Combo>(src.combos.size(), src.combos.data());
		F.slot = d->Alloc<uint32_t>(src.slot.size(), src.slot.data());
		F.numSlots = src.numSlots;
		F.state = d->Alloc<float>(src.numSlots*src.slotFloats);   // zero
		d->cm_state_size[f] = src.numSlots*src.slotFloats;
		d->cm_slot_floats[f] = src.slotFloats;
		F.poles = d->Alloc<CM_Pole>(src.poles.size(), src.poles.data());
		for (int q=0; q<5; ++q)
			F.profile[q] = d->Alloc<float>(src.profile[q].size(), src.profile[q].data());
		for (int n=0; n<3; ++n)
		{
			F.gxy[n] = d->Alloc<float>(src.gxy[n].size(), src.gxy[n].data());
			F.gz[n] = d->Alloc<float>(src.gz[n].size(), src.gz[n].data());
		}
		bytes += src.combos.size()*sizeof(CM_Combo) + src.slot.size()*4 + src.numSlots*src.slotFloats*4;
		if (g_settings.GetVerboseLevel()>0)
			std::cout << "GPU_Backend_HIP: cell model, " << (f ? "currents" : "voltages") << ": " << src.combos.size() << " combinations, "
			          << src.numSlots << " state slots of " << src.slotFloats << " floats, " << src.poles.size() << " poles" << std::endl;
	}
	if (g_settings.GetVerboseLevel()>0)
		std::cout << "GPU_Backend_HIP: cell model on the device, " << bytes/1048576 << " MiB, " << (d->cm_index16 ? 16 : 32) << " bit node index" << std::endl;
	return true;
}

//! The main voltage or current update of the nodes of \a box
static void HIP_CM_Update(GPU_Backend_HIP::Impl* d, bool voltages, const Engine_Box& box)
{
	const HIP_GridDim N = d->dim;
	CM_Box all;
	if (!GPU_UpdateBox(box, N.nx, N.ny, N.nz, all))
		return;
	const unsigned int nz = all.z1-all.z0, ny = all.y1-all.y0;
	// a block per x line: in launches of at most max_grid_z lines, each from its first line b.x0
	for (unsigned int xa=all.x0; xa<all.x1; xa=(unsigned int)std::min<uint64_t>(all.x1, (uint64_t)xa + d->max_grid_z))
	{
		const unsigned int n = (unsigned int)std::min<uint64_t>(all.x1-xa, d->max_grid_z);
		CM_Box b = all;
		b.x0 = xa;
		b.x1 = xa+n;
		if (voltages)
		{
			if (d->cm_index16)
				HIP_Launch(d, "cm_voltages", cm_voltages<uint16_t>, nz, ny, n, d->volt, (const float*)d->curr, (const uint16_t*)d->cm_index[0], d->cm_field[0], N, b);
			else
				HIP_Launch(d, "cm_voltages", cm_voltages<uint32_t>, nz, ny, n, d->volt, (const float*)d->curr, (const uint32_t*)d->cm_index[0], d->cm_field[0], N, b);
		}
		else
		{
			if (d->cm_index16)
				HIP_Launch(d, "cm_currents", cm_currents<uint16_t>, nz, ny, n, d->curr, (const float*)d->volt, (const uint16_t*)d->cm_index[1], d->cm_field[1], N, b);
			else
				HIP_Launch(d, "cm_currents", cm_currents<uint32_t>, nz, ny, n, d->curr, (const float*)d->volt, (const uint32_t*)d->cm_index[1], d->cm_field[1], N, b);
		}
	}
}

void GPU_Backend_HIP::UpdateVoltages(const Engine_Box& box)
{
	HIP_CM_Update(d, true, box);
}

void GPU_Backend_HIP::UpdateCurrents(const Engine_Box& box)
{
	HIP_CM_Update(d, false, box);
}

bool GPU_Backend_HIP::PrepareFused(const std::vector<uint64_t>& late)
{
	Impl::Fused& f = d->fused;
	ReleaseFused();
	// as the fused step before the cell model had it: a wavefront along z, 8 rows, short chunks (8 lines: +3 %
	// over 4 on an RTX 3060)
	f.TZ = 32;
	f.TY = 8;
	f.XC = 8;
	if (const char* env = getenv("OPENEMS_HIP_FUSED"))   // TZ:TY:XC, for measurements
	{
		unsigned int v[3] = {0, 0, 0};
		if ((sscanf(env, "%u:%u:%u", &v[0], &v[1], &v[2])!=3) || (v[0]<2) || (v[1]<2) || (v[0]*v[1]>512) || (v[2]<1))
			throw std::invalid_argument("GPU_Backend_HIP: OPENEMS_HIP_FUSED must be TZ:TY:XC, TZ and TY at least 2, TZ*TY at most 512");
		f.TZ = v[0];
		f.TY = v[1];
		f.XC = v[2];
	}
	// one launch: a block per chunk of XC lines along x
	if ((d->dim.nx + f.XC - 1)/f.XC > d->max_grid_z)
	{
		if (g_settings.GetVerboseLevel()>0)
			std::cout << "GPU_Backend_HIP: no fused step: more chunks of " << f.XC << " x lines than a launch allows" << std::endl;
		return false;
	}
	// the second buffers: only a speed-up, without the memory the main updates stay separate. They
	// leave some memory free (256 MiB or 5 %), for what is allocated later (energy sums, snapshots)
	const size_t need = (2*3*d->numCells + d->cm_state_size[0])*sizeof(float) + (late.empty() ? 0 : d->numCells/8 + 8*late.size());
	size_t free_bytes = 0, total_bytes = 0;
	if ((hipMemGetInfo(&free_bytes, &total_bytes)==hipSuccess)
	    && (free_bytes < need + std::max<size_t>((size_t)256 << 20, total_bytes/20)))
	{
		if (g_settings.GetVerboseLevel()>0)
			std::cout << "GPU_Backend_HIP: no fused step: " << need/1048576 << " MiB for the second field buffers, "
			          << free_bytes/1048576 << " MiB free" << std::endl;
		return false;
	}
	(void)hipGetLastError();
	f.volt = d->TryAlloc<float>(3*d->numCells);
	f.curr = f.volt ? d->TryAlloc<float>(3*d->numCells) : NULL;
	f.vstate = f.curr ? d->TryAlloc<float>(std::max<size_t>(d->cm_state_size[0], 1)) : NULL;
	if (f.vstate==NULL)
	{
		ReleaseFused();
		if (g_settings.GetVerboseLevel()>0)
			std::cout << "GPU_Backend_HIP: no fused step: not enough device memory for the second field buffers" << std::endl;
		return false;
	}
	if (!late.empty())
	{
		std::vector<uint32_t> bits((d->numCells + 31)/32, 0);
		for (uint64_t n : late)
			bits[n>>5] |= 1u<<(n&31);
		f.late = d->Alloc<uint32_t>(bits.size(), bits.data());
		f.list = d->Alloc<uint64_t>(late.size(), late.data());
		f.count = late.size();
	}
	if (g_settings.GetVerboseLevel()>0)
		std::cout << "GPU_Backend_HIP: fused step, tiles of " << f.TZ-1 << "x" << f.TY-1 << " nodes (z, y), chunks of " << f.XC << " lines along x, "
		          << (2*3*d->numCells + d->cm_state_size[0])*sizeof(float)/1048576 << " MiB for the second field buffers" << std::endl;
	return true;
}

void GPU_Backend_HIP::ReleaseFused()
{
	Impl::Fused& f = d->fused;
	d->Free(f.volt);
	d->Free(f.curr);
	d->Free(f.vstate);
	d->Free(f.late);
	d->Free(f.list);
	f.volt = f.curr = f.vstate = NULL;
	f.late = NULL;
	f.list = NULL;
	f.count = 0;
}

template <typename Index, typename A>
static void HIP_LaunchFused(GPU_Backend_HIP::Impl* d)
{
	const GPU_Backend_HIP::Impl::Fused& f = d->fused;
	const HIP_GridDim N = d->dim;
	const dim3 block(f.TZ, f.TY, 1);
	const dim3 grid((N.nz + f.TZ - 2)/(f.TZ - 1), (N.ny + f.TY - 2)/(f.TY - 1), (N.nx + f.XC - 1)/f.XC);
	cm_fused<Index, A><<<grid, block, 3*f.TY*f.TZ*sizeof(float), d->Stream()>>>(d->volt, d->curr, f.volt, f.curr, (const Index*)d->cm_index[0],
	                                                                      (const Index*)d->cm_index[1], d->cm_field[0], d->cm_field[1], N, f.XC, f.late, f.vstate, d->cm_field[1].state);
}

void GPU_Backend_HIP::FusedUpdate()
{
	const bool timed = HIP_KernelTimes::Enabled();
	if (timed)
		HIP_KernelTimes::Begin(d->Stream());
	// the index arithmetic in 32 bit where all values of a field have such an index (fewer instructions)
	const bool a32 = 3*d->numCells <= UINT32_MAX;
	if (d->cm_index16)
		a32 ? HIP_LaunchFused<uint16_t, uint32_t>(d) : HIP_LaunchFused<uint16_t, uint64_t>(d);
	else
		a32 ? HIP_LaunchFused<uint32_t, uint32_t>(d) : HIP_LaunchFused<uint32_t, uint64_t>(d);
	d->CheckLaunch("cm_fused");
	if (timed)
		HIP_KernelTimes::End(d->Stream(), "cm_fused");
	// the new voltages for the hooks; the old currents stay until SeamUpdate(), the hooks between read them
	std::swap(d->volt, d->fused.volt);
	std::swap(d->cm_field[0].state, d->fused.vstate);
}

void GPU_Backend_HIP::SeamUpdate()
{
	Impl::Fused& f = d->fused;
	if (f.count)
	{
		if (d->cm_index16)
			HIP_Launch(d, "cm_late_currents", cm_late_currents<uint16_t>, f.count, 1, 1, d->curr, f.curr, (const float*)d->volt,
			           (const uint16_t*)d->cm_index[1], d->cm_field[1], d->dim, (const uint64_t*)f.list, (uint64_t)f.count);
		else
			HIP_Launch(d, "cm_late_currents", cm_late_currents<uint32_t>, f.count, 1, 1, d->curr, f.curr, (const float*)d->volt,
			           (const uint32_t*)d->cm_index[1], d->cm_field[1], d->dim, (const uint64_t*)f.list, (uint64_t)f.count);
	}
	std::swap(d->curr, f.curr);
}

// ----------------------------------------------------------------------------
// Portable 2.5D on-chip multi-timestep wavefront (K = 2, 1 cell/thread, stateless/uniform + stateful UPML/DISP)

__device__ __forceinline__ float cm_wf2_comp(const CM_Combo& cb, const CM_Field& F, int n, uint64_t line, unsigned int z, float x, float curl)
{
	const uint8_t cls = cb.cls[n];
	if (cls==CM_SKIP)
		return x;
	if (cls==CM_ZERO)
		return 0.0f;
	const float a = CM_FACTOR(cb, F, n, line);
	const float gf = F.gz[n][z];
	if (cls==CM_LOSSLESS)
		return x + a*gf*curl;
	return cb.vv[n]*x + a*gf*curl;
}

template <bool UNIFORM, typename Index>
__device__ __forceinline__ void cm_wf2_apply(const CM_Field& F, const Index* __restrict__ idx,
                                             float m0, float m1, float m2,
                                             uint64_t i, uint64_t line, unsigned int z,
                                             float x0, float x1, float x2,
                                             float c0, float c1, float c2,
                                             float& o0, float& o1, float& o2)
{
	if (UNIFORM)
	{
		const float a0 = m0*F.gxy[0][line];
		const float a1 = m1*F.gxy[1][line];
		const float a2 = m2*F.gxy[2][line];
		o0 = x0 + a0*F.gz[0][z]*c0;
		o1 = x1 + a1*F.gz[1][z]*c1;
		o2 = x2 + a2*F.gz[2][z]*c2;
		return;
	}
	const CM_Combo& cb = F.combos[idx[i]];
	if (cb.state & CM_LOSSLESS3)
	{
		const float a0 = CM_FACTOR(cb, F, 0, line);
		const float a1 = CM_FACTOR(cb, F, 1, line);
		const float a2 = CM_FACTOR(cb, F, 2, line);
		o0 = x0 + a0*F.gz[0][z]*c0;
		o1 = x1 + a1*F.gz[1][z]*c1;
		o2 = x2 + a2*F.gz[2][z]*c2;
		return;
	}
	o0 = cm_wf2_comp(cb, F, 0, line, z, x0, c0);
	o1 = cm_wf2_comp(cb, F, 1, line, z, x1, c1);
	o2 = cm_wf2_comp(cb, F, 2, line, z, x2, c2);
}

template <bool UNIFORM, unsigned int MAX_TH, unsigned int MIN_BLK, typename Index>
__global__ void __launch_bounds__(MAX_TH, MIN_BLK)
cm_wf2_kernel(const float* __restrict__ Vin, const float* __restrict__ Iin,
              float* __restrict__ Vout, float* __restrict__ Iout,
              const Index* __restrict__ iv, const Index* __restrict__ ii,
              CM_Field FV, CM_Field FI, HIP_GridDim N, unsigned int XC,
              const GPU_Backend_HIP::Impl::WFTile* __restrict__ tiles, uint32_t num_tiles)
{
	const uint32_t tid = blockIdx.x;
	if (tid>=num_tiles)
		return;
	const GPU_Backend_HIP::Impl::WFTile tile = tiles[tid];
	const unsigned int TZ = blockDim.x, TY = blockDim.y;
	const unsigned int tx = threadIdx.x, ty = threadIdx.y;
	const int xs = (int)tile.xs;
	const int xe = min(xs + (int)XC, (int)N.nx);
	const int y = (int)tile.ys - 1 + (int)ty;
	const int z = (int)tile.zs - 1 + (int)tx;
	const bool in_v1 = (y>=0) && (y<(int)N.ny) && (z>=0) && (z<(int)N.nz);
	const bool in_i1 = in_v1 && (tx + 1u < TZ) && (ty + 1u < TY);
	const bool in_v2 = in_v1 && (tx>=1u) && (tx + 1u < TZ) && (ty>=1u) && (ty + 1u < TY);
	const bool in_i2 = in_v2 && (tx + 2u < TZ) && (ty + 2u < TY);

	const uint64_t sy = (uint64_t)N.nz;
	const uint64_t sx = (uint64_t)N.ny*(uint64_t)N.nz;
	const uint64_t sN = (uint64_t)N.nx*sx;
	const uint64_t dy = (y>0) ? sy : (uint64_t)0;
	const uint64_t dz = (z>0) ? (uint64_t)1 : (uint64_t)0;

	extern __shared__ float smem[];
	const unsigned int s0 = ((TZ & 31u)==0u) ? (TZ + 1u) : TZ;
	const unsigned int sI_st = (((TZ - 1u) & 31u)==0u) ? TZ : (TZ - 1u);
	const unsigned int s1 = (((TZ - 2u) & 31u)==0u) ? (TZ - 1u) : (TZ - 2u);
	const unsigned int sc0 = TY*s0;
	const unsigned int scI = (TY - 1u)*sI_st;
	const unsigned int sc1 = (TY - 2u)*s1;
	float* sV0 = smem;
	float* sI  = sV0 + 3u*sc0;
	float* sV1 = sI  + 3u*scI;

	const unsigned int o0 = ty*s0 + tx;
	const unsigned int oI = ty*sI_st + tx;
	const unsigned int oI_ym = ((y>0) ? (ty - 1u) : ty)*sI_st + tx;
	const unsigned int oI_zm = ty*sI_st + ((z>0) ? (tx - 1u) : tx);
	const unsigned int o1 = (ty - 1u)*s1 + (tx - 1u);

	const int m_start = xs - 1;
	const int m_end = xe + 1;

	float ip0_0 = 0.0f, ip0_1 = 0.0f, ip0_2 = 0.0f;
	const int xp0 = m_start - 1;
	if (in_v1 && (xp0>=0) && (xp0<(int)N.nx))
	{
		const uint64_t idx0 = (uint64_t)xp0*sx + (uint64_t)y*sy + (uint64_t)z;
		ip0_0 = Iin[idx0];
		ip0_1 = Iin[sN + idx0];
		ip0_2 = Iin[2u*sN + idx0];
	}
	float ip1_0 = 0.0f, ip1_1 = 0.0f, ip1_2 = 0.0f;

	for (int m=m_start; m<=m_end; ++m)
	{
		// Stage 0: V^(1)[xv0] and I^(1)[xi0]
		const int xv0 = m;
		const int xi0 = m - 1;
		float v1_0 = 0.0f, v1_1 = 0.0f, v1_2 = 0.0f;
		float ic0 = 0.0f, ic1 = 0.0f, ic2 = 0.0f;
		if (in_v1 && (xv0>=0) && (xv0<(int)N.nx))
		{
			const uint64_t i = (uint64_t)xv0*sx + (uint64_t)y*sy + (uint64_t)z;
			const uint64_t line = (uint64_t)xv0*(uint64_t)N.ny + (uint64_t)y;
			ic0 = Iin[i];
			ic1 = Iin[sN + i];
			ic2 = Iin[2u*sN + i];
			const float iy_xm = (xv0>0) ? ip0_1 : ic1;
			const float iz_xm = (xv0>0) ? ip0_2 : ic2;
			const float c0 = ic2 - Iin[2u*sN + i - dy] - ic1 + Iin[sN + i - dz];
			const float c1 = ic0 - Iin[i - dz] - ic2 + iz_xm;
			const float c2 = ic1 - iy_xm - ic0 + Iin[i - dy];
			cm_wf2_apply<UNIFORM, Index>(FV, iv, tile.mv0, tile.mv1, tile.mv2, i, line, (unsigned int)z,
			                             Vin[i], Vin[sN + i], Vin[2u*sN + i], c0, c1, c2, v1_0, v1_1, v1_2);
		}
		float i1_0 = 0.0f, i1_1 = 0.0f, i1_2 = 0.0f;
		float vp0 = 0.0f, vp1 = 0.0f, vp2 = 0.0f;
		if ((m>m_start) && in_i1)
		{
			vp0 = sV0[o0];
			vp1 = sV0[sc0 + o0];
			vp2 = sV0[2u*sc0 + o0];
			if ((xi0>=0) && (xi0<(int)N.nx))
			{
				const uint64_t i = (uint64_t)xi0*sx + (uint64_t)y*sy + (uint64_t)z;
				const uint64_t line = (uint64_t)xi0*(uint64_t)N.ny + (uint64_t)y;
				const float c0 = vp2 - sV0[2u*sc0 + o0 + s0] - vp1 + sV0[sc0 + o0 + 1u];
				const float c1 = vp0 - sV0[o0 + 1u] - vp2 + v1_2;
				const float c2 = vp1 - v1_1 - vp0 + sV0[o0 + s0];
				cm_wf2_apply<UNIFORM, Index>(FI, ii, tile.mi0, tile.mi1, tile.mi2, i, line, (unsigned int)z,
				                             ip0_0, ip0_1, ip0_2, c0, c1, c2, i1_0, i1_1, i1_2);
			}
		}
		ip0_0 = ic0;
		ip0_1 = ic1;
		ip0_2 = ic2;

		__syncthreads();
		sV0[o0] = v1_0;
		sV0[sc0 + o0] = v1_1;
		sV0[2u*sc0 + o0] = v1_2;
		if ((tx + 1u < TZ) && (ty + 1u < TY))
		{
			sI[oI] = i1_0;
			sI[scI + oI] = i1_1;
			sI[2u*scI + oI] = i1_2;
		}
		__syncthreads();

		// Stage 1: V^(2)[xv1] and I^(2)[xi1]
		const int xv1 = m - 1;
		const int xi1 = m - 2;
		float v2_0 = 0.0f, v2_1 = 0.0f, v2_2 = 0.0f;
		float ix_c = 0.0f, iy_c = 0.0f, iz_c = 0.0f;
		if (in_v2)
		{
			ix_c = sI[oI];
			iy_c = sI[scI + oI];
			iz_c = sI[2u*scI + oI];
			if ((xv1>=xs) && (xv1<(int)N.nx))
			{
				const uint64_t i = (uint64_t)xv1*sx + (uint64_t)y*sy + (uint64_t)z;
				const uint64_t line = (uint64_t)xv1*(uint64_t)N.ny + (uint64_t)y;
				const float iy_xm = (xv1>0) ? ip1_1 : iy_c;
				const float iz_xm = (xv1>0) ? ip1_2 : iz_c;
				const float c0 = iz_c - sI[2u*scI + oI_ym] - iy_c + sI[scI + oI_zm];
				const float c1 = ix_c - sI[oI_zm] - iz_c + iz_xm;
				const float c2 = iy_c - iy_xm - ix_c + sI[oI_ym];
				cm_wf2_apply<UNIFORM, Index>(FV, iv, tile.mv0, tile.mv1, tile.mv2, i, line, (unsigned int)z,
				                             vp0, vp1, vp2, c0, c1, c2, v2_0, v2_1, v2_2);
				if (in_i2 && (xv1<xe))
				{
					Vout[i] = v2_0;
					Vout[sN + i] = v2_1;
					Vout[2u*sN + i] = v2_2;
				}
			}
			if ((xi1>=xs) && (xi1<xe) && in_i2)
			{
				const uint64_t i = (uint64_t)xi1*sx + (uint64_t)y*sy + (uint64_t)z;
				const uint64_t line = (uint64_t)xi1*(uint64_t)N.ny + (uint64_t)y;
				const float o_vx = sV1[o1];
				const float o_vy = sV1[sc1 + o1];
				const float o_vz = sV1[2u*sc1 + o1];
				const float c0 = o_vz - sV1[2u*sc1 + o1 + s1] - o_vy + sV1[sc1 + o1 + 1u];
				const float c1 = o_vx - sV1[o1 + 1u] - o_vz + v2_2;
				const float c2 = o_vy - v2_1 - o_vx + sV1[o1 + s1];
				float ni0, ni1, ni2;
				cm_wf2_apply<UNIFORM, Index>(FI, ii, tile.mi0, tile.mi1, tile.mi2, i, line, (unsigned int)z,
				                             ip1_0, ip1_1, ip1_2, c0, c1, c2, ni0, ni1, ni2);
				Iout[i] = ni0;
				Iout[sN + i] = ni1;
				Iout[2u*sN + i] = ni2;
			}
			ip1_0 = ix_c;
			ip1_1 = iy_c;
			ip1_2 = iz_c;
		}

		__syncthreads();
		if ((tx>=1u) && (tx + 1u < TZ) && (ty>=1u) && (ty + 1u < TY))
		{
			sV1[o1] = v2_0;
			sV1[sc1 + o1] = v2_1;
			sV1[2u*sc1 + o1] = v2_2;
		}
	}
}

template <bool HAS_DISP, int MAX_CF, typename Index>
__device__ __forceinline__ void cm_wf2_s0(const CM_Field& F, const Index* __restrict__ idx,
                                          uint64_t i, uint64_t line, unsigned int z,
                                          float x0, float x1, float x2,
                                          float c0, float c1, float c2,
                                          float& o0, float& o1, float& o2,
                                          float& s0_0, float& s0_1, float& s0_2,
                                          float& s1_0, float& s1_1, float& s1_2)
{
	const CM_Combo& cb = F.combos[idx[i]];
	if (cb.state & CM_LOSSLESS3)
	{
		const float a0 = CM_FACTOR(cb, F, 0, line);
		const float a1 = CM_FACTOR(cb, F, 1, line);
		const float a2 = CM_FACTOR(cb, F, 2, line);
		o0 = x0 + a0*F.gz[0][z]*c0;
		o1 = x1 + a1*F.gz[1][z]*c1;
		o2 = x2 + a2*F.gz[2][z]*c2;
		return;
	}
	const bool has_st = (MAX_CF>0) && ((cb.state & CM_STATE)!=0);
	const uint32_t slot = has_st ? F.slot[i] : 0u;
	o0 = cm_component_reg<HAS_DISP, MAX_CF, true>(cb, F, 0, line, z, x0, c0, slot, s0_0, s1_0, false, NULL);
	o1 = cm_component_reg<HAS_DISP, MAX_CF, true>(cb, F, 1, line, z, x1, c1, slot, s0_1, s1_1, false, NULL);
	o2 = cm_component_reg<HAS_DISP, MAX_CF, true>(cb, F, 2, line, z, x2, c2, slot, s0_2, s1_2, false, NULL);
}

template <bool HAS_DISP, int MAX_CF, typename Index>
__device__ __forceinline__ void cm_wf2_s1(const CM_Field& F, const Index* __restrict__ idx,
                                          uint64_t i, uint64_t line, unsigned int z,
                                          float x0, float x1, float x2,
                                          float c0, float c1, float c2,
                                          float& o0, float& o1, float& o2,
                                          float s0_0, float s0_1, float s0_2,
                                          float s1_0, float s1_1, float s1_2,
                                          bool store, float* __restrict__ sout)
{
	const CM_Combo& cb = F.combos[idx[i]];
	if (cb.state & CM_LOSSLESS3)
	{
		const float a0 = CM_FACTOR(cb, F, 0, line);
		const float a1 = CM_FACTOR(cb, F, 1, line);
		const float a2 = CM_FACTOR(cb, F, 2, line);
		o0 = x0 + a0*F.gz[0][z]*c0;
		o1 = x1 + a1*F.gz[1][z]*c1;
		o2 = x2 + a2*F.gz[2][z]*c2;
		return;
	}
	const bool has_st = (MAX_CF>0) && ((cb.state & CM_STATE)!=0);
	const uint32_t slot = has_st ? F.slot[i] : 0u;
	o0 = cm_component_reg<HAS_DISP, MAX_CF, false>(cb, F, 0, line, z, x0, c0, slot, s0_0, s1_0, store, sout);
	o1 = cm_component_reg<HAS_DISP, MAX_CF, false>(cb, F, 1, line, z, x1, c1, slot, s0_1, s1_1, store, sout);
	o2 = cm_component_reg<HAS_DISP, MAX_CF, false>(cb, F, 2, line, z, x2, c2, slot, s0_2, s1_2, store, sout);
}

template <bool HAS_DISP, int MAX_VF, int MAX_IF, unsigned int MAX_TH, unsigned int MIN_BLK, typename Index>
__global__ void __launch_bounds__(MAX_TH, MIN_BLK)
cm_wf2_stateful(const float* __restrict__ Vin, const float* __restrict__ Iin,
                float* __restrict__ Vout, float* __restrict__ Iout,
                const Index* __restrict__ iv, const Index* __restrict__ ii,
                CM_Field FV, CM_Field FI, float* __restrict__ vstate_out, float* __restrict__ istate_out,
                HIP_GridDim N, unsigned int XC,
                const GPU_Backend_HIP::Impl::WFTile* __restrict__ tiles, uint32_t num_tiles)
{
	const uint32_t tid = blockIdx.x;
	if (tid>=num_tiles)
		return;
	const GPU_Backend_HIP::Impl::WFTile tile = tiles[tid];
	const unsigned int TZ = blockDim.x, TY = blockDim.y;
	const unsigned int tx = threadIdx.x, ty = threadIdx.y;
	const int xs = (int)tile.xs;
	const int xe = min(xs + (int)XC, (int)N.nx);
	const int y = (int)tile.ys - 1 + (int)ty;
	const int z = (int)tile.zs - 1 + (int)tx;
	const bool in_v1 = (y>=0) && (y<(int)N.ny) && (z>=0) && (z<(int)N.nz);
	const bool in_i1 = in_v1 && (tx + 1u < TZ) && (ty + 1u < TY);
	const bool in_v2 = in_v1 && (tx>=1u) && (tx + 1u < TZ) && (ty>=1u) && (ty + 1u < TY);
	const bool in_i2 = in_v2 && (tx + 2u < TZ) && (ty + 2u < TY);

	const uint64_t sy = (uint64_t)N.nz;
	const uint64_t sx = (uint64_t)N.ny*(uint64_t)N.nz;
	const uint64_t sN = (uint64_t)N.nx*sx;
	const uint64_t dy = (y>0) ? sy : (uint64_t)0;
	const uint64_t dz = (z>0) ? (uint64_t)1 : (uint64_t)0;

	extern __shared__ float smem[];
	const unsigned int s0 = ((TZ & 31u)==0u) ? (TZ + 1u) : TZ;
	const unsigned int sI_st = (((TZ - 1u) & 31u)==0u) ? TZ : (TZ - 1u);
	const unsigned int s1 = (((TZ - 2u) & 31u)==0u) ? (TZ - 1u) : (TZ - 2u);
	const unsigned int sc0 = TY*s0;
	const unsigned int scI = (TY - 1u)*sI_st;
	const unsigned int sc1 = (TY - 2u)*s1;
	float* sV0 = smem;
	float* sI  = sV0 + 3u*sc0;
	float* sV1 = sI  + 3u*scI;

	const unsigned int o0 = ty*s0 + tx;
	const unsigned int oI = ty*sI_st + tx;
	const unsigned int oI_ym = ((y>0) ? (ty - 1u) : ty)*sI_st + tx;
	const unsigned int oI_zm = ty*sI_st + ((z>0) ? (tx - 1u) : tx);
	const unsigned int o1 = (ty - 1u)*s1 + (tx - 1u);

	const int m_start = xs - 1;
	const int m_end = xe + 1;

	float ip0_0 = 0.0f, ip0_1 = 0.0f, ip0_2 = 0.0f;
	const int xp0 = m_start - 1;
	if (in_v1 && (xp0>=0) && (xp0<(int)N.nx))
	{
		const uint64_t idx0 = (uint64_t)xp0*sx + (uint64_t)y*sy + (uint64_t)z;
		ip0_0 = Iin[idx0];
		ip0_1 = Iin[sN + idx0];
		ip0_2 = Iin[2u*sN + idx0];
	}
	float ip1_0 = 0.0f, ip1_1 = 0.0f, ip1_2 = 0.0f;

	float vp_s0_0 = 0.0f, vp_s0_1 = 0.0f, vp_s0_2 = 0.0f;
	float vp_s1_0 = 0.0f, vp_s1_1 = 0.0f, vp_s1_2 = 0.0f;
	float ip_s0_0 = 0.0f, ip_s0_1 = 0.0f, ip_s0_2 = 0.0f;
	float ip_s1_0 = 0.0f, ip_s1_1 = 0.0f, ip_s1_2 = 0.0f;

	for (int m=m_start; m<=m_end; ++m)
	{
		const int xv0 = m;
		const int xi0 = m - 1;
		float v1_0 = 0.0f, v1_1 = 0.0f, v1_2 = 0.0f;
		float ic0 = 0.0f, ic1 = 0.0f, ic2 = 0.0f;
		float v1_s0_0 = 0.0f, v1_s0_1 = 0.0f, v1_s0_2 = 0.0f;
		float v1_s1_0 = 0.0f, v1_s1_1 = 0.0f, v1_s1_2 = 0.0f;
		if (in_v1 && (xv0>=0) && (xv0<(int)N.nx))
		{
			const uint64_t i = (uint64_t)xv0*sx + (uint64_t)y*sy + (uint64_t)z;
			const uint64_t line = (uint64_t)xv0*(uint64_t)N.ny + (uint64_t)y;
			ic0 = Iin[i];
			ic1 = Iin[sN + i];
			ic2 = Iin[2u*sN + i];
			const float iy_xm = (xv0>0) ? ip0_1 : ic1;
			const float iz_xm = (xv0>0) ? ip0_2 : ic2;
			const float c0 = ic2 - Iin[2u*sN + i - dy] - ic1 + Iin[sN + i - dz];
			const float c1 = ic0 - Iin[i - dz] - ic2 + iz_xm;
			const float c2 = ic1 - iy_xm - ic0 + Iin[i - dy];
			cm_wf2_s0<HAS_DISP, MAX_VF, Index>(FV, iv, i, line, (unsigned int)z,
			                                   Vin[i], Vin[sN + i], Vin[2u*sN + i], c0, c1, c2,
			                                   v1_0, v1_1, v1_2,
			                                   v1_s0_0, v1_s0_1, v1_s0_2, v1_s1_0, v1_s1_1, v1_s1_2);
		}
		float i1_0 = 0.0f, i1_1 = 0.0f, i1_2 = 0.0f;
		float vp0 = 0.0f, vp1 = 0.0f, vp2 = 0.0f;
		float i1_s0_0 = 0.0f, i1_s0_1 = 0.0f, i1_s0_2 = 0.0f;
		float i1_s1_0 = 0.0f, i1_s1_1 = 0.0f, i1_s1_2 = 0.0f;
		if ((m>m_start) && in_i1)
		{
			vp0 = sV0[o0];
			vp1 = sV0[sc0 + o0];
			vp2 = sV0[2u*sc0 + o0];
			if ((xi0>=0) && (xi0<(int)N.nx))
			{
				const uint64_t i = (uint64_t)xi0*sx + (uint64_t)y*sy + (uint64_t)z;
				const uint64_t line = (uint64_t)xi0*(uint64_t)N.ny + (uint64_t)y;
				const float c0 = vp2 - sV0[2u*sc0 + o0 + s0] - vp1 + sV0[sc0 + o0 + 1u];
				const float c1 = vp0 - sV0[o0 + 1u] - vp2 + v1_2;
				const float c2 = vp1 - v1_1 - vp0 + sV0[o0 + s0];
				cm_wf2_s0<HAS_DISP, MAX_IF, Index>(FI, ii, i, line, (unsigned int)z,
				                                   ip0_0, ip0_1, ip0_2, c0, c1, c2,
				                                   i1_0, i1_1, i1_2,
				                                   i1_s0_0, i1_s0_1, i1_s0_2, i1_s1_0, i1_s1_1, i1_s1_2);
			}
		}
		ip0_0 = ic0;
		ip0_1 = ic1;
		ip0_2 = ic2;

		__syncthreads();
		sV0[o0] = v1_0;
		sV0[sc0 + o0] = v1_1;
		sV0[2u*sc0 + o0] = v1_2;
		if ((tx + 1u < TZ) && (ty + 1u < TY))
		{
			sI[oI] = i1_0;
			sI[scI + oI] = i1_1;
			sI[2u*scI + oI] = i1_2;
		}
		__syncthreads();

		const int xv1 = m - 1;
		const int xi1 = m - 2;
		float v2_0 = 0.0f, v2_1 = 0.0f, v2_2 = 0.0f;
		if (in_v2)
		{
			const float ix_c = sI[oI];
			const float iy_c = sI[scI + oI];
			const float iz_c = sI[2u*scI + oI];
			if ((xv1>=xs) && (xv1<(int)N.nx))
			{
				const uint64_t i = (uint64_t)xv1*sx + (uint64_t)y*sy + (uint64_t)z;
				const uint64_t line = (uint64_t)xv1*(uint64_t)N.ny + (uint64_t)y;
				const float iy_xm = (xv1>0) ? ip1_1 : iy_c;
				const float iz_xm = (xv1>0) ? ip1_2 : iz_c;
				const float c0 = iz_c - sI[2u*scI + oI_ym] - iy_c + sI[scI + oI_zm];
				const float c1 = ix_c - sI[oI_zm] - iz_c + iz_xm;
				const float c2 = iy_c - iy_xm - ix_c + sI[oI_ym];
				const bool own = in_i2 && (xv1<xe);
				cm_wf2_s1<HAS_DISP, MAX_VF, Index>(FV, iv, i, line, (unsigned int)z,
				                                   vp0, vp1, vp2, c0, c1, c2, v2_0, v2_1, v2_2,
				                                   vp_s0_0, vp_s0_1, vp_s0_2, vp_s1_0, vp_s1_1, vp_s1_2, own, vstate_out);
				if (own)
				{
					Vout[i] = v2_0;
					Vout[sN + i] = v2_1;
					Vout[2u*sN + i] = v2_2;
				}
			}
			if (MAX_VF>0)
			{
				vp_s0_0 = v1_s0_0; vp_s0_1 = v1_s0_1; vp_s0_2 = v1_s0_2;
				if (MAX_VF>=2) { vp_s1_0 = v1_s1_0; vp_s1_1 = v1_s1_1; vp_s1_2 = v1_s1_2; }
			}
			if (in_i2)
			{
				if ((xi1>=xs) && (xi1<xe))
				{
					const uint64_t i = (uint64_t)xi1*sx + (uint64_t)y*sy + (uint64_t)z;
					const uint64_t line = (uint64_t)xi1*(uint64_t)N.ny + (uint64_t)y;
					const float o_vx = sV1[o1];
					const float o_vy = sV1[sc1 + o1];
					const float o_vz = sV1[2u*sc1 + o1];
					const float c0 = o_vz - sV1[2u*sc1 + o1 + s1] - o_vy + sV1[sc1 + o1 + 1u];
					const float c1 = o_vx - sV1[o1 + 1u] - o_vz + v2_2;
					const float c2 = o_vy - v2_1 - o_vx + sV1[o1 + s1];
					float ni0, ni1, ni2;
					cm_wf2_s1<HAS_DISP, MAX_IF, Index>(FI, ii, i, line, (unsigned int)z,
					                                   ip1_0, ip1_1, ip1_2, c0, c1, c2, ni0, ni1, ni2,
					                                   ip_s0_0, ip_s0_1, ip_s0_2, ip_s1_0, ip_s1_1, ip_s1_2, true, istate_out);
					Iout[i] = ni0;
					Iout[sN + i] = ni1;
					Iout[2u*sN + i] = ni2;
				}
				if (MAX_IF>0)
				{
					ip_s0_0 = i1_s0_0; ip_s0_1 = i1_s0_1; ip_s0_2 = i1_s0_2;
					if (MAX_IF>=2) { ip_s1_0 = i1_s1_0; ip_s1_1 = i1_s1_1; ip_s1_2 = i1_s1_2; }
				}
			}
			ip1_0 = ix_c;
			ip1_1 = iy_c;
			ip1_2 = iz_c;
		}

		__syncthreads();
		if ((tx>=1u) && (tx + 1u < TZ) && (ty>=1u) && (ty + 1u < TY))
		{
			sV1[o1] = v2_0;
			sV1[sc1 + o1] = v2_1;
			sV1[2u*sc1 + o1] = v2_2;
		}
	}
}

template <typename Index>
__global__ void cm_wf2_classify(const Index* __restrict__ iv, const Index* __restrict__ ii,
                                CM_Field FV, CM_Field FI, HIP_GridDim N,
                                unsigned int WZ, unsigned int WY, unsigned int XC,
                                unsigned int nz_t, unsigned int ny_t, unsigned int nx_t,
                                uint8_t* __restrict__ out_class, GPU_Backend_HIP::Impl::WFTile* __restrict__ out_tiles)
{
	const uint32_t tid = blockIdx.x;
	const uint32_t total = nx_t*ny_t*nz_t;
	if (tid>=total)
		return;
	const unsigned int bz = tid % nz_t;
	const unsigned int by = (tid / nz_t) % ny_t;
	const unsigned int bx = tid / (nz_t*ny_t);
	const unsigned int xs = bx*XC, ys = by*WY, zs = bz*WZ;
	const unsigned int xe = min(xs + XC, N.nx), ye = min(ys + WY, N.ny), ze = min(zs + WZ, N.nz);
	// exact [-1, +2) index-read halo of K=2 wavefront tile
	const unsigned int x0 = (xs>1u) ? (xs - 1u) : 0u;
	const unsigned int y0 = (ys>1u) ? (ys - 1u) : 0u;
	const unsigned int z0 = (zs>1u) ? (zs - 1u) : 0u;
	const unsigned int x1 = min(N.nx, xe + 2u);
	const unsigned int y1 = min(N.ny, ye + 2u);
	const unsigned int z1 = min(N.nz, ze + 2u);

	const uint64_t sx = (uint64_t)N.ny*N.nz, sy = (uint64_t)N.nz;
	const uint64_t ref_idx = (uint64_t)x0*sx + (uint64_t)y0*sy + z0;
	const uint32_t ref_v = (uint32_t)iv[ref_idx];
	const uint32_t ref_i = (uint32_t)ii[ref_idx];

	__shared__ uint32_t s_stateful, s_not_unif;
	if (threadIdx.x==0)
	{
		s_stateful = 0;
		const bool ref_ok = ((FV.combos[ref_v].state & CM_LOSSLESS3)!=0) && ((FI.combos[ref_i].state & CM_LOSSLESS3)!=0);
		s_not_unif = ref_ok ? 0u : 1u;
	}
	__syncthreads();

	const uint64_t dx = x1 - x0, dy_ = y1 - y0, dz_ = z1 - z0;
	const uint64_t count = dx*dy_*dz_;
	uint32_t loc_stateful = 0, loc_not_unif = 0;
	for (uint64_t p=threadIdx.x; p<count; p+=blockDim.x)
	{
		const unsigned int z = z0 + (unsigned int)(p % dz_);
		const uint64_t q = p / dz_;
		const unsigned int y = y0 + (unsigned int)(q % dy_);
		const unsigned int x = x0 + (unsigned int)(q / dy_);
		const uint64_t i = (uint64_t)x*sx + (uint64_t)y*sy + z;
		const uint32_t cv = (uint32_t)iv[i];
		const uint32_t ci = (uint32_t)ii[i];
		if ((FV.combos[cv].state & CM_STATE) || (FI.combos[ci].state & CM_STATE))
			loc_stateful = 1;
		if ((cv!=ref_v) || (ci!=ref_i))
			loc_not_unif = 1;
	}
	if (loc_stateful) atomicOr(&s_stateful, 1u);
	if (loc_not_unif) atomicOr(&s_not_unif, 1u);
	__syncthreads();

	if (threadIdx.x==0)
	{
		GPU_Backend_HIP::Impl::WFTile t;
		t.xs = xs;
		t.ys = ys;
		t.zs = zs;
		if (s_stateful)
		{
			out_class[tid] = 2;
			t.mv0 = t.mv1 = t.mv2 = t.mi0 = t.mi1 = t.mi2 = 0.0f;
		}
		else if (!s_not_unif)
		{
			out_class[tid] = 0;
			const CM_Combo& cbv = FV.combos[ref_v];
			const CM_Combo& cbi = FI.combos[ref_i];
			t.mv0 = cbv.m[0]; t.mv1 = cbv.m[1]; t.mv2 = cbv.m[2];
			t.mi0 = cbi.m[0]; t.mi1 = cbi.m[1]; t.mi2 = cbi.m[2];
		}
		else
		{
			out_class[tid] = 1;
			t.mv0 = t.mv1 = t.mv2 = t.mi0 = t.mi1 = t.mi2 = 0.0f;
		}
		out_tiles[tid] = t;
	}
}

template <typename Index>
__global__ void cm_voltages_boxes(float* __restrict__ V, const float* __restrict__ I, const Index* __restrict__ index,
                                  CM_Field F, HIP_GridDim N, const GPU_Backend_HIP::Impl::WFBoxBlock* __restrict__ blocks, uint32_t count)
{
	const uint32_t bid = blockIdx.x;
	if (bid>=count)
		return;
	const GPU_Backend_HIP::Impl::WFBoxBlock b = blocks[bid];
	const unsigned int z = b.z0 + threadIdx.x;
	const unsigned int y = b.y0 + threadIdx.y;
	if ((z>=b.z1) || (y>=b.y1))
		return;
	cm_update_voltages<Index>(V, I, index, F, N.nx, N.ny, N.nz, b.x, y, z);
}

template <typename Index>
__global__ void cm_currents_boxes(float* __restrict__ I, const float* __restrict__ V, const Index* __restrict__ index,
                                  CM_Field F, HIP_GridDim N, const GPU_Backend_HIP::Impl::WFBoxBlock* __restrict__ blocks, uint32_t count)
{
	const uint32_t bid = blockIdx.x;
	if (bid>=count)
		return;
	const GPU_Backend_HIP::Impl::WFBoxBlock b = blocks[bid];
	const unsigned int z = b.z0 + threadIdx.x;
	const unsigned int y = b.y0 + threadIdx.y;
	if ((z>=b.z1) || (y>=b.y1))
		return;
	cm_update_currents<Index>(I, V, index, F, N.nx, N.ny, N.nz, b.x, y, z);
}

__global__ void cm_copy_boxes(const float* __restrict__ Vin, const float* __restrict__ Iin,
                              float* __restrict__ Vout, float* __restrict__ Iout,
                              const uint32_t* __restrict__ vslot, const float* __restrict__ vstate_in, float* __restrict__ vstate_out, uint64_t v_ns, unsigned int v_sf,
                              const uint32_t* __restrict__ islot, const float* __restrict__ istate_in, float* __restrict__ istate_out, uint64_t i_ns, unsigned int i_sf,
                              HIP_GridDim N, const GPU_Backend_HIP::Impl::WFBoxBlock* __restrict__ blocks, uint32_t count)
{
	const uint32_t bid = blockIdx.x;
	if (bid>=count)
		return;
	const GPU_Backend_HIP::Impl::WFBoxBlock b = blocks[bid];
	const unsigned int z = b.z0 + threadIdx.x;
	const unsigned int y = b.y0 + threadIdx.y;
	if ((z>=b.z1) || (y>=b.y1))
		return;
	const uint64_t sN = (uint64_t)N.nx*N.ny*N.nz;
	const uint64_t i = ((uint64_t)b.x*N.ny + y)*N.nz + z;
	Vout[i] = Vin[i];
	Vout[sN + i] = Vin[sN + i];
	Vout[2u*sN + i] = Vin[2u*sN + i];
	Iout[i] = Iin[i];
	Iout[sN + i] = Iin[sN + i];
	Iout[2u*sN + i] = Iin[2u*sN + i];
	if (vstate_out && vslot)
	{
		const uint32_t sv = vslot[i];
		if (sv!=UINT32_MAX)
			for (unsigned int j=0; j<v_sf; ++j)
				vstate_out[(uint64_t)j*v_ns + sv] = vstate_in[(uint64_t)j*v_ns + sv];
	}
	if (istate_out && islot)
	{
		const uint32_t si = islot[i];
		if (si!=UINT32_MAX)
			for (unsigned int j=0; j<i_sf; ++j)
				istate_out[(uint64_t)j*i_ns + si] = istate_in[(uint64_t)j*i_ns + si];
	}
}

static size_t WF2SharedBytes(unsigned int TZ, unsigned int TY)
{
	const unsigned int s0 = ((TZ & 31u)==0u) ? (TZ + 1u) : TZ;
	const unsigned int sI_st = (((TZ - 1u) & 31u)==0u) ? TZ : (TZ - 1u);
	const unsigned int s1 = (((TZ - 2u) & 31u)==0u) ? (TZ - 1u) : (TZ - 2u);
	return (size_t)3u*(TY*s0 + (TY - 1u)*sI_st + (TY - 2u)*s1)*sizeof(float);
}

static std::vector<GPU_Backend_HIP::Impl::WFBoxBlock> BuildBoxBlocks(const std::vector<Engine_Box>& boxes, unsigned int nx, unsigned int ny, unsigned int nz)
{
	std::vector<GPU_Backend_HIP::Impl::WFBoxBlock> out;
	for (const Engine_Box& eb : boxes)
	{
		CM_Box b;
		if (!GPU_UpdateBox(eb, nx, ny, nz, b))
			continue;
		for (uint32_t x=b.x0; x<b.x1; ++x)
			for (uint32_t y0=b.y0; y0<b.y1; y0+=8u)
				for (uint32_t z0=b.z0; z0<b.z1; z0+=32u)
					out.push_back({x, y0, std::min(y0 + 8u, b.y1), z0, std::min(z0 + 32u, b.z1)});
	}
	return out;
}

static unsigned int HIP_MaxKernelThreads(const void* fn)
{
	hipFuncAttributes attr;
	if (hipFuncGetAttributes(&attr, fn)!=hipSuccess)
	{
		(void)hipGetLastError();
		return 0u;
	}
	return (attr.maxThreadsPerBlock>0) ? (unsigned int)attr.maxThreadsPerBlock : 0u;
}

template <typename Index>
static unsigned int HIP_WF2MaxThreads(bool has_disp, uint8_t norm_vf, uint8_t norm_if)
{
	unsigned int m = HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_wf2_kernel<true, 512, 2, Index>));
	m = std::min(m, HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_wf2_kernel<false, 512, 2, Index>)));
	if ((norm_vf>0) || (norm_if>0))
	{
		unsigned int ms = 0;
		if (!has_disp && (norm_vf==1) && (norm_if==1))
			ms = HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_wf2_stateful<false, 1, 1, 448, 2, Index>));
		else if ((norm_vf==1) && (norm_if==1))
			ms = HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_wf2_stateful<true, 1, 1, (sizeof(Index)==2 ? 448u : 384u), 2, Index>));
		else if ((norm_vf==2) && (norm_if==0))
			ms = HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_wf2_stateful<true, 2, 0, 384, 2, Index>));
		else
			ms = HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_wf2_stateful<true, 2, 2, 512, 1, Index>));
		m = std::min(m, ms);
	}
	return m;
}

template <typename Index>
static bool HIP_CheckWFHelperKernels(bool a32, bool need_cls, bool need_vb, bool need_pyr)
{
	const void* fn_wf1 = a32 ? reinterpret_cast<const void*>(cm_fused<Index, uint32_t>)
	                         : reinterpret_cast<const void*>(cm_fused<Index, uint64_t>);
	if (HIP_MaxKernelThreads(fn_wf1) < 256u)
		return false;
	if (need_cls && (HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_wf2_classify<Index>)) < 256u))
		return false;
	if (need_vb && (HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_voltages_boxes<Index>)) < 256u))
		return false;
	if (need_pyr && ((HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_currents_boxes<Index>)) < 256u) ||
	                 (HIP_MaxKernelThreads(reinterpret_cast<const void*>(cm_copy_boxes)) < 256u)))
		return false;
	return true;
}

bool GPU_Backend_HIP::PrepareWavefront(const GPU_WavefrontPlan& plan)
{
	Impl::Wavefront& w = d->wf;
	ReleaseWavefront();
	if ((plan.k!=1) && (plan.k!=2))
		return false;
	// Host-side state check before any device allocation or classifier launch
	if ((plan.k==2) && ((d->cm_max_cf[0]>2u) || (d->cm_max_cf[1]>2u)))
	{
		if (g_settings.GetVerboseLevel()>0)
			std::cout << "GPU_Backend_HIP: no wavefront K=2: multi-pole dispersive component needs "
			          << (unsigned int)std::max(d->cm_max_cf[0], d->cm_max_cf[1]) << " state floats (>2)" << std::endl;
		return false;
	}
	uint8_t norm_vf = d->cm_max_cf[0], norm_if = d->cm_max_cf[1];
	if ((norm_vf>0) || (norm_if>0))
	{
		if ((norm_vf<=1) && (norm_if<=1))      { norm_vf = 1; norm_if = 1; }
		else if ((norm_vf<=2) && (norm_if==0)) { norm_vf = 2; norm_if = 0; }
		else                                   { norm_vf = 2; norm_if = 2; }
	}
	const unsigned int cu = ComputeUnits() ? ComputeUnits() : 32u;
	const size_t smem_limit = SharedMemBytes() ? SharedMemBytes() : (size_t)48*1024;
	int split_mode = -1;   // -1 auto, 0 force single launch, 1 force split
	if (plan.k==2)
	{
		if (const char* env = getenv("OPENEMS_GPU_WAVEFRONT_SPLIT"))
		{
			if (env[0]!='\0')
			{
				if (std::string(env)=="0")
					split_mode = 0;
				else if (std::string(env)=="1")
					split_mode = 1;
				else
					throw std::invalid_argument("GPU_Backend_HIP: OPENEMS_GPU_WAVEFRONT_SPLIT must be 0 or 1");
			}
		}
	}
	const bool a32 = 3*d->numCells <= UINT32_MAX;
	const bool need_vb = !plan.pyramids.empty() || !plan.extraVolt0.empty();
	const bool need_pyr = !plan.pyramids.empty();
	const bool helpers_ok = d->cm_index16 ? HIP_CheckWFHelperKernels<uint16_t>(a32, plan.k==2, need_vb, need_pyr)
	                                      : HIP_CheckWFHelperKernels<uint32_t>(a32, plan.k==2, need_vb, need_pyr);
	if (!helpers_ok)
	{
		if (g_settings.GetVerboseLevel()>0)
			std::cout << "GPU_Backend_HIP: no wavefront K=" << plan.k << ": helper kernel maxThreadsPerBlock < 256" << std::endl;
		return false;
	}
	w.K = plan.k;
	w.max_vf = norm_vf;
	w.max_if = norm_if;
	w.has_disp = d->cm_has_disp;
	if (plan.k==1)
	{
		w.TZ = 32;
		w.TY = 8;
		w.XC = 8;
		if ((size_t)3u*w.TY*w.TZ*sizeof(float) > smem_limit)
		{
			ReleaseWavefront();
			return false;
		}
	}
	else
	{
		const unsigned int rt_max_th = d->cm_index16 ? HIP_WF2MaxThreads<uint16_t>(d->cm_has_disp, norm_vf, norm_if)
		                                             : HIP_WF2MaxThreads<uint32_t>(d->cm_has_disp, norm_vf, norm_if);
		const bool disp1_32 = !d->cm_index16 && d->cm_has_disp && (norm_vf==1) && (norm_if==1);
		const unsigned int bound_max_th = ((norm_vf==2 && norm_if==0) || disp1_32) ? 384u : ((norm_vf==1 && norm_if==1) ? 448u : 512u);
		const unsigned int max_th = std::min(bound_max_th, rt_max_th);
		w.TZ = 32;
		w.TY = ((norm_vf==2 && norm_if==0) || disp1_32) ? 12u : ((norm_vf==1 && norm_if==1) ? 14u : 16u);
		w.XC = 25;
		const char* env = getenv("OPENEMS_GPU_WAVEFRONT_TILE");
		if (env && (env[0]!='\0'))
		{
			unsigned int v[3] = {0, 0, 0};
			int consumed = 0;
			if ((sscanf(env, "%u:%u:%u%n", &v[0], &v[1], &v[2], &consumed)!=3) || (env[consumed]!='\0') || (v[0]<4) || (v[1]<4) || (v[0]*v[1]>512) || (v[2]<1))
				throw std::invalid_argument("GPU_Backend_HIP: OPENEMS_GPU_WAVEFRONT_TILE must be TZ:TY:XC (TZ,TY>=4, TZ*TY<=512, XC>=1)");
			w.TZ = v[0];
			w.TY = v[1];
			w.XC = v[2];
		}
		else
		{
			if (w.TZ*w.TY > max_th)
				w.TY = max_th / w.TZ;
			while ((w.TY>=4u) && (WF2SharedBytes(w.TZ, w.TY) > smem_limit))
				--w.TY;
			if (w.TY>=4u)
			{
				// balanced XC across nx targeting >= 16*CU blocks while keeping XC in [8, 28]
				const unsigned int nz_t = (d->dim.nz + (w.TZ - 3u) - 1u)/(w.TZ - 3u);
				const unsigned int ny_t = (d->dim.ny + (w.TY - 3u) - 1u)/(w.TY - 3u);
				const unsigned int yz_t = nz_t*ny_t;
				const unsigned int target_nx = std::max(1u, (16u*cu + yz_t - 1u)/yz_t);
				const unsigned int min_nx = (d->dim.nx + 28u - 1u)/28u;
				const unsigned int max_nx = std::max(1u, d->dim.nx/8u);
				unsigned int nx_t = std::min(max_nx, std::max(target_nx, min_nx));
				w.XC = (d->dim.nx + nx_t - 1u)/nx_t;
				if ((d->dim.nx > w.XC) && ((d->dim.nx % w.XC)!=0u) && ((d->dim.nx % w.XC) < w.XC/2u))
				{
					nx_t = std::max(1u, d->dim.nx/w.XC);
					w.XC = (d->dim.nx + nx_t - 1u)/nx_t;
				}
			}
		}
		if ((w.TY<4u) || (w.TZ*w.TY > max_th) || (WF2SharedBytes(w.TZ, w.TY) > smem_limit))
		{
			if (g_settings.GetVerboseLevel()>0)
				std::cout << "GPU_Backend_HIP: no wavefront K=2: tile " << w.TZ << "x" << w.TY
				          << " exceeds limit (" << max_th << " threads, " << smem_limit << " B smem)" << std::endl;
			ReleaseWavefront();
			return false;
		}
	}

	const size_t need = (2*3*d->numCells + d->cm_state_size[0] + d->cm_state_size[1])*sizeof(float);
	size_t free_bytes = 0, total_bytes = 0;
	if ((hipMemGetInfo(&free_bytes, &total_bytes)==hipSuccess)
	    && (free_bytes < need + std::max<size_t>((size_t)256 << 20, total_bytes/20)))
	{
		if (g_settings.GetVerboseLevel()>0)
			std::cout << "GPU_Backend_HIP: no wavefront: " << need/1048576 << " MiB needed, " << free_bytes/1048576 << " MiB free" << std::endl;
		ReleaseWavefront();
		return false;
	}
	(void)hipGetLastError();
	w.volt = d->TryAlloc<float>(3*d->numCells);
	w.curr = w.volt ? d->TryAlloc<float>(3*d->numCells) : NULL;
	if (w.curr && (d->cm_state_size[0]>0))
		w.vstate = d->TryAllocInit<float>(d->cm_state_size[0]);
	if (w.curr && (d->cm_state_size[1]>0))
		w.istate = d->TryAllocInit<float>(d->cm_state_size[1]);
	if (!w.curr || ((d->cm_state_size[0]>0) && !w.vstate) || ((d->cm_state_size[1]>0) && !w.istate))
	{
		ReleaseWavefront();
		return false;
	}

	uint32_t total_tiles = 0, n_unif_raw = 0, n_stat_raw = 0, n_state_raw = 0;
	unsigned int WZ = 0, WY = 0;
	if (plan.k==2)
	{
		WZ = w.TZ - 3u;
		WY = w.TY - 3u;
		const unsigned int nz_t = (d->dim.nz + WZ - 1u)/WZ;
		const unsigned int ny_t = (d->dim.ny + WY - 1u)/WY;
		const unsigned int nx_t = (d->dim.nx + w.XC - 1u)/w.XC;
		total_tiles = nx_t*ny_t*nz_t;

		uint8_t* dev_cls = d->TryAlloc<uint8_t>(total_tiles);
		Impl::WFTile* dev_all = dev_cls ? d->TryAlloc<Impl::WFTile>(total_tiles) : NULL;
		if (!dev_all)
		{
			d->Free(dev_cls);
			ReleaseWavefront();
			return false;
		}
		if (d->cm_index16)
			cm_wf2_classify<uint16_t><<<total_tiles, 256, 0, d->Stream()>>>((const uint16_t*)d->cm_index[0], (const uint16_t*)d->cm_index[1],
			                                                                d->cm_field[0], d->cm_field[1], d->dim, WZ, WY, w.XC,
			                                                                nz_t, ny_t, nx_t, dev_cls, dev_all);
		else
			cm_wf2_classify<uint32_t><<<total_tiles, 256, 0, d->Stream()>>>((const uint32_t*)d->cm_index[0], (const uint32_t*)d->cm_index[1],
			                                                                d->cm_field[0], d->cm_field[1], d->dim, WZ, WY, w.XC,
			                                                                nz_t, ny_t, nx_t, dev_cls, dev_all);
		d->CheckLaunch("cm_wf2_classify");
		std::vector<uint8_t> h_cls(total_tiles);
		std::vector<Impl::WFTile> h_all(total_tiles);
		HIP_Check(hipMemcpyAsync(h_cls.data(), dev_cls, total_tiles*sizeof(uint8_t), hipMemcpyDeviceToHost, d->Stream()), "wf_cls");
		HIP_Check(hipMemcpyAsync(h_all.data(), dev_all, total_tiles*sizeof(Impl::WFTile), hipMemcpyDeviceToHost, d->Stream()), "wf_tiles");
		d->Flush();
		d->Free(dev_cls);
		d->Free(dev_all);

		for (uint32_t i=0; i<total_tiles; ++i)
		{
			if (h_cls[i]==0) ++n_unif_raw;
			else if (h_cls[i]==1) ++n_stat_raw;
			else ++n_state_raw;
		}
		const uint32_t min_blk = 2u*cu;
		std::vector<Impl::WFTile> unif, stat, state;
		if (n_state_raw>0)
		{
			const bool split_unif = (split_mode==1) ? (n_unif_raw>0)
			                      : ((split_mode!=0) && (n_unif_raw>=min_blk) && (n_unif_raw*10u>=total_tiles));
			const uint32_t n_stat_eff = n_stat_raw + (split_unif ? 0u : n_unif_raw);
			const bool split_stat = (split_mode==1) ? (n_stat_eff>0)
			                      : ((split_mode!=0) && (n_stat_eff>=min_blk) && (n_stat_eff*10u>=total_tiles));
			for (uint32_t i=0; i<total_tiles; ++i)
			{
				if ((h_cls[i]==0) && split_unif)
					unif.push_back(h_all[i]);
				else if ((h_cls[i]!=2) && split_stat)
					stat.push_back(h_all[i]);
				else
					state.push_back(h_all[i]);
			}
		}
		else
		{
			const bool split_unif = (split_mode==1) ? (n_unif_raw>0)
			                      : ((split_mode!=0) && (n_unif_raw>0) && (n_stat_raw>0) && (n_unif_raw>=min_blk) && (n_stat_raw>=min_blk) && (n_unif_raw*5u>=total_tiles));
			for (uint32_t i=0; i<total_tiles; ++i)
				((split_unif && (h_cls[i]==0)) ? unif : stat).push_back(h_all[i]);
		}
		if (!unif.empty())
		{
			w.uniform_tiles = d->TryAllocInit<Impl::WFTile>(unif.size(), unif.data());
			if (!w.uniform_tiles) { ReleaseWavefront(); return false; }
			w.num_uniform = (uint32_t)unif.size();
		}
		if (!stat.empty())
		{
			w.stateless_tiles = d->TryAllocInit<Impl::WFTile>(stat.size(), stat.data());
			if (!w.stateless_tiles) { ReleaseWavefront(); return false; }
			w.num_stateless = (uint32_t)stat.size();
		}
		if (!state.empty())
		{
			w.stateful_tiles = d->TryAllocInit<Impl::WFTile>(state.size(), state.data());
			if (!w.stateful_tiles) { ReleaseWavefront(); return false; }
			w.num_stateful = (uint32_t)state.size();
		}
	}

	// Precompute batched multi-box block tables for all K pyramid substeps, read-only probes, and core copies
	w.pyr_v.assign(w.K, NULL);
	w.pyr_i.assign(w.K, NULL);
	w.pyr_v_count.assign(w.K, 0);
	w.pyr_i_count.assign(w.K, 0);
	if (!plan.pyramids.empty() || !plan.extraVolt0.empty())
	{
		const unsigned int lim[3] = {d->dim.nx, d->dim.ny, d->dim.nz};
		for (unsigned int t=0; t<w.K; ++t)
		{
			std::vector<Engine_Box> bv_list, bi_list;
			bv_list.reserve(plan.pyramids.size() + ((t==0) ? plan.extraVolt0.size() : 0));
			bi_list.reserve(plan.pyramids.size());
			for (const Engine_Box& core : plan.pyramids)
			{
				const Engine_Box bv = Engine_WavefrontPlan::SubstepBox(core, lim, w.K, t, false);
				const Engine_Box bi = Engine_WavefrontPlan::SubstepBox(core, lim, w.K, t, true);
				if (!bv.Empty()) bv_list.push_back(bv);
				if (!bi.Empty()) bi_list.push_back(bi);
			}
			if ((t==0) && !plan.extraVolt0.empty())
				bv_list.insert(bv_list.end(), plan.extraVolt0.begin(), plan.extraVolt0.end());
			std::vector<Impl::WFBoxBlock> vb = BuildBoxBlocks(bv_list, d->dim.nx, d->dim.ny, d->dim.nz);
			std::vector<Impl::WFBoxBlock> ib = BuildBoxBlocks(bi_list, d->dim.nx, d->dim.ny, d->dim.nz);
			if (!vb.empty())
			{
				w.pyr_v[t] = d->TryAllocInit<Impl::WFBoxBlock>(vb.size(), vb.data());
				if (!w.pyr_v[t]) { ReleaseWavefront(); return false; }
				w.pyr_v_count[t] = (uint32_t)vb.size();
			}
			if (!ib.empty())
			{
				w.pyr_i[t] = d->TryAllocInit<Impl::WFBoxBlock>(ib.size(), ib.data());
				if (!w.pyr_i[t]) { ReleaseWavefront(); return false; }
				w.pyr_i_count[t] = (uint32_t)ib.size();
			}
		}
		if (!plan.pyramids.empty())
		{
			std::vector<Impl::WFBoxBlock> cb = BuildBoxBlocks(plan.pyramids, d->dim.nx, d->dim.ny, d->dim.nz);
			if (!cb.empty())
			{
				w.pyr_copy = d->TryAllocInit<Impl::WFBoxBlock>(cb.size(), cb.data());
				if (!w.pyr_copy) { ReleaseWavefront(); return false; }
				w.pyr_copy_count = (uint32_t)cb.size();
			}
		}
	}
	d->Flush();

	if (g_settings.GetVerboseLevel()>0)
	{
		if (plan.k==1)
			std::cout << "GPU_Backend_HIP: wavefront K=1, block " << w.TZ << "x" << w.TY << " (owned " << (w.TZ-1) << "x" << (w.TY-1) << "x" << w.XC << ")" << std::endl;
		else
			std::cout << "GPU_Backend_HIP: wavefront K=2, block " << w.TZ << "x" << w.TY << " (owned " << WZ << "x" << WY << "x" << w.XC
			          << "), " << total_tiles << " tiles (hist: " << n_unif_raw << " uniform, " << n_stat_raw << " stateless, " << n_state_raw
			          << " stateful; launch: " << w.num_uniform << " unif + " << w.num_stateless << " stat + " << w.num_stateful << " state), state=("
			          << (int)w.max_vf << "," << (int)w.max_if << (w.has_disp ? ",disp" : "")
			          << "), " << WF2SharedBytes(w.TZ, w.TY) << " B smem" << std::endl;
	}
	return true;
}

void GPU_Backend_HIP::ReleaseWavefront()
{
	Impl::Wavefront& w = d->wf;
	if (w.volt || w.curr || w.vstate || w.istate || w.uniform_tiles || w.stateless_tiles || w.stateful_tiles || w.pyr_copy || !w.pyr_v.empty() || !w.pyr_i.empty())
		d->Flush();
	d->Free(w.volt);
	d->Free(w.curr);
	d->Free(w.vstate);
	d->Free(w.istate);
	d->Free(w.uniform_tiles);
	d->Free(w.stateless_tiles);
	d->Free(w.stateful_tiles);
	for (Impl::WFBoxBlock* p : w.pyr_v)
		d->Free(p);
	for (Impl::WFBoxBlock* p : w.pyr_i)
		d->Free(p);
	d->Free(w.pyr_copy);
	w = Impl::Wavefront();
}

template <bool UNIFORM, typename Index>
static void HIP_LaunchWF2(GPU_Backend_HIP::Impl* d, const GPU_Backend_HIP::Impl::WFTile* tiles, uint32_t count)
{
	if (!count)
		return;
	const GPU_Backend_HIP::Impl::Wavefront& w = d->wf;
	const dim3 block(w.TZ, w.TY, 1);
	const dim3 grid(count, 1, 1);
	const size_t smem = WF2SharedBytes(w.TZ, w.TY);
	const bool timed = HIP_KernelTimes::Enabled();
	const char* name = UNIFORM ? "cm_wf2_uniform" : "cm_wf2_stateless";
	if (timed)
		HIP_KernelTimes::Begin(d->Stream());
	cm_wf2_kernel<UNIFORM, 512, 2, Index><<<grid, block, smem, d->Stream()>>>(
		d->volt, d->curr, w.volt, w.curr, (const Index*)d->cm_index[0], (const Index*)d->cm_index[1],
		d->cm_field[0], d->cm_field[1], d->dim, w.XC, tiles, count);
	d->CheckLaunch(name);
	if (timed)
		HIP_KernelTimes::End(d->Stream(), name);
}

template <bool HAS_DISP, int MAX_VF, int MAX_IF, unsigned int MAX_TH, unsigned int MIN_BLK, typename Index>
static void HIP_LaunchWF2Stateful(GPU_Backend_HIP::Impl* d, const char* name)
{
	const GPU_Backend_HIP::Impl::Wavefront& w = d->wf;
	if (!w.num_stateful)
		return;
	const dim3 block(w.TZ, w.TY, 1);
	const dim3 grid(w.num_stateful, 1, 1);
	const size_t smem = WF2SharedBytes(w.TZ, w.TY);
	const bool timed = HIP_KernelTimes::Enabled();
	if (timed)
		HIP_KernelTimes::Begin(d->Stream());
	cm_wf2_stateful<HAS_DISP, MAX_VF, MAX_IF, MAX_TH, MIN_BLK, Index><<<grid, block, smem, d->Stream()>>>(
		d->volt, d->curr, w.volt, w.curr, (const Index*)d->cm_index[0], (const Index*)d->cm_index[1],
		d->cm_field[0], d->cm_field[1], w.vstate, w.istate, d->dim, w.XC, w.stateful_tiles, w.num_stateful);
	d->CheckLaunch(name);
	if (timed)
		HIP_KernelTimes::End(d->Stream(), name);
}

template <typename Index>
static void HIP_DispatchWF2(GPU_Backend_HIP::Impl* d)
{
	const GPU_Backend_HIP::Impl::Wavefront& w = d->wf;
	HIP_LaunchWF2<true, Index>(d, w.uniform_tiles, w.num_uniform);
	HIP_LaunchWF2<false, Index>(d, w.stateless_tiles, w.num_stateless);
	if (w.num_stateful)
	{
		if (!w.has_disp && (w.max_vf==1) && (w.max_if==1))
			HIP_LaunchWF2Stateful<false, 1, 1, 448, 2, Index>(d, "cm_wf2_upml");
		else if ((w.max_vf==1) && (w.max_if==1))
			HIP_LaunchWF2Stateful<true, 1, 1, (sizeof(Index)==2 ? 448u : 384u), 2, Index>(d, "cm_wf2_disp1");
		else if ((w.max_vf==2) && (w.max_if==0))
			HIP_LaunchWF2Stateful<true, 2, 0, 384, 2, Index>(d, "cm_wf2_disp2v");
		else
			HIP_LaunchWF2Stateful<true, 2, 2, 512, 1, Index>(d, "cm_wf2_disp2vi");
	}
}

template <typename Index, typename A>
static void HIP_LaunchWF1(GPU_Backend_HIP::Impl* d)
{
	const GPU_Backend_HIP::Impl::Wavefront& w = d->wf;
	const HIP_GridDim N = d->dim;
	const unsigned int TZ = 32, TY = 8;
	const unsigned int XC = std::max(8u, (N.nx + d->max_grid_z - 1u)/d->max_grid_z);
	const dim3 block(TZ, TY, 1);
	const dim3 grid((N.nz + TZ - 2u)/(TZ - 1u), (N.ny + TY - 2u)/(TY - 1u), (N.nx + XC - 1u)/XC);
	const bool timed = HIP_KernelTimes::Enabled();
	if (timed)
		HIP_KernelTimes::Begin(d->Stream());
	cm_fused<Index, A><<<grid, block, 3u*TY*TZ*sizeof(float), d->Stream()>>>(
		d->volt, d->curr, w.volt, w.curr, (const Index*)d->cm_index[0], (const Index*)d->cm_index[1],
		d->cm_field[0], d->cm_field[1], N, XC, NULL, w.vstate, w.istate);
	d->CheckLaunch("cm_wf1_fused");
	if (timed)
		HIP_KernelTimes::End(d->Stream(), "cm_wf1_fused");
}

void GPU_Backend_HIP::WavefrontStep(unsigned int k)
{
	if (k==1)
	{
		const bool a32 = 3*d->numCells <= UINT32_MAX;
		if (d->cm_index16)
			a32 ? HIP_LaunchWF1<uint16_t, uint32_t>(d) : HIP_LaunchWF1<uint16_t, uint64_t>(d);
		else
			a32 ? HIP_LaunchWF1<uint32_t, uint32_t>(d) : HIP_LaunchWF1<uint32_t, uint64_t>(d);
		return;
	}
	if (d->cm_index16)
		HIP_DispatchWF2<uint16_t>(d);
	else
		HIP_DispatchWF2<uint32_t>(d);
}

void GPU_Backend_HIP::WavefrontPyramidUpdate(bool currents, unsigned int substep)
{
	const Impl::Wavefront& w = d->wf;
	const uint32_t count = currents ? w.pyr_i_count[substep] : w.pyr_v_count[substep];
	if (!count)
		return;
	const Impl::WFBoxBlock* blocks = currents ? w.pyr_i[substep] : w.pyr_v[substep];
	const dim3 block(32, 8, 1);
	const dim3 grid(count, 1, 1);
	const bool timed = HIP_KernelTimes::Enabled();
	const char* name = currents ? "cm_pyr_currents" : "cm_pyr_voltages";
	if (timed)
		HIP_KernelTimes::Begin(d->Stream());
	if (currents)
	{
		if (d->cm_index16)
			cm_currents_boxes<uint16_t><<<grid, block, 0, d->Stream()>>>(d->curr, (const float*)d->volt, (const uint16_t*)d->cm_index[1], d->cm_field[1], d->dim, blocks, count);
		else
			cm_currents_boxes<uint32_t><<<grid, block, 0, d->Stream()>>>(d->curr, (const float*)d->volt, (const uint32_t*)d->cm_index[1], d->cm_field[1], d->dim, blocks, count);
	}
	else
	{
		if (d->cm_index16)
			cm_voltages_boxes<uint16_t><<<grid, block, 0, d->Stream()>>>(d->volt, (const float*)d->curr, (const uint16_t*)d->cm_index[0], d->cm_field[0], d->dim, blocks, count);
		else
			cm_voltages_boxes<uint32_t><<<grid, block, 0, d->Stream()>>>(d->volt, (const float*)d->curr, (const uint32_t*)d->cm_index[0], d->cm_field[0], d->dim, blocks, count);
	}
	d->CheckLaunch(name);
	if (timed)
		HIP_KernelTimes::End(d->Stream(), name);
}

void GPU_Backend_HIP::CopyWavefrontPyramids()
{
	const Impl::Wavefront& w = d->wf;
	if (!w.pyr_copy_count)
		return;
	const dim3 block(32, 8, 1);
	const dim3 grid(w.pyr_copy_count, 1, 1);
	const bool timed = HIP_KernelTimes::Enabled();
	if (timed)
		HIP_KernelTimes::Begin(d->Stream());
	cm_copy_boxes<<<grid, block, 0, d->Stream()>>>(
		(const float*)d->volt, (const float*)d->curr, w.volt, w.curr,
		d->cm_field[0].slot, (const float*)d->cm_field[0].state, w.vstate, d->cm_field[0].numSlots, d->cm_slot_floats[0],
		d->cm_field[1].slot, (const float*)d->cm_field[1].state, w.istate, d->cm_field[1].numSlots, d->cm_slot_floats[1],
		d->dim, w.pyr_copy, w.pyr_copy_count);
	d->CheckLaunch("cm_pyr_copy");
	if (timed)
		HIP_KernelTimes::End(d->Stream(), "cm_pyr_copy");
}

void GPU_Backend_HIP::SwapWavefrontBuffers()
{
	std::swap(d->volt, d->wf.volt);
	std::swap(d->curr, d->wf.curr);
	if (d->wf.vstate)
		std::swap(d->cm_field[0].state, d->wf.vstate);
	if (d->wf.istate)
		std::swap(d->cm_field[1].state, d->wf.istate);
}
