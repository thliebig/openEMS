/*
*	Copyright (C) 2026 Sean Mollet (sean@malmoset.com)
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

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>

#include "gpu_backend_reference.h"
#include "operator.h"
#include "gpu_cell_model.h"
#include "kernels/ext_ops.h"
#include "engine_plan.h"
#include "tools/global.h"
#include "tools/useful.h"

GPU_Backend_Reference::GPU_Backend_Reference()
{
	for (int n=0; n<3; ++n)
		numLines[n] = 0;
	m_Volt = &m_volt;
	m_Curr = &m_curr;
	m_WFVolt = &m_wfVolt;
	m_WFCurr = &m_wfCurr;
}

bool GPU_Backend_Reference::Init(const Operator* op, const GPU_CellModel& model)
{
	for (int n=0; n<3; ++n)
		numLines[n] = op ? op->GetNumberOfLines(n, true) : model.numLines[n];
	if ((model.numLines[0]!=numLines[0]) || (model.numLines[1]!=numLines[1]) || (model.numLines[2]!=numLines[2]))
		return false;
	m_volt.Init("gpu_volt", numLines);
	m_curr.Init("gpu_curr", numLines);
	m_Volt = &m_volt;
	m_Curr = &m_curr;
	m_WFVolt = &m_wfVolt;
	m_WFCurr = &m_wfCurr;

	// the "upload": a copy of the model, with its state
	m_Model.reset(new GPU_CellModel(model));
	for (int f=0; f<2; ++f)
	{
		const GPU_CellModel::Field& src = m_Model->field[f];
		CM_Field& F = m_Field[f];
		m_State[f].assign(src.numSlots*src.slotFloats, 0);
		F.combos = src.combos.data();
		F.slot = src.slot.data();
		F.state = m_State[f].data();
		F.numSlots = src.numSlots;
		F.poles = src.poles.data();
		for (int q=0; q<5; ++q)
			F.profile[q] = src.profile[q].data();
		for (int n=0; n<3; ++n)
		{
			F.gxy[n] = src.gxy[n].data();
			F.gz[n] = src.gz[n].data();
		}
	}
	return true;
}

// the kernels of the device backends (kernels/cell_update.h) on the nodes of the box, an x plane per item
void GPU_Backend_Reference::Update(bool voltages, const Engine_Box& box)
{
	const unsigned int nx = numLines[0], ny = numLines[1], nz = numLines[2];
	CM_Box b;
	if (!GPU_UpdateBox(box, nx, ny, nz, b))
		return;
	float* V = m_Volt->data();
	float* I = m_Curr->data();
	const uint32_t* index = m_Model->field[voltages ? 0 : 1].index.data();
	const CM_Field& F = m_Field[voltages ? 0 : 1];
	ParallelFor(b.x1-b.x0, AvailableThreads(), [&](unsigned int, size_t begin, size_t end) {
		for (unsigned int x=b.x0+(unsigned int)begin; x<b.x0+end; ++x)
			for (unsigned int y=b.y0; y<b.y1; ++y)
				for (unsigned int z=b.z0; z<b.z1; ++z)
					if (voltages)
						cm_update_voltages<uint32_t>(V, I, index, F, nx, ny, nz, x, y, z);
					else
						cm_update_currents<uint32_t>(I, V, index, F, nx, ny, nz, x, y, z);
	});
}

void GPU_Backend_Reference::UpdateVoltages(const Engine_Box& box) {Update(true, box);}
void GPU_Backend_Reference::UpdateCurrents(const Engine_Box& box) {Update(false, box);}

static unsigned int RefComboMaxCF(const CM_Combo& cb, const CM_Field& F)
{
	if (!(cb.state & CM_STATE))
		return 0;
	unsigned int m = 0;
	for (int n=0; n<3; ++n)
	{
		const uint8_t cls = cb.cls[n];
		if ((cls==CM_UPML) || (cls==CM_UPML_PROFILE))
			m = std::max(m, 1u);
		else if (cls==CM_DISP)
		{
			const CM_Comp& c = cb.c[n];
			unsigned int f = c.nd;
			const CM_Pole* P = F.poles + c.p0;
			for (unsigned int p=0; p<c.nl; ++p)
				f += (P[p].k_lor!=0.0f) ? 2u : 1u;
			m = std::max(m, f);
		}
	}
	return m;
}

bool GPU_Backend_Reference::PrepareWavefront(const GPU_WavefrontPlan& plan)
{
	ReleaseWavefront();
	if ((plan.k!=1) && (plan.k!=2))
		return false;
	if (plan.k==2)
		for (int f=0; f<2; ++f)
			for (const CM_Combo& cb : m_Model->field[f].combos)
				if (RefComboMaxCF(cb, m_Field[f]) > 2u)
					return false;
	m_WFK = plan.k;
	m_WFTZ = 16;
	m_WFTY = 12;
	m_WFXC = 8;
	if (plan.k==2)
		if (const char* env = getenv("OPENEMS_GPU_WAVEFRONT_TILE"))
		{
			if (env[0]!='\0')
			{
				unsigned int v[3] = {0, 0, 0};
				int consumed = 0;
				if ((sscanf(env, "%u:%u:%u%n", &v[0], &v[1], &v[2], &consumed)!=3) || (env[consumed]!='\0') || (v[0]<4) || (v[1]<4) || (v[0]*v[1]>512) || (v[2]<1))
					throw std::invalid_argument("GPU_Backend_Reference: OPENEMS_GPU_WAVEFRONT_TILE must be TZ:TY:XC (TZ,TY>=4, TZ*TY<=512, XC>=1)");
				m_WFTZ = v[0];
				m_WFTY = v[1];
				m_WFXC = v[2];
			}
		}
	m_WFPyramids = plan.pyramids;
	m_WFExtraVolt0 = plan.extraVolt0;
	m_WFVolt->Init("gpu_wf_volt", numLines);
	m_WFCurr->Init("gpu_wf_curr", numLines);
	for (int f=0; f<2; ++f)
		m_WFState[f].assign(m_State[f].size(), 0.0f);
	if (g_settings.GetVerboseLevel()>0)
	{
		if (m_WFK==1)
			std::cout << "GPU_Backend_Reference: wavefront K=1" << std::endl;
		else
			std::cout << "GPU_Backend_Reference: wavefront K=" << m_WFK << ", block " << m_WFTZ << "x" << m_WFTY
			          << " (owned " << (m_WFTZ-3) << "x" << (m_WFTY-3) << "x" << m_WFXC << ")" << std::endl;
	}
	return true;
}

void GPU_Backend_Reference::ReleaseWavefront()
{
	// if buffers were swapped, move current data back into m_volt/m_curr before freeing m_wfVolt/m_wfCurr
	if (m_Volt==&m_wfVolt)
	{
		std::copy_n(m_wfVolt.data(), m_wfVolt.size(), m_volt.data());
		std::copy_n(m_wfCurr.data(), m_wfCurr.size(), m_curr.data());
		m_Volt = &m_volt;
		m_Curr = &m_curr;
		m_WFVolt = &m_wfVolt;
		m_WFCurr = &m_wfCurr;
	}
	m_wfVolt.Reset();
	m_wfCurr.Reset();
	for (int f=0; f<2; ++f)
		std::vector<float>().swap(m_WFState[f]);
	m_WFPyramids.clear();
	m_WFExtraVolt0.clear();
	m_WFK = 0;
}

void GPU_Backend_Reference::WavefrontStep(unsigned int k)
{
	const unsigned int nx = numLines[0], ny = numLines[1], nz = numLines[2];
	const size_t sy = nz, sx = (size_t)ny*nz, sN = (size_t)nx*sx;
	const float* Vin = m_Volt->data();
	const float* Iin = m_Curr->data();
	float* Vout = m_WFVolt->data();
	float* Iout = m_WFCurr->data();
	const uint32_t* iv = m_Model->field[0].index.data();
	const uint32_t* ii = m_Model->field[1].index.data();
	const CM_Field& FV = m_Field[0];
	const CM_Field& FI = m_Field[1];
	float* vsOut = m_WFState[0].empty() ? NULL : m_WFState[0].data();
	float* isOut = m_WFState[1].empty() ? NULL : m_WFState[1].data();

	if (k==1)
	{
		ParallelFor(nx, AvailableThreads(), [&](unsigned int, size_t b, size_t e) {
			for (unsigned int x=(unsigned int)b; x<(unsigned int)e; ++x)
				for (unsigned int y=0; y<ny; ++y)
					for (unsigned int z=0; z<nz; ++z)
					{
						float v0, v1, v2;
						cm_voltage_values<uint32_t>(Vin, Iin, iv, FV, nx, ny, nz, x, y, z, v0, v1, v2, true, vsOut);
						const size_t i = x*sx + y*sy + z;
						Vout[i] = v0; Vout[sN+i] = v1; Vout[2*sN+i] = v2;
					}
		});
		ParallelFor(nx, AvailableThreads(), [&](unsigned int, size_t b, size_t e) {
			for (unsigned int x=(unsigned int)b; x<(unsigned int)e; ++x)
				for (unsigned int y=0; y<ny; ++y)
					for (unsigned int z=0; z<nz; ++z)
					{
						const size_t i = x*sx + y*sy + z;
						const uint64_t line = (uint64_t)x*ny + y;
						const CM_Combo& cb = FI.combos[ii[i]];
						const uint32_t sl = (cb.state & CM_STATE) ? FI.slot[i] : 0u;
						const bool lastX = (x+1>=nx), lastY = (y+1>=ny), lastZ = (z+1>=nz);
						const float vz_py = lastY ? 0.0f : Vout[2*sN + i + sy];
						const float vy_pz = lastZ ? 0.0f : Vout[sN + i + 1];
						const float vx_pz = lastZ ? 0.0f : Vout[i + 1];
						const float vz_px = lastX ? 0.0f : Vout[2*sN + i + sx];
						const float vy_px = lastX ? 0.0f : Vout[sN + i + sx];
						const float vx_py = lastY ? 0.0f : Vout[i + sy];
						const float c0 = Vout[2*sN+i] - vz_py - Vout[sN+i] + vy_pz;
						const float c1 = Vout[i] - vx_pz - Vout[2*sN+i] + vz_px;
						const float c2 = Vout[sN+i] - vy_px - Vout[i] + vx_py;
						Iout[i]      = cm_component_value(cb, FI, 0, line, z, Iin[i],      c0, sl, true, isOut);
						Iout[sN+i]   = cm_component_value(cb, FI, 1, line, z, Iin[sN+i],   c1, sl, true, isOut);
						Iout[2*sN+i] = cm_component_value(cb, FI, 2, line, z, Iin[2*sN+i], c2, sl, true, isOut);
					}
		});
		return;
	}

	// K = 2: 2.5D tile wavefront march matching HIP/Metal
	const unsigned int TZ = m_WFTZ, TY = m_WFTY, XC = m_WFXC;
	const unsigned int WZ = TZ - 3, WY = TY - 3;
	const unsigned int nz_t = (nz + WZ - 1)/WZ;
	const unsigned int ny_t = (ny + WY - 1)/WY;
	const unsigned int nx_t = (nx + XC - 1)/XC;
	const size_t total_tiles = (size_t)nx_t*ny_t*nz_t;

	ParallelFor(total_tiles, AvailableThreads(), [&](unsigned int, size_t b, size_t e) {
		const size_t nT = (size_t)TY*TZ;
		const size_t scI = (size_t)(TY-1)*(TZ-1);
		const size_t sc1 = (size_t)(TY-2)*(TZ-2);
		std::vector<float> sV0(3*nT), sI(3*scI), sV1(3*sc1);
		std::vector<float> ip0(3*nT), ip1(3*nT);
		std::vector<float> vp_s0(3*nT), vp_s1(3*nT), ip_s0(3*nT), ip_s1(3*nT);
		std::vector<float> v1(3*nT), i1(3*nT), vp(3*nT), v2(3*nT);
		std::vector<float> v1_s0(3*nT), v1_s1(3*nT), i1_s0(3*nT), i1_s1(3*nT);

		for (size_t tid=b; tid<e; ++tid)
		{
			const unsigned int bz = (unsigned int)(tid % nz_t);
			const unsigned int by = (unsigned int)((tid / nz_t) % ny_t);
			const unsigned int bx = (unsigned int)(tid / ((size_t)nz_t*ny_t));
			const int xs = (int)(bx*XC);
			const int xe = (int)std::min(bx*XC + XC, nx);
			const int ys = (int)(by*WY);
			const int zs = (int)(bz*WZ);

			std::fill(sV0.begin(), sV0.end(), 0.0f);
			std::fill(sI.begin(), sI.end(), 0.0f);
			std::fill(sV1.begin(), sV1.end(), 0.0f);
			std::fill(ip0.begin(), ip0.end(), 0.0f);
			std::fill(ip1.begin(), ip1.end(), 0.0f);
			std::fill(vp_s0.begin(), vp_s0.end(), 0.0f);
			std::fill(vp_s1.begin(), vp_s1.end(), 0.0f);
			std::fill(ip_s0.begin(), ip_s0.end(), 0.0f);
			std::fill(ip_s1.begin(), ip_s1.end(), 0.0f);

			const int m_start = xs - 1, m_end = xe + 1;
			const int xp0 = m_start - 1;
			if (xp0>=0 && xp0<(int)nx)
				for (unsigned int ty=0; ty<TY; ++ty)
					for (unsigned int tx=0; tx<TZ; ++tx)
					{
						const int y = ys - 1 + (int)ty, z = zs - 1 + (int)tx;
						if (y>=0 && y<(int)ny && z>=0 && z<(int)nz)
						{
							const size_t i = (size_t)xp0*sx + (size_t)y*sy + (size_t)z;
							const size_t t = ty*TZ + tx;
							ip0[t] = Iin[i]; ip0[nT+t] = Iin[sN+i]; ip0[2*nT+t] = Iin[2*sN+i];
						}
					}

			for (int m=m_start; m<=m_end; ++m)
			{
				for (unsigned int ty=0; ty<TY; ++ty)
					for (unsigned int tx=0; tx<TZ; ++tx)
					{
						const size_t t = ty*TZ + tx;
						const int y = ys - 1 + (int)ty, z = zs - 1 + (int)tx;
						const bool in_v1 = (y>=0 && y<(int)ny && z>=0 && z<(int)nz);
						const bool in_i1 = in_v1 && (tx+1<TZ) && (ty+1<TY);
						const size_t dy = (y>0) ? sy : 0, dz = (z>0) ? 1 : 0;
						float ic0 = 0, ic1 = 0, ic2 = 0;
						v1[t] = v1[nT+t] = v1[2*nT+t] = 0.0f;
						i1[t] = i1[nT+t] = i1[2*nT+t] = 0.0f;
						if (in_v1 && m>=0 && m<(int)nx)
						{
							const size_t i = (size_t)m*sx + (size_t)y*sy + (size_t)z;
							const uint64_t line = (uint64_t)m*ny + y;
							ic0 = Iin[i]; ic1 = Iin[sN+i]; ic2 = Iin[2*sN+i];
							const float iy_xm = (m>0) ? ip0[nT+t] : ic1;
							const float iz_xm = (m>0) ? ip0[2*nT+t] : ic2;
							const float c0 = ic2 - Iin[2*sN + i - dy] - ic1 + Iin[sN + i - dz];
							const float c1 = ic0 - Iin[i - dz] - ic2 + iz_xm;
							const float c2 = ic1 - iy_xm - ic0 + Iin[i - dy];
							const CM_Combo& cb = FV.combos[iv[i]];
							const uint32_t sl = (cb.state & CM_STATE) ? FV.slot[i] : 0u;
							v1[t]      = cm_component_reg<true, 2, true>(cb, FV, 0, line, z, Vin[i],      c0, sl, v1_s0[t],      v1_s1[t],      false, NULL);
							v1[nT+t]   = cm_component_reg<true, 2, true>(cb, FV, 1, line, z, Vin[sN+i],   c1, sl, v1_s0[nT+t],   v1_s1[nT+t],   false, NULL);
							v1[2*nT+t] = cm_component_reg<true, 2, true>(cb, FV, 2, line, z, Vin[2*sN+i], c2, sl, v1_s0[2*nT+t], v1_s1[2*nT+t], false, NULL);
						}
						if ((m>m_start) && in_i1)
						{
							vp[t] = sV0[t]; vp[nT+t] = sV0[nT+t]; vp[2*nT+t] = sV0[2*nT+t];
							const int xi0 = m - 1;
							if (xi0>=0 && xi0<(int)nx)
							{
								const size_t i = (size_t)xi0*sx + (size_t)y*sy + (size_t)z;
								const uint64_t line = (uint64_t)xi0*ny + y;
								const float c0 = vp[2*nT+t] - sV0[2*nT + t + TZ] - vp[nT+t] + sV0[nT + t + 1];
								const float c1 = vp[t] - sV0[t + 1] - vp[2*nT+t] + v1[2*nT+t];
								const float c2 = vp[nT+t] - v1[nT+t] - vp[t] + sV0[t + TZ];
								const CM_Combo& cb = FI.combos[ii[i]];
								const uint32_t sl = (cb.state & CM_STATE) ? FI.slot[i] : 0u;
								i1[t]      = cm_component_reg<true, 2, true>(cb, FI, 0, line, z, ip0[t],      c0, sl, i1_s0[t],      i1_s1[t],      false, NULL);
								i1[nT+t]   = cm_component_reg<true, 2, true>(cb, FI, 1, line, z, ip0[nT+t],   c1, sl, i1_s0[nT+t],   i1_s1[nT+t],   false, NULL);
								i1[2*nT+t] = cm_component_reg<true, 2, true>(cb, FI, 2, line, z, ip0[2*nT+t], c2, sl, i1_s0[2*nT+t], i1_s1[2*nT+t], false, NULL);
							}
						}
						ip0[t] = ic0; ip0[nT+t] = ic1; ip0[2*nT+t] = ic2;
					}
				for (unsigned int ty=0; ty<TY; ++ty)
					for (unsigned int tx=0; tx<TZ; ++tx)
					{
						const size_t t = ty*TZ + tx;
						sV0[t] = v1[t]; sV0[nT+t] = v1[nT+t]; sV0[2*nT+t] = v1[2*nT+t];
						if (tx+1<TZ && ty+1<TY)
						{
							const size_t oI = ty*(TZ-1) + tx;
							sI[oI] = i1[t]; sI[scI+oI] = i1[nT+t]; sI[2*scI+oI] = i1[2*nT+t];
						}
					}
				for (unsigned int ty=1; ty+1<TY; ++ty)
					for (unsigned int tx=1; tx+1<TZ; ++tx)
					{
						const size_t t = ty*TZ + tx;
						v2[t] = v2[nT+t] = v2[2*nT+t] = 0.0f;
						const int y = ys - 1 + (int)ty, z = zs - 1 + (int)tx;
						if (y<0 || y>=(int)ny || z<0 || z>=(int)nz)
							continue;
						const bool in_i2 = (tx+2<TZ) && (ty+2<TY);
						const size_t oI = ty*(TZ-1) + tx;
						const size_t oI_ym = ((y>0) ? (ty-1) : ty)*(TZ-1) + tx;
						const size_t oI_zm = ty*(TZ-1) + ((z>0) ? (tx-1) : tx);
						const float ix_c = sI[oI], iy_c = sI[scI+oI], iz_c = sI[2*scI+oI];
						const int xv1 = m - 1, xi1 = m - 2;
						if (xv1>=xs && xv1<(int)nx)
						{
							const size_t i = (size_t)xv1*sx + (size_t)y*sy + (size_t)z;
							const uint64_t line = (uint64_t)xv1*ny + y;
							const float iy_xm = (xv1>0) ? ip1[nT+t] : iy_c;
							const float iz_xm = (xv1>0) ? ip1[2*nT+t] : iz_c;
							const float c0 = iz_c - sI[2*scI + oI_ym] - iy_c + sI[scI + oI_zm];
							const float c1 = ix_c - sI[oI_zm] - iz_c + iz_xm;
							const float c2 = iy_c - iy_xm - ix_c + sI[oI_ym];
							const CM_Combo& cb = FV.combos[iv[i]];
							const uint32_t sl = (cb.state & CM_STATE) ? FV.slot[i] : 0u;
							const bool own = in_i2 && (xv1<xe);
							float s0_0 = vp_s0[t], s0_1 = vp_s0[nT+t], s0_2 = vp_s0[2*nT+t];
							float s1_0 = vp_s1[t], s1_1 = vp_s1[nT+t], s1_2 = vp_s1[2*nT+t];
							v2[t]      = cm_component_reg<true, 2, false>(cb, FV, 0, line, z, vp[t],      c0, sl, s0_0, s1_0, own, vsOut);
							v2[nT+t]   = cm_component_reg<true, 2, false>(cb, FV, 1, line, z, vp[nT+t],   c1, sl, s0_1, s1_1, own, vsOut);
							v2[2*nT+t] = cm_component_reg<true, 2, false>(cb, FV, 2, line, z, vp[2*nT+t], c2, sl, s0_2, s1_2, own, vsOut);
							if (own) { Vout[i] = v2[t]; Vout[sN+i] = v2[nT+t]; Vout[2*sN+i] = v2[2*nT+t]; }
						}
						vp_s0[t] = v1_s0[t]; vp_s0[nT+t] = v1_s0[nT+t]; vp_s0[2*nT+t] = v1_s0[2*nT+t];
						vp_s1[t] = v1_s1[t]; vp_s1[nT+t] = v1_s1[nT+t]; vp_s1[2*nT+t] = v1_s1[2*nT+t];
						if (in_i2)
						{
							if (xi1>=xs && xi1<xe)
							{
								const size_t i = (size_t)xi1*sx + (size_t)y*sy + (size_t)z;
								const uint64_t line = (uint64_t)xi1*ny + y;
								const size_t o1 = (ty-1)*(TZ-2) + (tx-1);
								const float ovx = sV1[o1], ovy = sV1[sc1+o1], ovz = sV1[2*sc1+o1];
								const float c0 = ovz - sV1[2*sc1 + o1 + (TZ-2)] - ovy + sV1[sc1 + o1 + 1];
								const float c1 = ovx - sV1[o1 + 1] - ovz + v2[2*nT+t];
								const float c2 = ovy - v2[nT+t] - ovx + sV1[o1 + (TZ-2)];
								const CM_Combo& cb = FI.combos[ii[i]];
								const uint32_t sl = (cb.state & CM_STATE) ? FI.slot[i] : 0u;
								float s0_0 = ip_s0[t], s0_1 = ip_s0[nT+t], s0_2 = ip_s0[2*nT+t];
								float s1_0 = ip_s1[t], s1_1 = ip_s1[nT+t], s1_2 = ip_s1[2*nT+t];
								Iout[i]      = cm_component_reg<true, 2, false>(cb, FI, 0, line, z, ip1[t],      c0, sl, s0_0, s1_0, true, isOut);
								Iout[sN+i]   = cm_component_reg<true, 2, false>(cb, FI, 1, line, z, ip1[nT+t],   c1, sl, s0_1, s1_1, true, isOut);
								Iout[2*sN+i] = cm_component_reg<true, 2, false>(cb, FI, 2, line, z, ip1[2*nT+t], c2, sl, s0_2, s1_2, true, isOut);
							}
							ip_s0[t] = i1_s0[t]; ip_s0[nT+t] = i1_s0[nT+t]; ip_s0[2*nT+t] = i1_s0[2*nT+t];
							ip_s1[t] = i1_s1[t]; ip_s1[nT+t] = i1_s1[nT+t]; ip_s1[2*nT+t] = i1_s1[2*nT+t];
						}
						ip1[t] = ix_c; ip1[nT+t] = iy_c; ip1[2*nT+t] = iz_c;
					}
				for (unsigned int ty=1; ty+1<TY; ++ty)
					for (unsigned int tx=1; tx+1<TZ; ++tx)
					{
						const size_t t = ty*TZ + tx, o1 = (ty-1)*(TZ-2) + (tx-1);
						sV1[o1] = v2[t]; sV1[sc1+o1] = v2[nT+t]; sV1[2*sc1+o1] = v2[2*nT+t];
					}
			}
		}
	});
}

void GPU_Backend_Reference::WavefrontPyramidUpdate(bool currents, unsigned int substep)
{
	for (const Engine_Box& core : m_WFPyramids)
		Update(!currents, Engine_WavefrontPlan::SubstepBox(core, numLines, m_WFK, substep, currents));
	if (!currents && (substep==0))
		for (const Engine_Box& b : m_WFExtraVolt0)
			Update(true, b);
}

void GPU_Backend_Reference::CopyWavefrontPyramids()
{
	const unsigned int nx = numLines[0], ny = numLines[1], nz = numLines[2];
	const size_t sN = (size_t)nx*ny*nz;
	const float* Vin = m_Volt->data();
	const float* Iin = m_Curr->data();
	float* Vout = m_WFVolt->data();
	float* Iout = m_WFCurr->data();
	const unsigned int vsf = m_Model->field[0].slotFloats, isf = m_Model->field[1].slotFloats;
	const uint64_t vns = m_Field[0].numSlots, ins = m_Field[1].numSlots;
	for (const Engine_Box& core : m_WFPyramids)
	{
		CM_Box b;
		if (!GPU_UpdateBox(core, nx, ny, nz, b))
			continue;
		for (unsigned int x=b.x0; x<b.x1; ++x)
			for (unsigned int y=b.y0; y<b.y1; ++y)
				for (unsigned int z=b.z0; z<b.z1; ++z)
				{
					const size_t i = ((size_t)x*ny + y)*nz + z;
					Vout[i] = Vin[i]; Vout[sN+i] = Vin[sN+i]; Vout[2*sN+i] = Vin[2*sN+i];
					Iout[i] = Iin[i]; Iout[sN+i] = Iin[sN+i]; Iout[2*sN+i] = Iin[2*sN+i];
					if (m_Field[0].slot && !m_WFState[0].empty())
					{
						const uint32_t sv = m_Field[0].slot[i];
						if (sv!=UINT32_MAX)
							for (unsigned int j=0; j<vsf; ++j)
								m_WFState[0][(size_t)j*vns + sv] = m_State[0][(size_t)j*vns + sv];
					}
					if (m_Field[1].slot && !m_WFState[1].empty())
					{
						const uint32_t si = m_Field[1].slot[i];
						if (si!=UINT32_MAX)
							for (unsigned int j=0; j<isf; ++j)
								m_WFState[1][(size_t)j*ins + si] = m_State[1][(size_t)j*ins + si];
					}
				}
	}
}

void GPU_Backend_Reference::SwapWavefrontBuffers()
{
	std::swap(m_Volt, m_WFVolt);
	std::swap(m_Curr, m_WFCurr);
	for (int f=0; f<2; ++f)
		if (!m_WFState[f].empty())
		{
			m_State[f].swap(m_WFState[f]);
			m_Field[f].state = m_State[f].data();
		}
}

static void CopyField(const ArrayLib::ArrayNIJK<FDTD_FLOAT>& src, ArrayLib::ArrayNIJK<FDTD_FLOAT>& dst)
{
	if (src.size()!=dst.size())
		throw std::runtime_error("GPU_Backend_Reference: host and device field size mismatch");
	std::copy_n(src.data(), src.size(), dst.data());
}

void GPU_Backend_Reference::Download(bool currents, ArrayLib::ArrayNIJK<FDTD_FLOAT>& field)
{
	CopyField(currents ? *m_Curr : *m_Volt, field);
}

void* GPU_Backend_Reference::DeviceAlloc(size_t bytes, const void* host)
{
	m_Memory.emplace_back(new char[std::max<size_t>(bytes, 1)]());
	if (host)
		std::memcpy(m_Memory.back().get(), host, bytes);
	return m_Memory.back().get();
}

void GPU_Backend_Reference::DeviceDownload(void* host, const void* dev, size_t bytes)
{
	std::memcpy(host, dev, bytes);
}

// as Engine_Interface_FDTD::CalcFastEnergy() on the host mirror, in the same order: the host mirror is stale during a batch
bool GPU_Backend_Reference::CalcFastEnergy(const unsigned int numNodes[3], double& E_energy, double& H_energy)
{
	E_energy = H_energy = 0;
	unsigned int pos[3];
	for (pos[0]=0; pos[0]<numNodes[0]; ++pos[0])
		for (pos[1]=0; pos[1]<numNodes[1]; ++pos[1])
			for (pos[2]=0; pos[2]<numNodes[2]; ++pos[2])
			{
				for (int n=0; n<3; ++n)
					E_energy += (*m_Volt)(n, pos[0], pos[1], pos[2]) * (*m_Volt)(n, pos[0], pos[1], pos[2]);
				for (int n=0; n<3; ++n)
					H_energy += (*m_Curr)(n, pos[0], pos[1], pos[2]) * (*m_Curr)(n, pos[0], pos[1], pos[2]);
			}
	return true;
}

namespace
{
//! the points [begin, end) of \a op that \a f passes, on the host threads, or in order
template <typename Op>
void Run(const void* op, uint64_t begin, uint64_t end, bool serial, const CM_PointFilter& f)
{
	const Op& o = *(const Op*)op;
	if (serial || (end-begin<1024))
	{
		for (uint64_t n=begin; n<end; ++n)
			if (f(n))
				o(n);
		return;
	}
	ParallelFor(end-begin, AvailableThreads(), [&](unsigned int, size_t b, size_t e) {
		for (size_t n=b; n<e; ++n)
			if (f(begin+n))
				o(begin+n);
	});
}
}

void GPU_Backend_Reference::RunPoints(GPU_PointOp kind, const void* op, uint64_t begin, uint64_t end, bool serial, const CM_PointFilter& filter)
{
	switch (kind)
	{
#define RUN(K, T, name) case K: Run<T>(op, begin, end, serial, filter); break;
	CM_POINT_OPS(RUN)
#undef RUN
	}
}
