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

// The kernels of the Metal backend: the entry points of the shared code (kernels/cell_update.h,
// kernels/ext_ops.h), which the build puts in front of this file (metal_cm_source.h, see
// FDTD/CMakeLists.txt), and the copy of the snapshots and the field energy. The structs of the
// shared code hold device pointers (MTLBuffer.gpuAddress); a kernel copies them from the constant
// buffer into its own memory before calling their functions. The node indices are 64 bit.

//! The grid of a kernel: the lines
struct CM_Grid
{
	uint nx, ny, nz;
};

#define CM_UPDATE_KERNEL(name, update, Index) \
kernel void name(device float* X [[buffer(0)]], device const float* Y [[buffer(1)]], device const Index* index [[buffer(2)]], \
                 constant CM_Field& field [[buffer(3)]], constant CM_Grid& G [[buffer(4)]], constant CM_Box& B [[buffer(5)]], \
                 uint3 gid [[thread_position_in_grid]]) \
{ \
	const uint z = B.z0 + gid.x, y = B.y0 + gid.y; \
	if ((z>=B.z1) || (y>=B.y1)) \
		return; \
	const CM_Field F = field; \
	update<Index>(X, Y, index, F, G.nx, G.ny, G.nz, B.x0 + gid.z, y, z); \
}

CM_UPDATE_KERNEL(cm_voltages16, cm_update_voltages, ushort)
CM_UPDATE_KERNEL(cm_voltages32, cm_update_voltages, uint)
CM_UPDATE_KERNEL(cm_currents16, cm_update_currents, ushort)
CM_UPDATE_KERNEL(cm_currents32, cm_update_currents, uint)

//! The points [r.x, r.y) of a point operation that the filter passes, in parallel; and in order (points sharing a field value)
#define CM_POINT_KERNELS(name, Op) \
kernel void name(constant Op& op [[buffer(0)]], constant ulong2& r [[buffer(1)]], constant CM_PointFilter& filter [[buffer(2)]], \
                 uint gid [[thread_position_in_grid]]) \
{ \
	const ulong n = r.x + gid; \
	const CM_PointFilter f = filter; \
	if ((n>=r.y) || !f(n)) \
		return; \
	const Op o = op; \
	o(n); \
} \
kernel void name##_serial(constant Op& op [[buffer(0)]], constant ulong2& r [[buffer(1)]], constant CM_PointFilter& filter [[buffer(2)]], \
                          uint gid [[thread_position_in_grid]]) \
{ \
	if (gid!=0) \
		return; \
	const Op o = op; \
	const CM_PointFilter f = filter; \
	for (ulong n=r.x; n<r.y; ++n) \
		if (f(n)) \
			o(n); \
}

#define CM_OP_KERNELS(kind, Op, name) CM_POINT_KERNELS(name, Op)
CM_POINT_OPS(CM_OP_KERNELS)

//! A copy of the fields for a snapshot (GPU_Backend_Metal::SnapshotFields()): a thread per value, the grid (z, y, n*nx + x)
kernel void copy_fields(const device float* volt [[buffer(0)]], const device float* curr [[buffer(1)]],
                        device float* snap_volt [[buffer(2)]], device float* snap_curr [[buffer(3)]],
                        constant CM_Grid& G [[buffer(4)]], uint3 gid [[thread_position_in_grid]])
{
	if ((gid.x>=G.nz) || (gid.y>=G.ny))
		return;
	const ulong i = ((ulong)gid.z*G.ny + gid.y)*G.nz + gid.x;
	snap_volt[i] = volt[i];
	snap_curr[i] = curr[i];
}

//! The field energy: the squared voltages and currents of the nodes below L (the lines of the fields N), summed along x in
//! float, a thread per (z, y) line; the host sums the lines in double (GPU_Backend_Metal::CalcFastEnergy())
kernel void energy_lines(const device float* volt [[buffer(0)]], const device float* curr [[buffer(1)]], device float2* partial [[buffer(2)]],
                         constant CM_Grid& N [[buffer(3)]], constant CM_Grid& L [[buffer(4)]], uint2 gid [[thread_position_in_grid]])
{
	const uint z = gid.x, y = gid.y;
	if ((z>=L.nz) || (y>=L.ny))
		return;
	const ulong sn = (ulong)N.nx*N.ny*N.nz;
	float E = 0, H = 0;
	for (uint x=0; x<L.nx; ++x)
	{
		const ulong i = ((ulong)x*N.ny + y)*N.nz + z;
		E += volt[i]*volt[i];
		E += volt[sn+i]*volt[sn+i];
		E += volt[2*sn+i]*volt[2*sn+i];
		H += curr[i]*curr[i];
		H += curr[sn+i]*curr[sn+i];
		H += curr[2*sn+i]*curr[2*sn+i];
	}
	partial[(ulong)y*L.nz + z] = float2(E, H);
}

// ----------------------------------------------------------------------------
// Portable 2.5D on-chip multi-timestep wavefront (K = 2, 1 cell/thread) and batched pyramid fixups

struct WF_Tile
{
	uint xs, ys, zs;
	float mv0, mv1, mv2;
	float mi0, mi1, mi2;
};

struct WF_BoxBlock
{
	uint x, y0, y1, z0, z1;
};

struct WF_Params
{
	uint nx, ny, nz;
	uint XC, num_tiles;
	uint TZ, TY;
};

struct WF_ClassifyParams
{
	uint nx, ny, nz;
	uint WZ, WY, XC;
	uint nz_t, ny_t, nx_t;
};

struct WF_CopyParams
{
	uint nx, ny, nz;
	uint count;
	ulong v_ns, i_ns;
	uint v_sf, i_sf;
	uint has_vstate, has_istate;
};

inline float wf_comp_stateless(device const CM_Combo& cb, thread const CM_Field& F, int n, ulong line, uint z, float x, float curl)
{
	const uchar cls = cb.cls[n];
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
inline void wf_apply_stateless(thread const CM_Field& F, device const Index* idx,
                               float m0, float m1, float m2,
                               ulong i, ulong line, uint z,
                               float x0, float x1, float x2,
                               float c0, float c1, float c2,
                               thread float& o0, thread float& o1, thread float& o2)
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
	device const CM_Combo& cb = F.combos[idx[i]];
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
	o0 = wf_comp_stateless(cb, F, 0, line, z, x0, c0);
	o1 = wf_comp_stateless(cb, F, 1, line, z, x1, c1);
	o2 = wf_comp_stateless(cb, F, 2, line, z, x2, c2);
}

template <bool UNIFORM, typename Index>
inline void wf2_stateless_body(device const float* Vin, device const float* Iin,
                               device float* Vout, device float* Iout,
                               device const Index* iv, device const Index* ii,
                               thread const CM_Field& FV, thread const CM_Field& FI,
                               WF_Params P, device const WF_Tile* tiles,
                               threadgroup float* smem, uint tid_grp, uint2 ltid)
{
	if (tid_grp>=P.num_tiles)
		return;
	const WF_Tile tile = tiles[tid_grp];
	const uint TZ = P.TZ, TY = P.TY;
	const uint tx = ltid.x, ty = ltid.y;
	const int xs = (int)tile.xs;
	const int xe = min(xs + (int)P.XC, (int)P.nx);
	const int y = (int)tile.ys - 1 + (int)ty;
	const int z = (int)tile.zs - 1 + (int)tx;
	const bool in_v1 = (y>=0) && (y<(int)P.ny) && (z>=0) && (z<(int)P.nz);
	const bool in_i1 = in_v1 && (tx + 1u < TZ) && (ty + 1u < TY);
	const bool in_v2 = in_v1 && (tx>=1u) && (tx + 1u < TZ) && (ty>=1u) && (ty + 1u < TY);
	const bool in_i2 = in_v2 && (tx + 2u < TZ) && (ty + 2u < TY);

	const ulong sy = (ulong)P.nz;
	const ulong sx = (ulong)P.ny*sy;
	const ulong sN = (ulong)P.nx*sx;
	const ulong dy = (y>0) ? sy : 0ul;
	const ulong dz = (z>0) ? 1ul : 0ul;

	const uint s0 = ((TZ & 31u)==0u) ? (TZ + 1u) : TZ;
	const uint sI_st = (((TZ - 1u) & 31u)==0u) ? TZ : (TZ - 1u);
	const uint s1 = (((TZ - 2u) & 31u)==0u) ? (TZ - 1u) : (TZ - 2u);
	const uint sc0 = TY*s0;
	const uint scI = (TY - 1u)*sI_st;
	const uint sc1 = (TY - 2u)*s1;
	threadgroup float* sV0 = smem;
	threadgroup float* sI  = sV0 + 3u*sc0;
	threadgroup float* sV1 = sI  + 3u*scI;

	const uint o0 = ty*s0 + tx;
	const uint oI = ty*sI_st + tx;
	const uint oI_ym = ((y>0) ? (ty - 1u) : ty)*sI_st + tx;
	const uint oI_zm = ty*sI_st + ((z>0) ? (tx - 1u) : tx);
	const uint o1 = (ty - 1u)*s1 + (tx - 1u);

	const int m_start = xs - 1;
	const int m_end = xe + 1;
	float ip0_0 = 0.0f, ip0_1 = 0.0f, ip0_2 = 0.0f;
	const int xp0 = m_start - 1;
	if (in_v1 && (xp0>=0) && (xp0<(int)P.nx))
	{
		const ulong idx0 = (ulong)xp0*sx + (ulong)y*sy + (ulong)z;
		ip0_0 = Iin[idx0];
		ip0_1 = Iin[sN + idx0];
		ip0_2 = Iin[2ul*sN + idx0];
	}
	float ip1_0 = 0.0f, ip1_1 = 0.0f, ip1_2 = 0.0f;

	for (int m=m_start; m<=m_end; ++m)
	{
		const int xv0 = m;
		const int xi0 = m - 1;
		float v1_0 = 0.0f, v1_1 = 0.0f, v1_2 = 0.0f;
		float ic0 = 0.0f, ic1 = 0.0f, ic2 = 0.0f;
		if (in_v1 && (xv0>=0) && (xv0<(int)P.nx))
		{
			const ulong i = (ulong)xv0*sx + (ulong)y*sy + (ulong)z;
			const ulong line = (ulong)xv0*(ulong)P.ny + (ulong)y;
			ic0 = Iin[i];
			ic1 = Iin[sN + i];
			ic2 = Iin[2ul*sN + i];
			const float iy_xm = (xv0>0) ? ip0_1 : ic1;
			const float iz_xm = (xv0>0) ? ip0_2 : ic2;
			const float c0 = ic2 - Iin[2ul*sN + i - dy] - ic1 + Iin[sN + i - dz];
			const float c1 = ic0 - Iin[i - dz] - ic2 + iz_xm;
			const float c2 = ic1 - iy_xm - ic0 + Iin[i - dy];
			wf_apply_stateless<UNIFORM, Index>(FV, iv, tile.mv0, tile.mv1, tile.mv2, i, line, (uint)z,
			                                   Vin[i], Vin[sN + i], Vin[2ul*sN + i], c0, c1, c2, v1_0, v1_1, v1_2);
		}
		float i1_0 = 0.0f, i1_1 = 0.0f, i1_2 = 0.0f;
		float vp0 = 0.0f, vp1 = 0.0f, vp2 = 0.0f;
		if ((m>m_start) && in_i1)
		{
			vp0 = sV0[o0];
			vp1 = sV0[sc0 + o0];
			vp2 = sV0[2u*sc0 + o0];
			if ((xi0>=0) && (xi0<(int)P.nx))
			{
				const ulong i = (ulong)xi0*sx + (ulong)y*sy + (ulong)z;
				const ulong line = (ulong)xi0*(ulong)P.ny + (ulong)y;
				const float c0 = vp2 - sV0[2u*sc0 + o0 + s0] - vp1 + sV0[sc0 + o0 + 1u];
				const float c1 = vp0 - sV0[o0 + 1u] - vp2 + v1_2;
				const float c2 = vp1 - v1_1 - vp0 + sV0[o0 + s0];
				wf_apply_stateless<UNIFORM, Index>(FI, ii, tile.mi0, tile.mi1, tile.mi2, i, line, (uint)z,
				                                   ip0_0, ip0_1, ip0_2, c0, c1, c2, i1_0, i1_1, i1_2);
			}
		}
		ip0_0 = ic0; ip0_1 = ic1; ip0_2 = ic2;

		threadgroup_barrier(mem_flags::mem_threadgroup);
		sV0[o0] = v1_0; sV0[sc0 + o0] = v1_1; sV0[2u*sc0 + o0] = v1_2;
		if ((tx + 1u < TZ) && (ty + 1u < TY))
		{
			sI[oI] = i1_0; sI[scI + oI] = i1_1; sI[2u*scI + oI] = i1_2;
		}
		threadgroup_barrier(mem_flags::mem_threadgroup);

		const int xv1 = m - 1;
		const int xi1 = m - 2;
		float v2_0 = 0.0f, v2_1 = 0.0f, v2_2 = 0.0f;
		if (in_v2)
		{
			const float ix_c = sI[oI];
			const float iy_c = sI[scI + oI];
			const float iz_c = sI[2u*scI + oI];
			if ((xv1>=xs) && (xv1<(int)P.nx))
			{
				const ulong i = (ulong)xv1*sx + (ulong)y*sy + (ulong)z;
				const ulong line = (ulong)xv1*(ulong)P.ny + (ulong)y;
				const float iy_xm = (xv1>0) ? ip1_1 : iy_c;
				const float iz_xm = (xv1>0) ? ip1_2 : iz_c;
				const float c0 = iz_c - sI[2u*scI + oI_ym] - iy_c + sI[scI + oI_zm];
				const float c1 = ix_c - sI[oI_zm] - iz_c + iz_xm;
				const float c2 = iy_c - iy_xm - ix_c + sI[oI_ym];
				wf_apply_stateless<UNIFORM, Index>(FV, iv, tile.mv0, tile.mv1, tile.mv2, i, line, (uint)z,
				                                   vp0, vp1, vp2, c0, c1, c2, v2_0, v2_1, v2_2);
				if (in_i2 && (xv1<xe))
				{
					Vout[i] = v2_0; Vout[sN + i] = v2_1; Vout[2ul*sN + i] = v2_2;
				}
			}
			if ((xi1>=xs) && (xi1<xe) && in_i2)
			{
				const ulong i = (ulong)xi1*sx + (ulong)y*sy + (ulong)z;
				const ulong line = (ulong)xi1*(ulong)P.ny + (ulong)y;
				const float o_vx = sV1[o1], o_vy = sV1[sc1 + o1], o_vz = sV1[2u*sc1 + o1];
				const float c0 = o_vz - sV1[2u*sc1 + o1 + s1] - o_vy + sV1[sc1 + o1 + 1u];
				const float c1 = o_vx - sV1[o1 + 1u] - o_vz + v2_2;
				const float c2 = o_vy - v2_1 - o_vx + sV1[o1 + s1];
				float ni0, ni1, ni2;
				wf_apply_stateless<UNIFORM, Index>(FI, ii, tile.mi0, tile.mi1, tile.mi2, i, line, (uint)z,
				                                   ip1_0, ip1_1, ip1_2, c0, c1, c2, ni0, ni1, ni2);
				Iout[i] = ni0; Iout[sN + i] = ni1; Iout[2ul*sN + i] = ni2;
			}
			ip1_0 = ix_c; ip1_1 = iy_c; ip1_2 = iz_c;
		}
		threadgroup_barrier(mem_flags::mem_threadgroup);
		if ((tx>=1u) && (tx + 1u < TZ) && (ty>=1u) && (ty + 1u < TY))
		{
			sV1[o1] = v2_0; sV1[sc1 + o1] = v2_1; sV1[2u*sc1 + o1] = v2_2;
		}
	}
}

template <bool HAS_DISP, int MAX_CF, typename Index>
inline void wf_s0(thread const CM_Field& F, device const Index* idx,
                  ulong i, ulong line, uint z,
                  float x0, float x1, float x2,
                  float c0, float c1, float c2,
                  thread float& o0, thread float& o1, thread float& o2,
                  thread float& s0_0, thread float& s0_1, thread float& s0_2,
                  thread float& s1_0, thread float& s1_1, thread float& s1_2)
{
	device const CM_Combo& cb = F.combos[idx[i]];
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
	const uint slot = has_st ? F.slot[i] : 0u;
	o0 = cm_component_reg<HAS_DISP, MAX_CF, true>(cb, F, 0, line, z, x0, c0, slot, s0_0, s1_0, false, nullptr);
	o1 = cm_component_reg<HAS_DISP, MAX_CF, true>(cb, F, 1, line, z, x1, c1, slot, s0_1, s1_1, false, nullptr);
	o2 = cm_component_reg<HAS_DISP, MAX_CF, true>(cb, F, 2, line, z, x2, c2, slot, s0_2, s1_2, false, nullptr);
}

template <bool HAS_DISP, int MAX_CF, typename Index>
inline void wf_s1(thread const CM_Field& F, device const Index* idx,
                  ulong i, ulong line, uint z,
                  float x0, float x1, float x2,
                  float c0, float c1, float c2,
                  thread float& o0, thread float& o1, thread float& o2,
                  float s0_0, float s0_1, float s0_2,
                  float s1_0, float s1_1, float s1_2,
                  bool store, device float* sout)
{
	device const CM_Combo& cb = F.combos[idx[i]];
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
	const uint slot = has_st ? F.slot[i] : 0u;
	o0 = cm_component_reg<HAS_DISP, MAX_CF, false>(cb, F, 0, line, z, x0, c0, slot, s0_0, s1_0, store, sout);
	o1 = cm_component_reg<HAS_DISP, MAX_CF, false>(cb, F, 1, line, z, x1, c1, slot, s0_1, s1_1, store, sout);
	o2 = cm_component_reg<HAS_DISP, MAX_CF, false>(cb, F, 2, line, z, x2, c2, slot, s0_2, s1_2, store, sout);
}

template <bool HAS_DISP, int MAX_VF, int MAX_IF, typename Index>
inline void wf2_stateful_body(device const float* Vin, device const float* Iin,
                              device float* Vout, device float* Iout,
                              device const Index* iv, device const Index* ii,
                              thread const CM_Field& FV, thread const CM_Field& FI,
                              device float* vstate_out, device float* istate_out,
                              WF_Params P, device const WF_Tile* tiles,
                              threadgroup float* smem, uint tid_grp, uint2 ltid)
{
	if (tid_grp>=P.num_tiles)
		return;
	const WF_Tile tile = tiles[tid_grp];
	const uint TZ = P.TZ, TY = P.TY;
	const uint tx = ltid.x, ty = ltid.y;
	const int xs = (int)tile.xs;
	const int xe = min(xs + (int)P.XC, (int)P.nx);
	const int y = (int)tile.ys - 1 + (int)ty;
	const int z = (int)tile.zs - 1 + (int)tx;
	const bool in_v1 = (y>=0) && (y<(int)P.ny) && (z>=0) && (z<(int)P.nz);
	const bool in_i1 = in_v1 && (tx + 1u < TZ) && (ty + 1u < TY);
	const bool in_v2 = in_v1 && (tx>=1u) && (tx + 1u < TZ) && (ty>=1u) && (ty + 1u < TY);
	const bool in_i2 = in_v2 && (tx + 2u < TZ) && (ty + 2u < TY);

	const ulong sy = (ulong)P.nz;
	const ulong sx = (ulong)P.ny*sy;
	const ulong sN = (ulong)P.nx*sx;
	const ulong dy = (y>0) ? sy : 0ul;
	const ulong dz = (z>0) ? 1ul : 0ul;

	const uint s0 = ((TZ & 31u)==0u) ? (TZ + 1u) : TZ;
	const uint sI_st = (((TZ - 1u) & 31u)==0u) ? TZ : (TZ - 1u);
	const uint s1 = (((TZ - 2u) & 31u)==0u) ? (TZ - 1u) : (TZ - 2u);
	const uint sc0 = TY*s0;
	const uint scI = (TY - 1u)*sI_st;
	const uint sc1 = (TY - 2u)*s1;
	threadgroup float* sV0 = smem;
	threadgroup float* sI  = sV0 + 3u*sc0;
	threadgroup float* sV1 = sI  + 3u*scI;

	const uint o0 = ty*s0 + tx;
	const uint oI = ty*sI_st + tx;
	const uint oI_ym = ((y>0) ? (ty - 1u) : ty)*sI_st + tx;
	const uint oI_zm = ty*sI_st + ((z>0) ? (tx - 1u) : tx);
	const uint o1 = (ty - 1u)*s1 + (tx - 1u);

	const int m_start = xs - 1;
	const int m_end = xe + 1;
	float ip0_0 = 0.0f, ip0_1 = 0.0f, ip0_2 = 0.0f;
	const int xp0 = m_start - 1;
	if (in_v1 && (xp0>=0) && (xp0<(int)P.nx))
	{
		const ulong idx0 = (ulong)xp0*sx + (ulong)y*sy + (ulong)z;
		ip0_0 = Iin[idx0]; ip0_1 = Iin[sN + idx0]; ip0_2 = Iin[2ul*sN + idx0];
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
		if (in_v1 && (xv0>=0) && (xv0<(int)P.nx))
		{
			const ulong i = (ulong)xv0*sx + (ulong)y*sy + (ulong)z;
			const ulong line = (ulong)xv0*(ulong)P.ny + (ulong)y;
			ic0 = Iin[i]; ic1 = Iin[sN + i]; ic2 = Iin[2ul*sN + i];
			const float iy_xm = (xv0>0) ? ip0_1 : ic1;
			const float iz_xm = (xv0>0) ? ip0_2 : ic2;
			const float c0 = ic2 - Iin[2ul*sN + i - dy] - ic1 + Iin[sN + i - dz];
			const float c1 = ic0 - Iin[i - dz] - ic2 + iz_xm;
			const float c2 = ic1 - iy_xm - ic0 + Iin[i - dy];
			wf_s0<HAS_DISP, MAX_VF, Index>(FV, iv, i, line, (uint)z,
			                               Vin[i], Vin[sN + i], Vin[2ul*sN + i], c0, c1, c2,
			                               v1_0, v1_1, v1_2, v1_s0_0, v1_s0_1, v1_s0_2, v1_s1_0, v1_s1_1, v1_s1_2);
		}
		float i1_0 = 0.0f, i1_1 = 0.0f, i1_2 = 0.0f;
		float vp0 = 0.0f, vp1 = 0.0f, vp2 = 0.0f;
		float i1_s0_0 = 0.0f, i1_s0_1 = 0.0f, i1_s0_2 = 0.0f;
		float i1_s1_0 = 0.0f, i1_s1_1 = 0.0f, i1_s1_2 = 0.0f;
		if ((m>m_start) && in_i1)
		{
			vp0 = sV0[o0]; vp1 = sV0[sc0 + o0]; vp2 = sV0[2u*sc0 + o0];
			if ((xi0>=0) && (xi0<(int)P.nx))
			{
				const ulong i = (ulong)xi0*sx + (ulong)y*sy + (ulong)z;
				const ulong line = (ulong)xi0*(ulong)P.ny + (ulong)y;
				const float c0 = vp2 - sV0[2u*sc0 + o0 + s0] - vp1 + sV0[sc0 + o0 + 1u];
				const float c1 = vp0 - sV0[o0 + 1u] - vp2 + v1_2;
				const float c2 = vp1 - v1_1 - vp0 + sV0[o0 + s0];
				wf_s0<HAS_DISP, MAX_IF, Index>(FI, ii, i, line, (uint)z,
				                               ip0_0, ip0_1, ip0_2, c0, c1, c2,
				                               i1_0, i1_1, i1_2, i1_s0_0, i1_s0_1, i1_s0_2, i1_s1_0, i1_s1_1, i1_s1_2);
			}
		}
		ip0_0 = ic0; ip0_1 = ic1; ip0_2 = ic2;

		threadgroup_barrier(mem_flags::mem_threadgroup);
		sV0[o0] = v1_0; sV0[sc0 + o0] = v1_1; sV0[2u*sc0 + o0] = v1_2;
		if ((tx + 1u < TZ) && (ty + 1u < TY))
		{
			sI[oI] = i1_0; sI[scI + oI] = i1_1; sI[2u*scI + oI] = i1_2;
		}
		threadgroup_barrier(mem_flags::mem_threadgroup);

		const int xv1 = m - 1;
		const int xi1 = m - 2;
		float v2_0 = 0.0f, v2_1 = 0.0f, v2_2 = 0.0f;
		if (in_v2)
		{
			const float ix_c = sI[oI];
			const float iy_c = sI[scI + oI];
			const float iz_c = sI[2u*scI + oI];
			if ((xv1>=xs) && (xv1<(int)P.nx))
			{
				const ulong i = (ulong)xv1*sx + (ulong)y*sy + (ulong)z;
				const ulong line = (ulong)xv1*(ulong)P.ny + (ulong)y;
				const float iy_xm = (xv1>0) ? ip1_1 : iy_c;
				const float iz_xm = (xv1>0) ? ip1_2 : iz_c;
				const float c0 = iz_c - sI[2u*scI + oI_ym] - iy_c + sI[scI + oI_zm];
				const float c1 = ix_c - sI[oI_zm] - iz_c + iz_xm;
				const float c2 = iy_c - iy_xm - ix_c + sI[oI_ym];
				const bool own = in_i2 && (xv1<xe);
				wf_s1<HAS_DISP, MAX_VF, Index>(FV, iv, i, line, (uint)z,
				                               vp0, vp1, vp2, c0, c1, c2, v2_0, v2_1, v2_2,
				                               vp_s0_0, vp_s0_1, vp_s0_2, vp_s1_0, vp_s1_1, vp_s1_2, own, vstate_out);
				if (own)
				{
					Vout[i] = v2_0; Vout[sN + i] = v2_1; Vout[2ul*sN + i] = v2_2;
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
					const ulong i = (ulong)xi1*sx + (ulong)y*sy + (ulong)z;
					const ulong line = (ulong)xi1*(ulong)P.ny + (ulong)y;
					const float o_vx = sV1[o1], o_vy = sV1[sc1 + o1], o_vz = sV1[2u*sc1 + o1];
					const float c0 = o_vz - sV1[2u*sc1 + o1 + s1] - o_vy + sV1[sc1 + o1 + 1u];
					const float c1 = o_vx - sV1[o1 + 1u] - o_vz + v2_2;
					const float c2 = o_vy - v2_1 - o_vx + sV1[o1 + s1];
					float ni0, ni1, ni2;
					wf_s1<HAS_DISP, MAX_IF, Index>(FI, ii, i, line, (uint)z,
					                               ip1_0, ip1_1, ip1_2, c0, c1, c2, ni0, ni1, ni2,
					                               ip_s0_0, ip_s0_1, ip_s0_2, ip_s1_0, ip_s1_1, ip_s1_2, true, istate_out);
					Iout[i] = ni0; Iout[sN + i] = ni1; Iout[2ul*sN + i] = ni2;
				}
				if (MAX_IF>0)
				{
					ip_s0_0 = i1_s0_0; ip_s0_1 = i1_s0_1; ip_s0_2 = i1_s0_2;
					if (MAX_IF>=2) { ip_s1_0 = i1_s1_0; ip_s1_1 = i1_s1_1; ip_s1_2 = i1_s1_2; }
				}
			}
			ip1_0 = ix_c; ip1_1 = iy_c; ip1_2 = iz_c;
		}
		threadgroup_barrier(mem_flags::mem_threadgroup);
		if ((tx>=1u) && (tx + 1u < TZ) && (ty>=1u) && (ty + 1u < TY))
		{
			sV1[o1] = v2_0; sV1[sc1 + o1] = v2_1; sV1[2u*sc1 + o1] = v2_2;
		}
	}
}

#define WF2_STATELESS_KERNEL(name, UNIF, Index) \
kernel void name(device const float* Vin [[buffer(0)]], device const float* Iin [[buffer(1)]], \
                 device float* Vout [[buffer(2)]], device float* Iout [[buffer(3)]], \
                 device const Index* iv [[buffer(4)]], device const Index* ii [[buffer(5)]], \
                 constant CM_Field& fV [[buffer(6)]], constant CM_Field& fI [[buffer(7)]], \
                 constant WF_Params& P [[buffer(8)]], device const WF_Tile* tiles [[buffer(9)]], \
                 threadgroup float* smem [[threadgroup(0)]], \
                 uint3 tg_id [[threadgroup_position_in_grid]], uint3 ltid [[thread_position_in_threadgroup]]) \
{ \
	const CM_Field FV = fV, FI = fI; \
	wf2_stateless_body<UNIF, Index>(Vin, Iin, Vout, Iout, iv, ii, FV, FI, P, tiles, smem, tg_id.x, ltid.xy); \
}

#define WF2_STATEFUL_KERNEL(name, DISP, MVF, MIF, Index) \
kernel void name(device const float* Vin [[buffer(0)]], device const float* Iin [[buffer(1)]], \
                 device float* Vout [[buffer(2)]], device float* Iout [[buffer(3)]], \
                 device const Index* iv [[buffer(4)]], device const Index* ii [[buffer(5)]], \
                 constant CM_Field& fV [[buffer(6)]], constant CM_Field& fI [[buffer(7)]], \
                 device float* vstate_out [[buffer(8)]], device float* istate_out [[buffer(9)]], \
                 constant WF_Params& P [[buffer(10)]], device const WF_Tile* tiles [[buffer(11)]], \
                 threadgroup float* smem [[threadgroup(0)]], \
                 uint3 tg_id [[threadgroup_position_in_grid]], uint3 ltid [[thread_position_in_threadgroup]]) \
{ \
	const CM_Field FV = fV, FI = fI; \
	wf2_stateful_body<DISP, MVF, MIF, Index>(Vin, Iin, Vout, Iout, iv, ii, FV, FI, vstate_out, istate_out, P, tiles, smem, tg_id.x, ltid.xy); \
}

WF2_STATELESS_KERNEL(cm_wf2_uniform16,   true,  ushort)
WF2_STATELESS_KERNEL(cm_wf2_uniform32,   true,  uint)
WF2_STATELESS_KERNEL(cm_wf2_stateless16, false, ushort)
WF2_STATELESS_KERNEL(cm_wf2_stateless32, false, uint)
WF2_STATEFUL_KERNEL(cm_wf2_upml16,    false, 1, 1, ushort)
WF2_STATEFUL_KERNEL(cm_wf2_upml32,    false, 1, 1, uint)
WF2_STATEFUL_KERNEL(cm_wf2_disp1_16,  true,  1, 1, ushort)
WF2_STATEFUL_KERNEL(cm_wf2_disp1_32,  true,  1, 1, uint)
WF2_STATEFUL_KERNEL(cm_wf2_disp2v_16, true,  2, 0, ushort)
WF2_STATEFUL_KERNEL(cm_wf2_disp2v_32, true,  2, 0, uint)
WF2_STATEFUL_KERNEL(cm_wf2_disp2vi_16, true, 2, 2, ushort)
WF2_STATEFUL_KERNEL(cm_wf2_disp2vi_32, true, 2, 2, uint)

// K = 1 out-of-place fused step (for odd remainder steps)
template <typename Index>
inline void wf1_fused_body(device const float* Vin, device const float* Iin,
                           device float* Vout, device float* Iout,
                           device const Index* iv, device const Index* ii,
                           thread const CM_Field& FV, thread const CM_Field& FI,
                           device float* vstate_out, device float* istate_out,
                           WF_Params P, threadgroup float* sV,
                           uint3 tg_id, uint3 ltid)
{
	const uint TZ = P.TZ, TY = P.TY, tz = ltid.x, ty = ltid.y;
	const uint z = tg_id.x*(TZ - 1u) + tz, y = tg_id.y*(TY - 1u) + ty;
	const uint xs = tg_id.z*P.XC, xe = min(xs + P.XC, P.nx);
	const bool in_grid = (z<P.nz) && (y<P.ny);
	const bool owner = in_grid && (tz + 1u < TZ) && (ty + 1u < TY);
	const ulong sy = P.nz, sx = (ulong)P.ny*sy, sN = (ulong)P.nx*sx;
	const uint sc = TY*TZ;
	threadgroup float* s = sV + ty*TZ + tz;

	float v0 = 0.0f, v1 = 0.0f, v2 = 0.0f;
	if (in_grid && (xs<P.nx))
	{
		const bool own = owner && (xs<xe);
		cm_voltage_values<Index>(Vin, Iin, iv, FV, P.nx, P.ny, P.nz, xs, y, z, v0, v1, v2, own, vstate_out);
		if (own)
		{
			const ulong i = (ulong)xs*sx + (ulong)y*sy + z;
			Vout[i] = v0; Vout[sN + i] = v1; Vout[2ul*sN + i] = v2;
		}
	}
	s[0] = v0; s[sc] = v1; s[2u*sc] = v2;
	threadgroup_barrier(mem_flags::mem_threadgroup);
	for (uint x=xs; x<xe; ++x)
	{
		v0 = v1 = v2 = 0.0f;
		if (in_grid && (x + 1u < P.nx))
		{
			const bool own = owner && (x + 1u < xe);
			cm_voltage_values<Index>(Vin, Iin, iv, FV, P.nx, P.ny, P.nz, x + 1u, y, z, v0, v1, v2, own, vstate_out);
			if (own)
			{
				const ulong i = (ulong)(x + 1u)*sx + (ulong)y*sy + z;
				Vout[i] = v0; Vout[sN + i] = v1; Vout[2ul*sN + i] = v2;
			}
		}
		if (owner)
		{
			const ulong i = (ulong)x*sx + (ulong)y*sy + z;
			const float o0 = s[0], o1 = s[sc], o2 = s[2u*sc];
			const float c0 = o2 - s[2u*sc + TZ] - o1 + s[sc + 1u];
			const float c1 = o0 - s[1u] - o2 + v2;
			const float c2 = o1 - v1 - o0 + s[TZ];
			device const CM_Combo& cb = FI.combos[ii[i]];
			const ulong line = (ulong)x*P.ny + y;
			if (cb.state & CM_LOSSLESS3)
			{
				const float a0 = CM_FACTOR(cb, FI, 0, line), a1 = CM_FACTOR(cb, FI, 1, line), a2 = CM_FACTOR(cb, FI, 2, line);
				Iout[i]        = Iin[i]        + a0*FI.gz[0][z]*c0;
				Iout[sN + i]   = Iin[sN + i]   + a1*FI.gz[1][z]*c1;
				Iout[2ul*sN+i] = Iin[2ul*sN+i] + a2*FI.gz[2][z]*c2;
			}
			else
			{
				const uint sl = (cb.state & CM_STATE) ? FI.slot[i] : 0u;
				Iout[i]        = cm_component_value(cb, FI, 0, line, z, Iin[i],        c0, sl, true, istate_out);
				Iout[sN + i]   = cm_component_value(cb, FI, 1, line, z, Iin[sN + i],   c1, sl, true, istate_out);
				Iout[2ul*sN+i] = cm_component_value(cb, FI, 2, line, z, Iin[2ul*sN+i], c2, sl, true, istate_out);
			}
		}
		threadgroup_barrier(mem_flags::mem_threadgroup);
		s[0] = v0; s[sc] = v1; s[2u*sc] = v2;
		threadgroup_barrier(mem_flags::mem_threadgroup);
	}
}

#define WF1_FUSED_KERNEL(name, Index) \
kernel void name(device const float* Vin [[buffer(0)]], device const float* Iin [[buffer(1)]], \
                 device float* Vout [[buffer(2)]], device float* Iout [[buffer(3)]], \
                 device const Index* iv [[buffer(4)]], device const Index* ii [[buffer(5)]], \
                 constant CM_Field& fV [[buffer(6)]], constant CM_Field& fI [[buffer(7)]], \
                 device float* vstate_out [[buffer(8)]], device float* istate_out [[buffer(9)]], \
                 constant WF_Params& P [[buffer(10)]], threadgroup float* sV [[threadgroup(0)]], \
                 uint3 tg_id [[threadgroup_position_in_grid]], uint3 ltid [[thread_position_in_threadgroup]]) \
{ \
	const CM_Field FV = fV, FI = fI; \
	wf1_fused_body<Index>(Vin, Iin, Vout, Iout, iv, ii, FV, FI, vstate_out, istate_out, P, sV, tg_id, ltid); \
}

WF1_FUSED_KERNEL(cm_wf1_fused16, ushort)
WF1_FUSED_KERNEL(cm_wf1_fused32, uint)

// Device-side tile classification
#define WF2_CLASSIFY_KERNEL(name, Index) \
kernel void name(device const Index* iv [[buffer(0)]], device const Index* ii [[buffer(1)]], \
                 constant CM_Field& fV [[buffer(2)]], constant CM_Field& fI [[buffer(3)]], \
                 constant WF_ClassifyParams& C [[buffer(4)]], \
                 device uchar* out_class [[buffer(5)]], device WF_Tile* out_tiles [[buffer(6)]], \
                 uint tg_id [[threadgroup_position_in_grid]], uint ltid [[thread_position_in_threadgroup]], \
                 uint tg_size [[threads_per_threadgroup]]) \
{ \
	const uint total = C.nx_t*C.ny_t*C.nz_t; \
	if (tg_id>=total) return; \
	const CM_Field FV = fV, FI = fI; \
	const uint bz = tg_id % C.nz_t; \
	const uint by = (tg_id / C.nz_t) % C.ny_t; \
	const uint bx = tg_id / (C.nz_t*C.ny_t); \
	const uint xs = bx*C.XC, ys = by*C.WY, zs = bz*C.WZ; \
	const uint xe = min(xs + C.XC, C.nx), ye = min(ys + C.WY, C.ny), ze = min(zs + C.WZ, C.nz); \
	const uint x0 = (xs>1u) ? (xs - 1u) : 0u; \
	const uint y0 = (ys>1u) ? (ys - 1u) : 0u; \
	const uint z0 = (zs>1u) ? (zs - 1u) : 0u; \
	const uint x1 = min(C.nx, xe + 2u), y1 = min(C.ny, ye + 2u), z1 = min(C.nz, ze + 2u); \
	const ulong sx = (ulong)C.ny*C.nz, sy = (ulong)C.nz; \
	const ulong ref_idx = (ulong)x0*sx + (ulong)y0*sy + z0; \
	const uint ref_v = (uint)iv[ref_idx], ref_i = (uint)ii[ref_idx]; \
	threadgroup atomic_uint s_stateful, s_nu; \
	if (ltid==0) \
	{ \
		atomic_store_explicit(&s_stateful, 0u, memory_order_relaxed); \
		const bool ok = ((FV.combos[ref_v].state & CM_LOSSLESS3)!=0) && ((FI.combos[ref_i].state & CM_LOSSLESS3)!=0); \
		atomic_store_explicit(&s_nu, ok ? 0u : 1u, memory_order_relaxed); \
	} \
	threadgroup_barrier(mem_flags::mem_threadgroup); \
	const ulong dx = x1 - x0, dy_ = y1 - y0, dz_ = z1 - z0, count = dx*dy_*dz_; \
	uint loc_stateful = 0, loc_nu = 0; \
	for (ulong p=ltid; p<count; p+=tg_size) \
	{ \
		const uint z = z0 + (uint)(p % dz_); \
		const ulong q = p / dz_; \
		const uint y = y0 + (uint)(q % dy_); \
		const uint x = x0 + (uint)(q / dy_); \
		const ulong i = (ulong)x*sx + (ulong)y*sy + z; \
		const uint cv = (uint)iv[i], ci = (uint)ii[i]; \
		if ((FV.combos[cv].state & CM_STATE) || (FI.combos[ci].state & CM_STATE)) loc_stateful = 1u; \
		if ((cv!=ref_v) || (ci!=ref_i)) loc_nu = 1u; \
	} \
	if (loc_stateful) atomic_fetch_or_explicit(&s_stateful, 1u, memory_order_relaxed); \
	if (loc_nu) atomic_fetch_or_explicit(&s_nu, 1u, memory_order_relaxed); \
	threadgroup_barrier(mem_flags::mem_threadgroup); \
	if (ltid==0) \
	{ \
		const uint st = atomic_load_explicit(&s_stateful, memory_order_relaxed); \
		const uint nu = atomic_load_explicit(&s_nu, memory_order_relaxed); \
		WF_Tile t; \
		t.xs = xs; t.ys = ys; t.zs = zs; \
		t.mv0 = t.mv1 = t.mv2 = t.mi0 = t.mi1 = t.mi2 = 0.0f; \
		if (st) \
			out_class[tg_id] = 2; \
		else if (!nu) \
		{ \
			out_class[tg_id] = 0; \
			device const CM_Combo& cbv = FV.combos[ref_v]; \
			device const CM_Combo& cbi = FI.combos[ref_i]; \
			t.mv0 = cbv.m[0]; t.mv1 = cbv.m[1]; t.mv2 = cbv.m[2]; \
			t.mi0 = cbi.m[0]; t.mi1 = cbi.m[1]; t.mi2 = cbi.m[2]; \
		} \
		else \
			out_class[tg_id] = 1; \
		out_tiles[tg_id] = t; \
	} \
}

WF2_CLASSIFY_KERNEL(cm_wf2_classify16, ushort)
WF2_CLASSIFY_KERNEL(cm_wf2_classify32, uint)

// Batched multi-box pyramid updates & core copy
#define CM_BOXES_KERNEL(name, update, Index) \
kernel void name(device float* X [[buffer(0)]], device const float* Y [[buffer(1)]], device const Index* index [[buffer(2)]], \
                 constant CM_Field& field [[buffer(3)]], constant CM_Grid& G [[buffer(4)]], \
                 device const WF_BoxBlock* blocks [[buffer(5)]], constant uint& count [[buffer(6)]], \
                 uint3 tg_id [[threadgroup_position_in_grid]], uint3 ltid [[thread_position_in_threadgroup]]) \
{ \
	if (tg_id.x>=count) return; \
	const WF_BoxBlock b = blocks[tg_id.x]; \
	const uint z = b.z0 + ltid.x, y = b.y0 + ltid.y; \
	if ((z>=b.z1) || (y>=b.y1)) return; \
	const CM_Field F = field; \
	update<Index>(X, Y, index, F, G.nx, G.ny, G.nz, b.x, y, z); \
}

CM_BOXES_KERNEL(cm_voltages_boxes16, cm_update_voltages, ushort)
CM_BOXES_KERNEL(cm_voltages_boxes32, cm_update_voltages, uint)
CM_BOXES_KERNEL(cm_currents_boxes16, cm_update_currents, ushort)
CM_BOXES_KERNEL(cm_currents_boxes32, cm_update_currents, uint)

kernel void cm_copy_boxes(device const float* Vin [[buffer(0)]], device const float* Iin [[buffer(1)]],
                          device float* Vout [[buffer(2)]], device float* Iout [[buffer(3)]],
                          constant CM_Field& fV [[buffer(4)]], constant CM_Field& fI [[buffer(5)]],
                          device float* vstate_out [[buffer(6)]], device float* istate_out [[buffer(7)]],
                          constant WF_CopyParams& P [[buffer(8)]], device const WF_BoxBlock* blocks [[buffer(9)]],
                          uint3 tg_id [[threadgroup_position_in_grid]], uint3 ltid [[thread_position_in_threadgroup]])
{
	if (tg_id.x>=P.count) return;
	const WF_BoxBlock b = blocks[tg_id.x];
	const uint z = b.z0 + ltid.x, y = b.y0 + ltid.y;
	if ((z>=b.z1) || (y>=b.y1)) return;
	const ulong sN = (ulong)P.nx*P.ny*P.nz;
	const ulong i = ((ulong)b.x*P.ny + y)*P.nz + z;
	Vout[i] = Vin[i]; Vout[sN + i] = Vin[sN + i]; Vout[2ul*sN + i] = Vin[2ul*sN + i];
	Iout[i] = Iin[i]; Iout[sN + i] = Iin[sN + i]; Iout[2ul*sN + i] = Iin[2ul*sN + i];
	if (P.has_vstate && fV.slot)
	{
		const uint sv = fV.slot[i];
		if (sv!=0xffffffffu)
			for (uint j=0; j<P.v_sf; ++j)
				vstate_out[(ulong)j*P.v_ns + sv] = fV.state[(ulong)j*P.v_ns + sv];
	}
	if (P.has_istate && fI.slot)
	{
		const uint si = fI.slot[i];
		if (si!=0xffffffffu)
			for (uint j=0; j<P.i_sf; ++j)
				istate_out[(ulong)j*P.i_ns + si] = fI.state[(ulong)j*P.i_ns + si];
	}
}
