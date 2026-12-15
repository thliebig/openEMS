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

#include "engine_ext_surfaceimpedance.h"

Engine_Ext_SurfaceImpedanceH::Engine_Ext_SurfaceImpedanceH(Operator_Ext_SurfaceImpedanceH* op_ext) : Engine_Extension(op_ext), m_H(op_ext->m_H)
{
	m_Old.assign(m_H.dir.size(), 0);
	m_Inc.assign(m_H.dir.size(), 0);
	// One representative per group, since no current box may split it.
	for (size_t g=0; g+1<m_H.start.size(); ++g)
		for (int d=0; d<3; ++d)
			m_Pos[d].push_back(m_H.pos[d][m_H.start[g]]);
	unsigned int* pos[] = {m_Pos[0].data(), m_Pos[1].data(), m_Pos[2].data()};
	m_Index.SetList(m_Pos[0].size(), pos);
}

void Engine_Ext_SurfaceImpedanceH::RestrictCurrentCuts(Engine_CurrentCuts& cuts) const
{
	// TODO: allow split groups once the plans support wider stencils.
	for (size_t g=0; g<m_Pos[0].size(); ++g)
		for (size_t k=m_H.start[g]+1; k<m_H.start[g+1]; ++k)
			for (int d=0; d<3; ++d)
				cuts.KeepTogether(d, m_Pos[d][g], m_H.pos[d][k]);
}

template <typename EngType>
void Engine_Ext_SurfaceImpedanceH::DoPreCurrentUpdatesImpl(EngType* eng, const Engine_Box* box)
{
	m_Index.ForEach(box, [&](size_t g) {
		for (size_t k=m_H.start[g]; k<m_H.start[g+1]; ++k)
			m_Old[k] = eng->EngType::GetCurr(m_H.dir[k], m_H.pos[0][k], m_H.pos[1][k], m_H.pos[2][k]);
	});
}

void Engine_Ext_SurfaceImpedanceH::DoPreCurrentUpdates()
{
	ENG_DISPATCH_ARGS(DoPreCurrentUpdatesImpl, nullptr);
}

void Engine_Ext_SurfaceImpedanceH::DoPreCurrentUpdatesBox(const Engine_Box& box, unsigned int)
{
	ENG_DISPATCH_ARGS(DoPreCurrentUpdatesImpl, &box);
}

template <typename EngType>
void Engine_Ext_SurfaceImpedanceH::DoPostCurrentUpdatesImpl(EngType* eng, const Engine_Box* box)
{
	m_Index.ForEach(box, [&](size_t g) {
		const size_t s = m_H.start[g], m = m_H.start[g+1] - s;
		for (size_t k=s; k<s+m; ++k)
			m_Inc[k] = eng->EngType::GetCurr(m_H.dir[k], m_H.pos[0][k], m_H.pos[1][k], m_H.pos[2][k]) - m_H.ii[k]*m_Old[k];
		const FDTD_FLOAT* C = &m_H.C[m_H.cstart[g]];
		for (size_t a=0; a<m; ++a)
		{
			FDTD_FLOAT sum = 0;
			for (size_t b=0; b<m; ++b)
				sum += C[a*m+b]*m_Inc[s+b];
			const size_t k = s+a;
			eng->EngType::SetCurr(m_H.dir[k], m_H.pos[0][k], m_H.pos[1][k], m_H.pos[2][k],
								  eng->EngType::GetCurr(m_H.dir[k], m_H.pos[0][k], m_H.pos[1][k], m_H.pos[2][k]) + sum);
		}
	});
}

void Engine_Ext_SurfaceImpedanceH::DoPostCurrentUpdates()
{
	ENG_DISPATCH_ARGS(DoPostCurrentUpdatesImpl, nullptr);
}

void Engine_Ext_SurfaceImpedanceH::DoPostCurrentUpdatesBox(const Engine_Box& box, unsigned int)
{
	ENG_DISPATCH_ARGS(DoPostCurrentUpdatesImpl, &box);
}
