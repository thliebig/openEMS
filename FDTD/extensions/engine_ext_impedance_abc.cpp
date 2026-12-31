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

#include "engine_ext_impedance_abc.h"
#include "operator_ext_impedance_abc.h"
#include "FDTD/engine.h"
#include "FDTD/engine_sse.h"

#include <algorithm>

Engine_Ext_Impedance_ABC::Engine_Ext_Impedance_ABC(Operator_Ext_Impedance_ABC* op_ext) :
	Engine_Ext_Wall_ABC(op_ext)
{
	m_Priority = ENG_EXT_PRIO_IMPEDANCE_ABC;
	m_Op_imp = op_ext;
	m_volt[0].Init("volt_nyP", m_numLines);
	m_volt[1].Init("volt_nyPP", m_numLines);
	m_Hn.Init("Hn", m_numLines);
	if (m_Op_imp->HasPML())
		for (int c=0; c<3; ++c)
			m_W[c].Init("IMP_flux", m_numLines);
}

Engine_Ext_Impedance_ABC::~Engine_Ext_Impedance_ABC()
{
}

inline FDTD_FLOAT Engine_Ext_Impedance_ABC::FromFlux(int c, unsigned int i, unsigned int j, FDTD_FLOAT field, FDTD_FLOAT flux)
{
	field = m_Op_imp->m_pmlF[c](i, j)*field + m_Op_imp->m_pmlW[c](i, j)*flux - m_Op_imp->m_pmlWo[c](i, j)*m_W[c](i, j);
	m_W[c](i, j) = flux;
	return field;
}

// The points of the wall, see operator_ext_impedance_abc.h.
// Hook 0 (pre voltages): the new tangential voltages from the old ones and the currents into the half
// cell next to the wall; 1 (apply): write them; 2 (post currents): the normal current on the wall.
template <typename EngType>
void Engine_Ext_Impedance_ABC::PlaneImpl(EngType* eng, int hook, const Part& part)
{
	const Operator_Ext_Impedance_ABC& op = *m_Op_imp;
	// a closed alpha axis: line N-2 is line 0
	const unsigned int copyP  = (op.m_WrapAxis==0) ? m_numLines[0]-2 : m_numLines[0];
	const unsigned int copyPP = (op.m_WrapAxis==1) ? m_numLines[1]-2 : m_numLines[1];
	const bool hasPML = op.HasPML();
	unsigned int pos[3], q[3];
	pos[m_ny] = m_LineNr;
	for (unsigned int i=part.i0; i<part.i1; ++i)
	{
		pos[m_nyP] = q[m_nyP] = i;
		if (hook==0)
		{
			// as the main update: I_t = I_tPP(p) - I_tPP(p-e_tP) - I_tP(p) + I_tP(p-e_tPP), with the normal
			// currents those of the wall and of the tangential currents the one inside the half cell: on
			// the wall line (bottom) or the one below (top)
			q[m_ny] = std::min(m_LineNr, m_LineNr_Shift);
			const FDTD_FLOAT sign = op.m_top ? 1 : -1;
			const unsigned int iH = (i==copyP) ? 0 : i;
			const bool split = (op.m_SplitLine!=0) && (i==op.m_SplitLine);
			for (unsigned int j=part.j0; j<part.j1; ++j)
			{
				pos[m_nyPP] = q[m_nyPP] = j;
				const FDTD_FLOAT H = m_Hn(iH, (j==copyPP) ? 0 : j);
				const FDTD_FLOAT vi_P = op.m_vi[0](i, j), vi_PP = op.m_vi[1](i, j);
				// in a PML from the last flux: the field holds values of the PML's update at this hook
				const bool pml = hasPML && op.InPML(i, j);
				FDTD_FLOAT V_P = 0, V_PP = 0;
				if (vi_P!=0)
				{
					V_P = op.m_vv[0](i, j) * (pml ? m_W[0](i, j) : eng->EngType::GetVolt(m_nyP, pos))
					    + vi_P * (H - m_Hn(iH, j-1) + sign*eng->EngType::GetCurr(m_nyPP, q));
					if (pml)
						V_P = FromFlux(0, i, j, m_volt[0](i, j), V_P);
				}
				if (vi_PP!=0)
				{
					FDTD_FLOAT Hm = m_Hn(i-1, (j==copyPP) ? 0 : j);
					if (split)
					{
						// that of the sub-grid's wall, for a whole cell
						const unsigned int s[3] = {i-1, j, m_LineNr};   // a z-wall: nyP is 0
						Hm += FDTD_FLOAT(0.5) * eng->EngType::GetCurr(m_ny, s);
					}
					V_PP = op.m_vv[1](i, j) * (pml ? m_W[1](i, j) : eng->EngType::GetVolt(m_nyPP, pos))
					     + vi_PP * (Hm - H - sign*eng->EngType::GetCurr(m_nyP, q));
					if (pml)
						V_PP = FromFlux(1, i, j, m_volt[1](i, j), V_PP);
				}
				m_volt[0](i, j) = V_P;
				m_volt[1](i, j) = V_PP;
			}
		}
		else if (hook==1)
		{
			// line 0 of a closed alpha axis is line N-2, for the voltages along the other axis
			const unsigned int iV = ((op.m_WrapAxis==0) && (i==0)) ? copyP : i;
			for (unsigned int j=part.j0; j<part.j1; ++j)
			{
				pos[m_nyPP] = j;
				eng->EngType::SetVolt(m_nyP,  pos, m_volt[0](i, ((op.m_WrapAxis==1) && (j==0)) ? copyPP : j));
				eng->EngType::SetVolt(m_nyPP, pos, m_volt[1](iV, j));
			}
		}
		else
		{
			q[m_ny] = m_LineNr;
			for (unsigned int j=part.j0; j<part.j1; ++j)
			{
				const FDTD_FLOAT iv = op.m_iv(i, j);
				if (iv==0)
					continue;
				// as the main update: I_n += iv * (V_nyPP(p) - V_nyPP(p+e_nyP) - V_nyP(p) + V_nyP(p+e_nyPP))
				pos[m_nyPP] = j;
				FDTD_FLOAT circ = eng->EngType::GetVolt(m_nyPP, pos) - eng->EngType::GetVolt(m_nyP, pos);
				q[m_nyP] = i+1;
				q[m_nyPP] = j;
				circ -= eng->EngType::GetVolt(m_nyPP, q);
				q[m_nyP] = i;
				q[m_nyPP] = j+1;
				circ += eng->EngType::GetVolt(m_nyP, q);
				if (hasPML && op.InPML(i, j))
					m_Hn(i, j) = FromFlux(2, i, j, m_Hn(i, j), op.m_pmlII(i, j)*m_W[2](i, j) + iv * circ);
				else
					m_Hn(i, j) += iv * circ;
			}
			if ((op.m_SubGridLine==0) || (i!=op.m_SubGridLine))
				continue;
			// for the base grid, as of a whole cell
			for (pos[m_nyPP]=part.j0; pos[m_nyPP]<part.j1; ++pos[m_nyPP])
				eng->EngType::SetCurr(m_ny, pos, 2*m_Hn(i, (pos[m_nyPP]==copyPP) ? 0 : pos[m_nyPP]));
		}
	}
}

void Engine_Ext_Impedance_ABC::DoPreVoltageUpdates(int threadID)
{
	ENG_DISPATCH_ARGS(PlaneImpl, 0, ThreadPart(threadID));
}

void Engine_Ext_Impedance_ABC::Apply2Voltages(int threadID)
{
	ENG_DISPATCH_ARGS(PlaneImpl, 1, ThreadPart(threadID));
}

void Engine_Ext_Impedance_ABC::DoPostCurrentUpdates(int threadID)
{
	ENG_DISPATCH_ARGS(PlaneImpl, 2, ThreadPart(threadID));
}

void Engine_Ext_Impedance_ABC::DoPreVoltageUpdatesBox(const Engine_Box& box, unsigned int)
{
	ENG_DISPATCH_ARGS(PlaneImpl, 0, BoxPart(box));
}

void Engine_Ext_Impedance_ABC::Apply2VoltagesBox(const Engine_Box& box, unsigned int)
{
	ENG_DISPATCH_ARGS(PlaneImpl, 1, BoxPart(box));
}

void Engine_Ext_Impedance_ABC::DoPostCurrentUpdatesBox(const Engine_Box& box, unsigned int)
{
	ENG_DISPATCH_ARGS(PlaneImpl, 2, BoxPart(box));
}
