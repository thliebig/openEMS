/*
*	Copyright (C) 2010 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#include "engine_ext_mur_abc.h"
#include "operator_ext_mur_abc.h"
#include "FDTD/engine.h"
#include "FDTD/engine_sse.h"
#include "operator_ext_excitation.h"

using std::cerr;
using std::endl;

Engine_Ext_Mur_ABC::Engine_Ext_Mur_ABC(Operator_Ext_Mur_ABC* op_ext) :
	Engine_Ext_Wall_ABC(op_ext),
	m_Mur_Coeff_nyP (op_ext->m_Mur_Coeff_nyP),
	m_Mur_Coeff_nyPP(op_ext->m_Mur_Coeff_nyPP),
	m_volt_nyP ("volt_nyP",  op_ext->m_numLines),
	m_volt_nyPP("volt_nyPP", op_ext->m_numLines)
{
	m_Op_mur = op_ext;

	//find if some excitation is on this mur-abc and find the max length of this excite, so that the abc can start after the excitation is done...
	int maxDelay=-1;
	Operator_Ext_Excitation* Exc_ext = m_Op_mur->m_Op->GetExcitationExtension();
	if (Exc_ext) //an unused excitation extension is dropped by the operator
	{
		for (size_t n=0; n<Exc_ext->GetVoltCount(); ++n)
		{
			if ( ((Exc_ext->Volt_dir[n]==m_nyP) || (Exc_ext->Volt_dir[n]==m_nyPP)) && (Exc_ext->Volt_index[m_ny][n]==m_LineNr) )
			{
				if ((int)Exc_ext->Volt_delay[n]>maxDelay)
					maxDelay = (int)Exc_ext->Volt_delay[n];
			}
		}
	}
	m_start_TS = 0;
	if (maxDelay>=0)
	{
		m_start_TS = maxDelay + m_Op_mur->m_Op->GetExcitationSignal()->GetLength() + 10; //give it some extra timesteps, for the excitation to travel at least one cell away
		cerr << "Engine_Ext_Mur_ABC::Engine_Ext_Mur_ABC: Warning: Excitation inside the Mur-ABC #" <<  m_ny << "-" << (int)(m_LineNr>0) << " found!!!!  Mur-ABC will be switched on after excitation is done at " << m_start_TS << " timesteps!!! " << endl;
	}
}

Engine_Ext_Mur_ABC::~Engine_Ext_Mur_ABC()
{
}

// The cells of the plane: hook 0 pre, 1 post, 2 apply.
// The flat hooks run it on the lines of their thread, the box hooks on the part in the box.
template <typename EngType>
void Engine_Ext_Mur_ABC::PlaneImpl(EngType* eng, int hook, const Part& part)
{
	// See detailed comments in operator_ext_mur_abc.h, not repeated here.
	unsigned int pos[] = {0,0,0};
	unsigned int pos_shift[] = {0,0,0};
	pos[m_ny] = m_LineNr;
	pos_shift[m_ny] = m_LineNr_Shift;
	for (unsigned int i=part.i0; i<part.i1; ++i)
	{
		pos[m_nyP] = pos_shift[m_nyP] = i;
		for (unsigned int j=part.j0; j<part.j1; ++j)
		{
			pos[m_nyPP] = pos_shift[m_nyPP] = j;
			if (hook==0)
			{
				m_volt_nyP(i,j) = eng->EngType::GetVolt(m_nyP, pos_shift) -
					m_Op_mur->m_Mur_Coeff_nyP(i,j) * eng->EngType::GetVolt(m_nyP, pos);
				m_volt_nyPP(i,j) = eng->EngType::GetVolt(m_nyPP, pos_shift) -
					m_Op_mur->m_Mur_Coeff_nyPP(i,j) * eng->EngType::GetVolt(m_nyPP, pos);
			}
			else if (hook==1)
			{
				m_volt_nyP(i,j) +=
					m_Op_mur->m_Mur_Coeff_nyP(i,j) * eng->EngType::GetVolt(m_nyP, pos_shift);
				m_volt_nyPP(i,j) +=
					m_Op_mur->m_Mur_Coeff_nyPP(i,j) * eng->EngType::GetVolt(m_nyPP, pos_shift);
			}
			else
			{
				eng->EngType::SetVolt(m_nyP , pos, m_volt_nyP(i,j));
				eng->EngType::SetVolt(m_nyPP, pos, m_volt_nyPP(i,j));
			}
		}
	}
}

void Engine_Ext_Mur_ABC::DoPreVoltageUpdates(int threadID)
{
	if (IsActive(m_Eng->GetNumberOfTimesteps()))
		ENG_DISPATCH_ARGS(PlaneImpl, 0, ThreadPart(threadID));
}

void Engine_Ext_Mur_ABC::DoPostVoltageUpdates(int threadID)
{
	if (IsActive(m_Eng->GetNumberOfTimesteps()))
		ENG_DISPATCH_ARGS(PlaneImpl, 1, ThreadPart(threadID));
}

void Engine_Ext_Mur_ABC::Apply2Voltages(int threadID)
{
	if (IsActive(m_Eng->GetNumberOfTimesteps()))
		ENG_DISPATCH_ARGS(PlaneImpl, 2, ThreadPart(threadID));
}

void Engine_Ext_Mur_ABC::DoPreVoltageUpdatesBox(const Engine_Box& box, unsigned int ts)
{
	if (IsActive(ts))
		ENG_DISPATCH_ARGS(PlaneImpl, 0, BoxPart(box));
}

void Engine_Ext_Mur_ABC::DoPostVoltageUpdatesBox(const Engine_Box& box, unsigned int ts)
{
	if (IsActive(ts))
		ENG_DISPATCH_ARGS(PlaneImpl, 1, BoxPart(box));
}

void Engine_Ext_Mur_ABC::Apply2VoltagesBox(const Engine_Box& box, unsigned int ts)
{
	if (IsActive(ts))
		ENG_DISPATCH_ARGS(PlaneImpl, 2, BoxPart(box));
}
