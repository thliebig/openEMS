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

#include <algorithm>
#include <tuple>

#include "engine_ext_dispersive.h"
#include "operator_ext_dispersive.h"
#include "FDTD/engine_sse.h"

Engine_Ext_Dispersive::Engine_Ext_Dispersive(Operator_Ext_Dispersive* op_ext_disp) : Engine_Extension(op_ext_disp)
{
	m_Op_Ext_Disp = op_ext_disp;
	int order = m_Op_Ext_Disp->m_Order;
	curr_ADE = new FDTD_FLOAT**[order];
	volt_ADE = new FDTD_FLOAT**[order];
	for (int o=0;o<order;++o)
	{
		curr_ADE[o] = new FDTD_FLOAT*[3];
		volt_ADE[o] = new FDTD_FLOAT*[3];
		for (int n=0; n<3; ++n)
		{
			if (m_Op_Ext_Disp->m_curr_ADE_On[o]==true)
			{
				curr_ADE[o][n] = new FDTD_FLOAT[m_Op_Ext_Disp->m_LM_Count[o]];
				for (size_t i=0; i<m_Op_Ext_Disp->m_LM_Count[o]; ++i)
					curr_ADE[o][n][i]=0.0;
			}
			else
				curr_ADE[o][n] = NULL;
			if (m_Op_Ext_Disp->m_volt_ADE_On[o]==true)
			{
				volt_ADE[o][n] = new FDTD_FLOAT[m_Op_Ext_Disp->m_LM_Count[o]];
				for (size_t i=0; i<m_Op_Ext_Disp->m_LM_Count[o]; ++i)
					volt_ADE[o][n][i]=0.0;
			}
			else
				volt_ADE[o][n] = NULL;
		}
	}
	m_Index.resize(order);
	for (int o=0;o<order;++o)
		m_Index[o].SetList(m_Op_Ext_Disp->m_LM_Count[o], m_Op_Ext_Disp->m_LM_pos[o]);
	SetNumberOfThreads(1);
}

Engine_Ext_Dispersive::~Engine_Ext_Dispersive()
{
	if (curr_ADE==NULL && volt_ADE==NULL)
		return;

	for (int o=0;o<m_Op_Ext_Disp->m_Order;++o)
	{
		for (int n=0; n<3; ++n)
		{
			delete[] curr_ADE[o][n];
			delete[] volt_ADE[o][n];
		}
		delete[] curr_ADE[o];
		delete[] volt_ADE[o];
	}
	delete[] curr_ADE;
	curr_ADE=NULL;

	delete[] volt_ADE;
	volt_ADE=NULL;
}

// with fewer cells per thread, moving their fields between the cores takes longer than the updates
static const size_t MIN_CELLS_PER_THREAD = 128;

// the longest list in equal parts, the others at the same cells; the lists are ordered by x, y and z
void Engine_Ext_Dispersive::SetNumberOfThreads(int nrThread)
{
	Engine_Extension::SetNumberOfThreads(nrThread);
	const int order = m_Op_Ext_Disp->m_Order;
	const std::vector<size_t>& count = m_Op_Ext_Disp->m_LM_Count;
	const int longest = std::max_element(count.begin(), count.end()) - count.begin();
	const auto cell = [&](int o, size_t i) {
		unsigned int **pos = m_Op_Ext_Disp->m_LM_pos[o];
		return std::make_tuple(pos[0][i], pos[1][i], pos[2][i]);
	};
	m_Start.clear();
	for (int o=0; o<order; ++o)
	{
		const size_t parts = std::min<size_t>(m_NrThreads, count[longest]/MIN_CELLS_PER_THREAD);
		std::vector<size_t> start(1, 0);
		size_t i = 0;
		for (size_t t=1; t<parts; ++t)
		{
			while ((i<count[o]) && (cell(o, i) < cell(longest, count[longest]*t/parts)))
				++i;
			start.push_back(i);
		}
		start.resize(m_NrThreads+1, count[o]);   // the last part ends here, more threads get nothing
		m_Start.push_back(start);
	}
}

template <typename EngType, typename Cells>
void Engine_Ext_Dispersive::Apply2VoltagesImpl(EngType* eng, Cells cells)
{
	for (int o=0;o<m_Op_Ext_Disp->m_Order;++o)
	{
		if (m_Op_Ext_Disp->m_volt_ADE_On[o]==false) continue;

		unsigned int **pos = m_Op_Ext_Disp->m_LM_pos[o];

		ForEachCell(o, cells, [&](size_t i)
		{
			eng->EngType::SetVolt(0,pos[0][i],pos[1][i],pos[2][i],
				eng->EngType::GetVolt(0,pos[0][i],pos[1][i],pos[2][i]) - volt_ADE[o][0][i]
			);
			eng->EngType::SetVolt(1,pos[0][i],pos[1][i],pos[2][i],
				eng->EngType::GetVolt(1,pos[0][i],pos[1][i],pos[2][i]) - volt_ADE[o][1][i]
			);
			eng->EngType::SetVolt(2,pos[0][i],pos[1][i],pos[2][i],
				eng->EngType::GetVolt(2,pos[0][i],pos[1][i],pos[2][i]) - volt_ADE[o][2][i]
			);
		});
	}
}

void Engine_Ext_Dispersive::Apply2Voltages(int threadID)
{
	ENG_DISPATCH_ARGS(Apply2VoltagesImpl, threadID);
}

template <typename EngType, typename Cells>
void Engine_Ext_Dispersive::Apply2CurrentImpl(EngType* eng, Cells cells)
{
	for (int o=0;o<m_Op_Ext_Disp->m_Order;++o)
	{
		if (m_Op_Ext_Disp->m_curr_ADE_On[o]==false) continue;

		unsigned int **pos = m_Op_Ext_Disp->m_LM_pos[o];

		ForEachCell(o, cells, [&](size_t i)
		{
			eng->EngType::SetCurr(0,pos[0][i],pos[1][i],pos[2][i],
				eng->EngType::GetCurr(0,pos[0][i],pos[1][i],pos[2][i]) - curr_ADE[o][0][i]
			);
			eng->EngType::SetCurr(1,pos[0][i],pos[1][i],pos[2][i],
				eng->EngType::GetCurr(1,pos[0][i],pos[1][i],pos[2][i]) - curr_ADE[o][1][i]
			);
			eng->EngType::SetCurr(2,pos[0][i],pos[1][i],pos[2][i],
				eng->EngType::GetCurr(2,pos[0][i],pos[1][i],pos[2][i]) - curr_ADE[o][2][i]
			);
		});
	}
}

void Engine_Ext_Dispersive::Apply2Current(int threadID)
{
	ENG_DISPATCH_ARGS(Apply2CurrentImpl, threadID);
}

void Engine_Ext_Dispersive::Apply2VoltagesBox(const Engine_Box& box, unsigned int ts)
{
	(void)ts;   // the update does not depend on the timestep
	ENG_DISPATCH_ARGS(Apply2VoltagesImpl, &box);
}

void Engine_Ext_Dispersive::Apply2CurrentBox(const Engine_Box& box, unsigned int ts)
{
	(void)ts;   // the update does not depend on the timestep
	ENG_DISPATCH_ARGS(Apply2CurrentImpl, &box);
}

void Engine_Ext_Dispersive::PrepareBoxes(const unsigned int numLines[3])
{
	for (int o=0; o<m_Op_Ext_Disp->m_Order; ++o)
		m_Index[o].Build(numLines);
}
