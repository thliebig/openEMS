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

#include "tools/global.h"
#include "processcurrent.h"
#include "FDTD/engine_interface_fdtd.h"
#include <algorithm>
#include <iomanip>

using std::cerr;
using std::endl;

ProcessCurrent::ProcessCurrent(Engine_Interface_Base* eng_if) : ProcessIntegral(eng_if)
{
	m_SnapMethod=1;
}

ProcessCurrent::~ProcessCurrent()
{
}

std::string ProcessCurrent::GetIntegralName(int row) const
{
	if (row==0)
		return "current";
	return "unknown";
}

void ProcessCurrent::DefineStartStopCoord(double* dstart, double* dstop)
{
	unsigned int first, last;
	const bool closed = Op->GetClosedMeshLines(1, first, last) && (m_normDir!=1) && ((m_normDir>=0) || (fabs(dstop[1]-dstart[1])>1e-6));
	const double alpha = Op->GetDiscLine(1, 0);
	double l_start[3] = {dstart[0], closed ? alpha : dstart[1], dstart[2]};
	double l_stop[3] = {dstop[0], closed ? alpha : dstop[1], dstop[2]};
	ProcessIntegral::DefineStartStopCoord(l_start, l_stop);
	if (m_Dimension<0)
		return;

	if ((m_normDir<0) || (m_normDir>2))
	{
		if (closed)
			++m_Dimension;
		if (m_Dimension!=2)
		{
			cerr << "ProcessCurrent::DefineStartStopCoord(): Warning Current Integration Box \"" << m_filename << "\" is not a surface (found dimension: " << m_Dimension << ") nor has it set a valid normal direction! --> disabled" << endl;
			SetEnable(false);
			return;
		}

		for (int n=0; n<3; ++n)
		{
			if ((stop[n] == start[n]) && !(closed && (n==1)))
				m_normDir = n;
		}
	}

	if (start[m_normDir]!=stop[m_normDir])
	{
		cerr << "ProcessCurrent::DefineStartStopCoord(): Warning Current Integration Box \"" << m_filename << "\" has an expansion in normal direction! --> disabled" << endl;
		SetEnable(false);
		return;
	}

	// around the lines a lumped element in this box has: from the dual line below the first one to that above the last
	// one, in a closed direction on past the last line of the mesh
	unsigned int lower[3], upper[3];
	if (Op->SnapLumpedBox(dstart, dstop, m_normDir, lower, upper)<0)
	{
		cerr << "ProcessCurrent::DefineStartStopCoord(): Warning Current Integration Box \"" << m_filename << "\" is outside the field domain --> disabled" << endl;
		SetEnable(false);
		return;
	}
	if (closed)
	{
		// all around the axis r=0 the contour has no inner side, a wire on the axis is in the box
		if ((m_normDir==2) && (upper[1]-lower[1]>=last-1) && (lower[0]==0) && (Op->GetDiscLine(0,0)==0))
			m_start_inside[0] = false;
		upper[1] = std::min(upper[1], lower[1]+last-1);
		if (lower[1]==0)
		{
			lower[1] += last;
			upper[1] += last;
		}
	}
	m_Dimension = 0;
	for (int n=0; n<3; ++n)
	{
		if (n==m_normDir)
			continue;
		start[n] = std::max(lower[n], 1u)-1;
		stop[n] = upper[n];
		if (stop[n] > start[n])
			++m_Dimension;
	}
}

double ProcessCurrent::CalcIntegral()
{
	FDTD_FLOAT current=0;

	Engine_Interface_FDTD* EI_FDTD = dynamic_cast<Engine_Interface_FDTD*>(m_Eng_Interface);

	if (EI_FDTD)
	{
		const Engine* Eng = EI_FDTD->GetFDTDEngine();

		// y (alpha) may go on past the last line of a closed mesh. All around it there are no ends, and no currents along them.
		unsigned int first, turn;
		if (!Op->GetClosedMeshLines(1, first, turn))
			turn = Op->GetNumberOfLines(1, true);
		const bool ends = (stop[1]-start[1]<turn);
		const unsigned int startY = start[1]%turn, stopY = stop[1]%turn;

		switch (m_normDir)
		{
		case 0:
			//y-current
			if (m_stop_inside[0] && m_start_inside[2])
				for (unsigned int i=start[1]+1; i<=stop[1]; ++i)
					current+=Eng->GetCurr(1,stop[0],i%turn,start[2]);
			//z-current
			if (m_stop_inside[0] && m_stop_inside[1] && ends)
				for (unsigned int i=start[2]+1; i<=stop[2]; ++i)
					current+=Eng->GetCurr(2,stop[0],stopY,i);
			//y-current
			if (m_start_inside[0] && m_stop_inside[2])
				for (unsigned int i=start[1]+1; i<=stop[1]; ++i)
					current-=Eng->GetCurr(1,start[0],i%turn,stop[2]);
			//z-current
			if (m_start_inside[0] && m_start_inside[1] && ends)
				for (unsigned int i=start[2]+1; i<=stop[2]; ++i)
					current-=Eng->GetCurr(2,start[0],startY,i);
			break;
		case 1:
			//z-current
			if (m_start_inside[0] && m_start_inside[1])
				for (unsigned int i=start[2]+1; i<=stop[2]; ++i)
					current+=Eng->GetCurr(2,start[0],start[1],i);
			//x-current
			if (m_stop_inside[1] && m_stop_inside[2])
				for (unsigned int i=start[0]+1; i<=stop[0]; ++i)
					current+=Eng->GetCurr(0,i,stop[1],stop[2]);
			//z-current
			if (m_stop_inside[0] && m_stop_inside[1])
				for (unsigned int i=start[2]+1; i<=stop[2]; ++i)
					current-=Eng->GetCurr(2,stop[0],stop[1],i);
			//x-current
			if (m_start_inside[1] && m_start_inside[2])
				for (unsigned int i=start[0]+1; i<=stop[0]; ++i)
					current-=Eng->GetCurr(0,i,start[1],start[2]);
			break;
		case 2:
			//x-current
			if (m_start_inside[1] && m_start_inside[2] && ends)
				for (unsigned int i=start[0]+1; i<=stop[0]; ++i)
					current+=Eng->GetCurr(0,i,startY,start[2]);
			//y-current
			if (m_stop_inside[0] && m_start_inside[2])
				for (unsigned int i=start[1]+1; i<=stop[1]; ++i)
					current+=Eng->GetCurr(1,stop[0],i%turn,start[2]);
			//x-current
			if (m_stop_inside[1] && m_stop_inside[2] && ends)
				for (unsigned int i=start[0]+1; i<=stop[0]; ++i)
					current-=Eng->GetCurr(0,i,stopY,stop[2]);
			//y-current
			if (m_start_inside[0] && m_stop_inside[2])
				for (unsigned int i=start[1]+1; i<=stop[1]; ++i)
					current-=Eng->GetCurr(1,start[0],i%turn,stop[2]);
			break;
		default:
			//this cannot happen...
			return 0.0;
		}
	}

	return current;
}
