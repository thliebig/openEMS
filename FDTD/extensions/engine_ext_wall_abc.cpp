/*
*	Copyright (C) 2010-2026 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#include "engine_ext_wall_abc.h"
#include "operator_ext_wall_abc.h"
#include "tools/useful.h"

#include <algorithm>
#include <stdexcept>

Engine_Ext_Wall_ABC::Engine_Ext_Wall_ABC(Operator_Ext_Wall_ABC* op_ext) : Engine_Extension(op_ext)
{
	m_numLines[0] = op_ext->m_numLines[0];
	m_numLines[1] = op_ext->m_numLines[1];
	m_ny = op_ext->m_ny;
	m_nyP = op_ext->m_nyP;
	m_nyPP = op_ext->m_nyPP;
	m_LineNr = op_ext->m_LineNr;
	m_LineNr_Shift = op_ext->m_LineNr_Shift;

	Engine_Ext_Wall_ABC::SetNumberOfThreads(1);
}

void Engine_Ext_Wall_ABC::SetNumberOfThreads(int nrThread)
{
	Engine_Extension::SetNumberOfThreads(nrThread);

	m_numX = AssignJobs2Threads(m_numLines[0],m_NrThreads,false);
	m_start.resize(m_NrThreads,0);
	m_start.at(0)=0;
	for (size_t n=1; n<m_numX.size(); ++n)
		m_start.at(n) = m_start.at(n-1) + m_numX.at(n-1);
}

Engine_Ext_Wall_ABC::Part Engine_Ext_Wall_ABC::ThreadPart(int threadID) const
{
	if (threadID>=m_NrThreads)
		return {0, 0, 0, 0};
	return {m_start.at(threadID), m_start.at(threadID) + m_numX.at(threadID), 0, m_numLines[1]};
}

Engine_Ext_Wall_ABC::Part Engine_Ext_Wall_ABC::BoxPart(const Engine_Box& box) const
{
	if ((m_LineNr<box.start[m_ny]) || (m_LineNr>=box.stop[m_ny]))
		return {0, 0, 0, 0};
	if ((m_LineNr_Shift<box.start[m_ny]) || (m_LineNr_Shift>=box.stop[m_ny]))
		throw std::logic_error(GetExtensionName() + ": a box holds the wall but not the line inward of it");
	return {box.start[m_nyP], std::min(box.stop[m_nyP], m_numLines[0]),
	        box.start[m_nyPP], std::min(box.stop[m_nyPP], m_numLines[1])};
}
