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

#include "operator_ext_wall_abc.h"
#include "FDTD/operator.h"

using std::cerr;
using std::endl;

Operator_Ext_Wall_ABC::Operator_Ext_Wall_ABC(Operator* op) : Operator_Extension(op)
{
	Initialize();
}

Operator_Ext_Wall_ABC::Operator_Ext_Wall_ABC(Operator* op, Operator_Ext_Wall_ABC* op_ext) : Operator_Extension(op, op_ext)
{
	Initialize();
}

void Operator_Ext_Wall_ABC::Initialize()
{
	m_ny = -1;
	m_nyP = -1;
	m_nyPP = -1;
	m_top = false;
	m_LineNr = 0;
	m_LineNr_Shift = 0;

	m_numLines[0]=0;
	m_numLines[1]=0;
}

void Operator_Ext_Wall_ABC::SetDirection(int ny, bool top_ny)
{
	if ((ny<0) || (ny>2))
		return;

	m_ny = ny;
	m_top = top_ny;
	m_nyP = (ny+1)%3;
	m_nyPP = (ny+2)%3;
	if (!top_ny)
	{
		m_LineNr = 0;
		m_LineNr_Shift = 1;
	}
	else
	{
		m_LineNr = m_Op->GetNumberOfLines(m_ny,true)-1;
		m_LineNr_Shift = m_Op->GetNumberOfLines(m_ny,true) - 2;
	}

	m_numLines[0] = m_Op->GetNumberOfLines(m_nyP,true);
	m_numLines[1] = m_Op->GetNumberOfLines(m_nyPP,true);
}

bool Operator_Ext_Wall_ABC::HasDirection() const
{
	if (m_ny>=0)
		return true;
	cerr << GetExtensionName() << ": Warning, Extension not initialized! Use SetDirection!! Abort build!!" << endl;
	return false;
}

bool Operator_Ext_Wall_ABC::IsCylinderCoordsSave(bool closedAlpha, bool R0_included) const
{
	if ((m_ny==0) && (!m_top) && (R0_included || closedAlpha))
		return false;
	if ((m_ny==1) && (closedAlpha))
		return false;
	return true;
}

bool Operator_Ext_Wall_ABC::IsCylindricalMultiGridSave(bool child) const
{
	if (m_ny==2) //always allow in z-direction
		return true;
	if ((m_ny==0) && (m_top) && (!child)) //if top r-direction and is not a child grid allow the ABC...
		return true;
	//in all other cases this ABC is not save to use in CylindricalMultiGrid
	return false;
}

void Operator_Ext_Wall_ABC::ShowStat(std::ostream &ostr)  const
{
	Operator_Extension::ShowStat(ostr);
	std::string XYZ[3] = {"x","y","z"};
	ostr << " Active direction\t: " << XYZ[m_ny] << " at line: " << m_LineNr << endl;
}
