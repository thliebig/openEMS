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

#include "operator_ext_impedance_abc.h"
#include "engine_ext_impedance_abc.h"

#include "FDTD/operator_cylindermultigrid.h"

#include <algorithm>
#include <cmath>

using std::endl;

Operator_Ext_Impedance_ABC::Operator_Ext_Impedance_ABC(Operator* op) : Operator_Ext_Wall_ABC(op)
{
}

Operator_Ext_Impedance_ABC::~Operator_Ext_Impedance_ABC()
{
}

Operator_Ext_Impedance_ABC::Operator_Ext_Impedance_ABC(Operator* op, Operator_Ext_Impedance_ABC* op_ext) : Operator_Ext_Wall_ABC(op, op_ext)
{
	m_Z = op_ext->m_Z;
	m_IsSubGrid = true;   // only a multi-grid clones its extensions, for its sub-grid
	SetDirection(op_ext->m_ny,op_ext->m_top);
}

Operator_Extension* Operator_Ext_Impedance_ABC::Clone(Operator* op)
{
	return new Operator_Ext_Impedance_ABC(op, this);
}

void Operator_Ext_Impedance_ABC::SetDirection(int ny, bool top_ny)
{
	Operator_Ext_Wall_ABC::SetDirection(ny, top_ny);
	m_vv[0].Init("IMP_vv_nyP", m_numLines);
	m_vv[1].Init("IMP_vv_nyPP", m_numLines);
	m_vi[0].Init("IMP_vi_nyP", m_numLines);
	m_vi[1].Init("IMP_vi_nyPP", m_numLines);
	m_iv.Init("IMP_iv", m_numLines);
}

bool Operator_Ext_Impedance_ABC::BuildExtension()
{
	if (!HasDirection())
		return false;
	const double dT = m_Op->GetTimestep();
	const int dir[2] = {m_nyP, m_nyPP};

	m_WrapAxis = -1;
	if (const Operator_Cylinder* cyl = dynamic_cast<const Operator_Cylinder*>(m_Op))
		if (cyl->GetClosedAlpha())
			for (int a=0; a<2; ++a)
				if (dir[a]==1)
					m_WrapAxis = a;

	m_SplitLine = m_SubGridLine = 0;
	if (m_ny==2)
	{
		if (const Operator_CylinderMultiGrid* mg = dynamic_cast<const Operator_CylinderMultiGrid*>(m_Op))
			m_SplitLine = mg->GetSplitPos()-1;
		if (m_IsSubGrid)
			m_SubGridLine = m_numLines[0]-2;
	}

	unsigned int ij[2];
	for (ij[0]=0; ij[0]<m_numLines[0]; ++ij[0])
		for (ij[1]=0; ij[1]<m_numLines[1]; ++ij[1])
		{
			unsigned int pos[3], inner[3], next[3];
			pos[m_ny] = m_LineNr;
			inner[m_ny] = std::min(m_LineNr, m_LineNr_Shift);   // the currents in the half cell
			next[m_ny] = m_LineNr_Shift;
			for (int a=0; a<2; ++a)
				pos[dir[a]] = inner[dir[a]] = next[dir[a]] = ij[a];

			const bool pml = m_Op->IsInPML(pos);
			for (int c=0; c<2; ++c)
			{
				m_vv[c](ij[0], ij[1]) = 0;
				m_vi[c](ij[0], ij[1]) = 0;
				const int t = dir[c], u = dir[1-c];
				// no edge, or an edge on the adjacent wall too (line 0 of a closed alpha axis is a copy, see the engine)
				if ((ij[c]+1>=m_numLines[c]) || (ij[1-c]==0) || (ij[1-c]+1>=m_numLines[1-c]))
					continue;
				// in a PML the wall is metal, as behind it; else the operator has left it open but for the metal of the model
				if (pml || (m_Op->GetVI(t, pos)==0))
					continue;
				// the operator's circuit values on a wall are those of a whole cell
				const double C_cell = m_Op->GetEC(Operator::EC_CAP, t, pos);
				const double L = m_Op->GetEC(Operator::EC_IND, u, inner);
				if (!(C_cell>0) || !(L>0))
					continue;
				const double G_wall = (m_Z>0.0) ? m_Op->GetEdgeLength(u, pos, true) / (m_Z*m_Op->GetEdgeLength(t, pos)) : sqrt(C_cell/L);
				// half of the cell, but all of a lumped element
				const double share = m_Op->IsLumpedEdge(t, pos) ? 1 : 0.5;
				const double C = share*C_cell;
				const double G = share*m_Op->GetEC(Operator::EC_CON, t, pos) + G_wall;
				m_vv[c](ij[0], ij[1]) = (C/dT - G/2) / (C/dT + G/2);
				m_vi[c](ij[0], ij[1]) = 1 / (C/dT + G/2);
			}

			// the normal current on the wall, over the half cell: the face spanned by the edges of (i, j)
			m_iv(ij[0], ij[1]) = 0;
			// beside a magnetic wall it is 0, as one line further in
			if ((ij[0]+1<m_numLines[0]) && (ij[1]+1<m_numLines[1]) && (m_Op->GetIV(m_ny, next)!=0))
			{
				const double L = m_Op->GetEC(Operator::EC_IND, m_ny, pos);
				if (L>0)
					m_iv(ij[0], ij[1]) = dT / (2*L);
			}
		}

	// for the main update the wall is an electric one
	bool walls[6] = {false, false, false, false, false, false};
	walls[2*m_ny+m_top] = true;
	m_Op->ApplyElectricBC(walls);
	return true;
}

Engine_Extension* Operator_Ext_Impedance_ABC::CreateEngineExtention()
{
	Engine_Ext_Impedance_ABC* eng_ext = new Engine_Ext_Impedance_ABC(this);
	return eng_ext;
}


void Operator_Ext_Impedance_ABC::ShowStat(std::ostream &ostr)  const
{
	Operator_Ext_Wall_ABC::ShowStat(ostr);
	if (m_Z>0.0)
		ostr << " Wave impedance\t: " << m_Z << " Ohm" << endl;
}
