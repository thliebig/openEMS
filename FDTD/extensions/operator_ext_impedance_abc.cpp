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
#include "operator_ext_upml.h"

#include "FDTD/operator_cylindermultigrid.h"
#include "CSPropConductingSheet.h"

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

	Operator_Ext_UPML* upml = NULL;   // any of them: all know the grading of all sides
	for (size_t n=0; n<m_Op->GetNumberOfExtentions(); ++n)
		if (Operator_Ext_UPML* ext = dynamic_cast<Operator_Ext_UPML*>(m_Op->GetExtension(n)))
			upml = ext;
	for (int a=0; a<2; ++a)
	{
		const int lo = m_Op->GetBCSize(2*dir[a]), hi = m_Op->GetBCSize(2*dir[a]+1);
		m_Lo[a] = (upml && (lo>0)) ? lo+1 : 0;
		m_Hi[a] = m_numLines[a] - ((upml && (hi>0)) ? hi+1 : 0);
	}
	if (HasPML())
	{
		for (int c=0; c<3; ++c)
		{
			m_pmlF[c].Init("IMP_pmlF", m_numLines);
			m_pmlW[c].Init("IMP_pmlW", m_numLines);
			m_pmlWo[c].Init("IMP_pmlWo", m_numLines);
		}
		m_pmlII.Init("IMP_pmlII", m_numLines);
	}

	// The conductance of a conducting sheet along the edge n of the wall, INFINITY: metal. Its own model is built later, and
	// the voltage is set here. It is in parallel to the wall, so a film is right as well as copper
	const bool sheets = m_Op->GetGeometryCSX()->GetQtyPropertyType(CSProperties::CONDUCTINGSHEET)>0;
	PrimitiveLookup lookup(m_Op, CSProperties::MATERIAL | CSProperties::METAL);
	auto sheetConductance = [&](int n, int u, unsigned int p[3]) -> double {
		double coord[3];
		// a lumped element replaces the sheet
		if (!sheets || m_Op->IsLumpedEdge(n, p) || !m_Op->GetYeeCoords(n, p, coord, false))
			return 0;
		const std::vector<CSPrimitives*>& prims = lookup.Near(p);
		CSPrimitives* prim = NULL;
		auto find = [&]() {
			return dynamic_cast<CSPropConductingSheet*>(m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, prims, false, &prim));
		};
		CSPropConductingSheet* sheet = find();
		if (!sheet)
			return 0;
		const double G = sheet->GetConductivity()*sheet->GetThickness();
		if ((prim->GetDimension()!=2) || !(G>0))
			return INFINITY;
		// the part of the cell that it covers, on each side of the edge. GetYeeCoords() may have moved the angle by 2 pi
		const double lo = m_Op->GetDiscLine(u, p[u]-1, true), line = m_Op->GetDiscLine(u, p[u]), hi = m_Op->GetDiscLine(u, p[u], true);
		double part = 0;
		for (double side : {lo, hi})
		{
			coord[u] = side;
			if (find()==sheet)
				part += fabs(side-line)/(hi-lo);
		}
		// on none: it ends on the wall, in the half cell
		const int w = (part>0) ? u : m_ny;
		const double width = (n==0) ? m_Op->GetEdgeLength(w, p, true) : m_Op->GetNodeWidth(w, p);
		return G * ((part>0) ? part : 0.5)*width / m_Op->GetEdgeLength(n, p);
	};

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

			const bool pml = InPML(ij[0], ij[1]);
			double kappa_v[3], kappa_i[3];   // 0 along the normal of the wall
			for (int c=0; c<2; ++c)
			{
				m_vv[c](ij[0], ij[1]) = 0;
				m_vi[c](ij[0], ij[1]) = 0;
				const int t = dir[c], u = dir[1-c];
				// no edge, or an edge on the adjacent wall too (line 0 of a closed alpha axis is a copy, see the engine)
				if ((ij[c]+1>=m_numLines[c]) || (ij[1-c]==0) || (ij[1-c]+1>=m_numLines[1-c]))
					continue;
				// the operator has left the wall open but for the metal of the model
				const double G_sheet = sheetConductance(t, u, pos);
				if ((m_Op->GetVI(t, pos)==0) || std::isinf(G_sheet))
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
				const double G = share*m_Op->GetEC(Operator::EC_CON, t, pos) + G_wall + G_sheet;
				m_vv[c](ij[0], ij[1]) = (C/dT - G/2) / (C/dT + G/2);
				m_vi[c](ij[0], ij[1]) = 1 / (C/dT + G/2);
				if (pml)
				{
					upml->GetKappa(t, pos, kappa_v, kappa_i);
					const double div = 2*EPS0 + kappa_v[u]*dT;
					m_pmlF[c](ij[0], ij[1])  = (2*EPS0 - kappa_v[u]*dT) / div;
					m_pmlW[c](ij[0], ij[1])  = (2*EPS0 + kappa_v[t]*dT) / div;
					m_pmlWo[c](ij[0], ij[1]) = (2*EPS0 - kappa_v[t]*dT) / div;
				}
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
			if (pml)
			{
				upml->GetKappa(m_ny, pos, kappa_v, kappa_i);
				const double div = 2*EPS0 + kappa_i[m_nyP]*dT, divF = 2*EPS0 + kappa_i[m_nyPP]*dT;
				m_pmlII(ij[0], ij[1]) = (2*EPS0 - kappa_i[m_nyP]*dT) / div;
				m_iv(ij[0], ij[1]) *= 2*EPS0 / div;
				m_pmlF[2](ij[0], ij[1]) = (2*EPS0 - kappa_i[m_nyPP]*dT) / divF;
				m_pmlW[2](ij[0], ij[1]) = m_pmlWo[2](ij[0], ij[1]) = 2*EPS0 / divF;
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
