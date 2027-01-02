/*
*	Copyright (C) 2012 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#include "operator_ext_conductingsheet.h"
#include "tools/arraylib/array_nijk.h"
#include "tools/constants.h"
#include "operator_ext_surfaceimpedance.h"
#include "cond_sheet_parameter.h"

#include "CSPropConductingSheet.h"

#include <algorithm>
#include <set>

using std::cerr;
using std::endl;

Operator_Ext_ConductingSheet::Operator_Ext_ConductingSheet(Operator* op, double f_max) : Operator_Ext_LorentzMaterial(op)
{
	m_f_max = f_max;
}

Operator_Ext_ConductingSheet::Operator_Ext_ConductingSheet(Operator* op, Operator_Ext_ConductingSheet* op_ext) : Operator_Ext_LorentzMaterial(op, op_ext)
{
	m_f_max = op_ext->m_f_max;
}

Operator_Extension* Operator_Ext_ConductingSheet::Clone(Operator* op)
{
	return new Operator_Ext_ConductingSheet(op, this);
}

bool Operator_Ext_ConductingSheet::BuildExtension()
{
	bool any = false;
	for (CSProperties* prop : m_Op->GetGeometryCSX()->GetPropertyByType(CSProperties::CONDUCTINGSHEET))
		for (CSPrimitives* prim : prop->GetAllPrimitives())
			any = any || !Operator_Ext_SurfaceImpedance::IsHandled(m_Op, prim);
	if (!any)
		return false;
	const Operator_Ext_SurfaceImpedance* solid = NULL;
	for (size_t i=0; i<m_Op->GetNumberOfExtentions(); ++i)
		if (const auto* ext = dynamic_cast<const Operator_Ext_SurfaceImpedance*>(m_Op->GetExtension(i)))
			solid = ext;

	double dT = m_Op->GetTimestep();
	unsigned int pos[] = {0,0,0};
	double coord[3];
	unsigned int numLines[3] = {m_Op->GetNumberOfLines(0,true),m_Op->GetNumberOfLines(1,true),m_Op->GetNumberOfLines(2,true)};

	m_Order = 0;
	std::vector<unsigned int> v_pos[3];
	ArrayLib::ArrayNIJK<int8_t> tanDir("tanDir", numLines);
	std::fill(tanDir.data(), tanDir.data()+tanDir.size(), -1); //deactivate by default
	ArrayLib::ArrayNIJK<float> Conductivity("Conductivity", numLines);
	ArrayLib::ArrayNIJK<float> Thickness("Thickness", numLines);

	CSPrimitives* cs_sheet = NULL;
	double box[6];
	int nP, nPP;
	bool b_pos_on;
	bool disable_pos;
	unsigned int first, last;   // of a closed mesh
	// fallbacks to PEC, reported once each after the scan instead of once per edge
	std::set<unsigned int> notPlanar;  // primitive IDs
	std::set<unsigned int> zeroValue;  // property IDs
	PrimitiveLookup sheets(m_Op, CSProperties::CONDUCTINGSHEET);
	PrimitiveLookup lookup(m_Op, CSProperties::MATERIAL | CSProperties::METAL);
	for (pos[0]=0; pos[0]<numLines[0]; ++pos[0])
	{
		for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
		{
			for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
			{
				if (sheets.Near(pos).empty())
					continue;
				const std::vector<CSPrimitives*>& vPrims = lookup.Near(pos);
				b_pos_on = false;
				// disable conducting sheet model inside a pml, and on the last lines
				disable_pos = m_Op->IsInPML(pos);
				for (int m=0;m<3;++m)
					if (pos[m]+1>=numLines[m])
						disable_pos = true;

				for (int n=0; n<3; ++n)
				{
					nP = (n+1)%3;
					nPP = (n+2)%3;

					if (m_Op->IsLumpedEdge(n,pos) || (m_Op->GetYeeCoords(n,pos,coord,false)==false))
						continue;

					// Ez at r==0 not supported --> set to PEC
					if (m_CC_R0_included && (n==2) && (pos[0]==0))
						disable_pos = true;

//					CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord,(CSProperties::PropertyType)(CSProperties::METAL | CSProperties::MATERIAL), false, &cs_sheet);
					CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, vPrims, false, &cs_sheet);
					CSPropConductingSheet* cs_prop = dynamic_cast<CSPropConductingSheet*>(prop);
					if (cs_prop)
					{
						if (cs_sheet==NULL)
							return false; //sanity check, this should never happen
						if (Operator_Ext_SurfaceImpedance::IsHandled(m_Op, cs_sheet))
							continue;
						// one loss model per edge: on a solid conductor the sheet is a part of that. Other metal stays PEC
						if ((solid && solid->HasLoss(n, pos)) || ((m_Op->GetVV(n,pos[0],pos[1],pos[2])==0) && (m_Op->GetVI(n,pos[0],pos[1],pos[2])==0)))
						{
							cs_sheet->SetPrimitiveUsed(true);
							continue;
						}
						if (cs_sheet->GetDimension()!=2)
						{
							notPlanar.insert(cs_sheet->GetID());
							m_Op->SetPEC(n, pos);
							++m_Op->m_Nr_PEC[n];
							continue;
						}
						cs_sheet->SetPrimitiveUsed(true);

						if (disable_pos)
						{
							m_Op->SetPEC(n, pos);
							++m_Op->m_Nr_PEC[n];
							continue;
						}

						Conductivity(n, pos[0], pos[1], pos[2]) = cs_prop->GetConductivity();
						Thickness(n, pos[0], pos[1], pos[2]) = cs_prop->GetThickness();

						if ((Conductivity(n, pos[0], pos[1], pos[2])<=0) || (Thickness(n, pos[0], pos[1], pos[2])<=0))
						{
							zeroValue.insert(cs_prop->GetID());
							m_Op->SetPEC(n, pos);
							++m_Op->m_Nr_PEC[n];
							continue;
						}

						cs_sheet->GetBoundBox(box);
						if (box[2*nP]!=box[2*nP+1])
							tanDir(n, pos[0], pos[1], pos[2]) = nP;
						if (box[2*nPP]!=box[2*nPP+1])
							tanDir(n, pos[0], pos[1], pos[2]) = nPP;
						b_pos_on = true;
					}
				}
				if (b_pos_on)
				{
					for (int n=0; n<3; ++n)
						v_pos[n].push_back(pos[n]);
				}
			}
		}
	}

	for (unsigned int id : notPlanar)
	{
		CSPrimitives* prim = m_Op->GetGeometryCSX()->GetPrimitiveByID(id);
		cerr << "Operator_Ext_ConductingSheet::BuildExtension: A conducting sheet primitive (ID: " << id << ") has no surface (dimension: "
		     << prim->GetDimension() << "), fallback to PEC!" << endl;
	}
	for (unsigned int id : zeroValue)
		cerr << "Operator_Ext_ConductingSheet::BuildExtension: Warning: Zero conductivity or thickness in conducting sheet \"" << m_Op->GetGeometryCSX()->GetProperty(id)->GetName() << "\"... fallback to PEC!" << endl;

	size_t numCS = v_pos[0].size();
	if (numCS==0)
		return false;

	m_LM_Count.push_back(numCS);
	m_LM_Count.push_back(numCS);

	m_Order	= 2;
	m_volt_ADE_On = new bool[m_Order];
	m_volt_ADE_On[0] = m_volt_ADE_On[1]=true;
	m_curr_ADE_On = new bool[m_Order];
	m_curr_ADE_On[0] = m_curr_ADE_On[1]=false;

	m_volt_Lor_ADE_On = new bool[m_Order];
	m_volt_Lor_ADE_On[0] = m_volt_Lor_ADE_On[1]=false;
	m_curr_Lor_ADE_On = new bool[m_Order];
	m_curr_Lor_ADE_On[0] = m_curr_Lor_ADE_On[1]=false;

	m_LM_pos = new unsigned int**[m_Order];
	m_LM_pos[0] = new unsigned int*[3];
	m_LM_pos[1] = new unsigned int*[3];

	v_int_ADE = new FDTD_FLOAT**[m_Order];
	v_ext_ADE = new FDTD_FLOAT**[m_Order];

	v_int_ADE[0] = new FDTD_FLOAT*[3];
	v_ext_ADE[0] = new FDTD_FLOAT*[3];
	v_int_ADE[1] = new FDTD_FLOAT*[3];
	v_ext_ADE[1] = new FDTD_FLOAT*[3];

	for (int n=0; n<3; ++n)
	{
		m_LM_pos[0][n] = new unsigned int[numCS];
		m_LM_pos[1][n] = new unsigned int[numCS];
		for (size_t i=0; i<numCS; ++i)
		{
			m_LM_pos[0][n][i] = v_pos[n].at(i);
			m_LM_pos[1][n][i] = v_pos[n].at(i);
		}
		v_int_ADE[0][n]  = new FDTD_FLOAT[numCS];
		v_int_ADE[1][n]  = new FDTD_FLOAT[numCS];
		v_ext_ADE[0][n]  = new FDTD_FLOAT[numCS];
		v_ext_ADE[1][n]  = new FDTD_FLOAT[numCS];
	}

	float w_stop = m_f_max*2*PI;
	float Omega_max=0;
	float G0, w0;
	float wtl; //width to length factor
	float factor=1;
	int t_dir=0; //tangential sheet direction
	unsigned int tpos[] = {0,0,0};
	unsigned int optParaPos;
	// the sheet covers the cell between the edges along t at p and one further along n: they are in the sheet, or one of
	// them in metal that lies on it
	auto isSheet = [&](int n, int t, const unsigned int p[3]) {
		unsigned int next[3] = {p[0], p[1], p[2]};
		++next[n];
		const bool a = tanDir(t, p[0], p[1], p[2])>=0, b = (next[n]<numLines[n]) && (tanDir(t, next[0], next[1], next[2])>=0);
		auto metal = [&](const unsigned int q[3]) {
			return (solid && solid->HasLoss(t, q)) || ((m_Op->GetVV(t,q[0],q[1],q[2])==0) && (m_Op->GetVI(t,q[0],q[1],q[2])==0));
		};
		return (a && b) || (a && (next[n]<numLines[n]) && metal(next)) || (b && metal(p));
	};
	for (size_t i=0;i<numCS;++i)
	{
		pos[0]=m_LM_pos[0][0][i];pos[1]=m_LM_pos[0][1][i];pos[2]=m_LM_pos[0][2][i];
		tpos[0]=pos[0];tpos[1]=pos[1];tpos[2]=pos[2];
		for (int n=0;n<3;++n)
		{
			tpos[0]=pos[0];tpos[1]=pos[1];tpos[2]=pos[2];
			t_dir = tanDir(n, pos[0], pos[1], pos[2]);
			G0 = Conductivity(n, pos[0], pos[1], pos[2])*Thickness(n, pos[0], pos[1], pos[2]);
			w0 = 8.0/ G0 / Thickness(n, pos[0], pos[1], pos[2])/MUE0;
			Omega_max = w_stop/w0;
			for (optParaPos=0;optParaPos<numOptPara;++optParaPos)
				if (omega_stop[optParaPos]>Omega_max)
					break;
			if (optParaPos>=numOptPara)
			{
				cerr << "Operator_Ext_ConductingSheet::BuildExtension(): Error, conductor thickness, conductivity or max. simulation frequency of interest is too high! Check parameter!" << endl;
				cerr << " --> max f: " << m_f_max << "Hz,  Conductivity: " << Conductivity(n, pos[0], pos[1], pos[2]) << "S/m, Thickness " << Thickness(n, pos[0], pos[1], pos[2])*1e6 << "um" << endl;
				optParaPos = numOptPara-1;
			}
			v_int_ADE[0][n][i]=0;
			v_ext_ADE[0][n][i]=0;
			v_int_ADE[1][n][i]=0;
			v_ext_ADE[1][n][i]=0;
			if (t_dir>=0)
			{
				// the width at the middle of the edge, for a radial one not that at its first node
				wtl = m_Op->GetEdgeLength(n,pos)/((n==0) ? m_Op->GetEdgeLength(t_dir,pos,true) : m_Op->GetNodeWidth(t_dir,pos));
				factor = isSheet(n, t_dir, tpos) ? 1 : 2;
				if ((tpos[t_dir]==0) && m_Op->GetClosedMeshLines(t_dir, first, last))
					tpos[t_dir] = last;   // the same line
				--tpos[t_dir];
				if (!isSheet(n, t_dir, tpos))
					factor = 2;

				const double scale = factor*wtl/G0;
				const double L[2] = {l1[optParaPos]*scale/w0, l2[optParaPos]*scale/w0};
				const double R[2] = {r1[optParaPos]*scale, r2[optParaPos]*scale};
				double G = g[optParaPos]/scale;

				// a branch that is a resistor within the timestep (thin films) is a part of G. The other ones need their
				// capacitance on top of that of the edge: their explicit update is stable with it
				bool branch[2];
				double sumInvL = 0;
				for (int o=0; o<2; ++o)
				{
					branch[o] = (R[o]*dT <= 2*L[o]);
					if (branch[o])
						sumInvL += 1/L[o];
					else
						G += 1/R[o];
				}
				FDTD_FLOAT C_edge, G_edge;
				m_Op->GetECPair(0, n, pos, C_edge, G_edge);
				const double ec[4] = {C_edge + dT*dT/4.0*sumInvL, G, 0, 0};
				m_Op->SetEC(n, pos, (1u<<Operator::EC_CAP) | (1u<<Operator::EC_CON), ec);
				m_Op->Calc_ECVoltagePos(n,pos);

				for (int o=0; o<2; ++o)
				{
					if (!branch[o])
						continue;
					v_int_ADE[o][n][i] = (2.0*L[o]-dT*R[o])/(2.0*L[o]+dT*R[o]);
					v_ext_ADE[o][n][i] = dT/(L[o]+dT*R[o]/2.0)*m_Op->GetVI(n,pos[0],pos[1],pos[2]);
				}
			}
		}
	}
	return true;
}
