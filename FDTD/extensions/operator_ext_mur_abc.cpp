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

#include "operator_ext_mur_abc.h"
#include "engine_ext_mur_abc.h"

#include "CSPropMaterial.h"

using std::endl;

Operator_Ext_Mur_ABC::Operator_Ext_Mur_ABC(Operator* op) : Operator_Ext_Wall_ABC(op)
{
	m_v_phase = 0.0;
}

Operator_Ext_Mur_ABC::~Operator_Ext_Mur_ABC()
{
}

Operator_Ext_Mur_ABC::Operator_Ext_Mur_ABC(Operator* op, Operator_Ext_Mur_ABC* op_ext) : Operator_Ext_Wall_ABC(op, op_ext)
{
	m_v_phase = op_ext->m_v_phase;
	SetDirection(op_ext->m_ny,op_ext->m_top);
}

Operator_Extension* Operator_Ext_Mur_ABC::Clone(Operator* op)
{
	return new Operator_Ext_Mur_ABC(op, this);
}

void Operator_Ext_Mur_ABC::SetDirection(int ny, bool top_ny)
{
	Operator_Ext_Wall_ABC::SetDirection(ny, top_ny);
	m_Mur_Coeff_nyP.Init("Mur_Coeff_nyP", m_numLines);
	m_Mur_Coeff_nyPP.Init("Mur_Coeff_nyPP", m_numLines);
}

bool Operator_Ext_Mur_ABC::BuildExtension()
{
	if (!HasDirection())
		return false;
	double dT = m_Op->GetTimestep();
	unsigned int pos[] = {0,0,0};
	pos[m_ny] = m_LineNr;
	double delta = fabs(m_Op->GetEdgeLength(m_ny,pos));
	double coord[] = {0,0,0};
	coord[0] = m_Op->GetDiscLine(0,pos[0]);
	coord[1] = m_Op->GetDiscLine(1,pos[1]);
	coord[2] = m_Op->GetDiscLine(2,pos[2]);

	double eps,mue;
	double c0t;

	if (m_LineNr==0)
		coord[m_ny] = m_Op->GetDiscLine(m_ny,pos[m_ny]) + delta/2 / m_Op->GetGridDelta();
	else
		coord[m_ny] = m_Op->GetDiscLine(m_ny,pos[m_ny]) - delta/2 / m_Op->GetGridDelta();

	int posBB[3];
	posBB[m_ny]  =pos[m_ny];
	posBB[m_nyPP]=-1;

	for (pos[m_nyP]=0; pos[m_nyP]<m_numLines[0]; ++pos[m_nyP])
	{
		posBB[m_nyP]=pos[m_nyP];
		std::vector<CSPrimitives*> vPrims = m_Op->GetPrimitivesBoundBox(
			posBB[0], posBB[1], posBB[2],
			CSProperties::MATERIAL
		);

		coord[m_nyP] = m_Op->GetDiscLine(m_nyP,pos[m_nyP]);
		for (pos[m_nyPP]=0; pos[m_nyPP]<m_numLines[1]; ++pos[m_nyPP])
		{
			coord[m_nyPP] = m_Op->GetDiscLine(m_nyPP,pos[m_nyPP]);
//			CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, CSProperties::MATERIAL, false);
			CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, vPrims, true);
			if (prop)
			{
				CSPropMaterial* mat = prop->ToMaterial();

				//nP
				eps = mat->GetEpsilonWeighted(m_nyP,coord);
				mue = mat->GetMueWeighted(m_nyP,coord);
				if (m_v_phase>0.0)
					c0t = m_v_phase * dT;
				else
					c0t = C0 * dT / sqrt(eps*mue);
				m_Mur_Coeff_nyP(pos[m_nyP], pos[m_nyPP]) = (c0t - delta) / (c0t + delta);

				//nPP
				eps = mat->GetEpsilonWeighted(m_nyPP,coord);
				mue = mat->GetMueWeighted(m_nyPP,coord);
				if (m_v_phase>0.0)
					c0t = m_v_phase * dT;
				else
					c0t = C0 * dT / sqrt(eps*mue);
				m_Mur_Coeff_nyPP(pos[m_nyP], pos[m_nyPP]) = (c0t - delta) / (c0t + delta);

			}
			else
			{
				if (m_v_phase>0.0)
					c0t = m_v_phase * dT;
				else
					c0t = C0 / sqrt(m_Op->GetBackgroundEpsR()*m_Op->GetBackgroundMueR()) * dT;
				m_Mur_Coeff_nyP (pos[m_nyP], pos[m_nyPP]) = (c0t - delta) / (c0t + delta);
				m_Mur_Coeff_nyPP(pos[m_nyP], pos[m_nyPP]) = m_Mur_Coeff_nyP(pos[m_nyP], pos[m_nyPP]);
			}
		}
	}

	// On the line shared with another Mur boundary, the voltage inward of this one is set by the other one,
	// after it was read here. Use only its last value (a coefficient of 0), otherwise the shared line gets a wrong
	// voltage even in a static field, and the magnetic field next to it increases forever.
	for (size_t n=0; n<m_Op->GetNumberOfExtentions(); ++n)
	{
		const Operator_Ext_Mur_ABC* other = dynamic_cast<const Operator_Ext_Mur_ABC*>(m_Op->GetExtension(n));
		if (other && (other->m_ny==m_nyP))
			for (unsigned int i=0; i<m_numLines[1]; ++i)
				m_Mur_Coeff_nyPP(other->m_LineNr, i) = 0;
		else if (other && (other->m_ny==m_nyPP))
			for (unsigned int i=0; i<m_numLines[0]; ++i)
				m_Mur_Coeff_nyP(i, other->m_LineNr) = 0;
	}
	return true;
}

Engine_Extension* Operator_Ext_Mur_ABC::CreateEngineExtention()
{
	Engine_Ext_Mur_ABC* eng_ext = new Engine_Ext_Mur_ABC(this);
	return eng_ext;
}


void Operator_Ext_Mur_ABC::ShowStat(std::ostream &ostr)  const
{
	Operator_Ext_Wall_ABC::ShowStat(ostr);
	if (m_v_phase>0.0)
		ostr << " Used phase velocity\t: " << m_v_phase << " (" << m_v_phase/C0 << " * c_0)" <<endl;
}
