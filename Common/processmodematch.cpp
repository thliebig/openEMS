/*
*	Copyright (C) 2010 Thorsten Liebig (Thorsten.Liebig@gmx.de)
*	Copyright (C) 2025 Gadi Lahav <gadi@rfwithcare.com>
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

#include "processmodematch.h"
#include "CSFunctionParser.h"
#include "Common/operator_base.h"

using namespace std;

ProcessModeMatch::ProcessModeMatch(Engine_Interface_Base* eng_if) : ProcessIntegral(eng_if)
{
	m_ny = 0;
	m_ModeFieldType = 0;
	for (int n=0; n<2; ++n)
	{
		m_ModeParser[n] = new CSFunctionParser();
	}
	delete[] m_Results;
	m_Results = new double[2];
	m_WeightFile.clear();
	m_WeightOrigin[0] = m_WeightOrigin[1] = m_WeightOrigin[2] = 0.0;
}

ProcessModeMatch::~ProcessModeMatch()
{
	for (int n=0; n<2; ++n)
	{
		delete m_ModeParser[n];
	}
	Reset();
}

string ProcessModeMatch::GetIntegralName(int row) const
{
	if (row==0)
	{
		if (m_ModeFieldType==0)
			return "voltage";
		if (m_ModeFieldType==1)
			return "current";
	}
	if (row==1)
	{
		return "mode_purity";
	}
	return "unknown";
}

string ProcessModeMatch::GetProcessingName() const
{
	if (m_ModeFieldType==0)
		return "voltage mode matching";
	if (m_ModeFieldType==1)
		return "current mode matching";
	return "unknown mode matching";
}

void ProcessModeMatch::InitProcess()
{
	if (!Enabled) return;

	if (m_Eng_Interface==NULL)
	{
		cerr << "ProcessModeMatch::InitProcess: Error, Engine_Interface is NULL, abort mode matching..." << endl;
		Enabled=false;
		return;
	}
	m_Eng_Interface->SetInterpolationType(Engine_Interface_Base::NODE_INTERPOLATE);

	bool dualMesh = m_ModeFieldType==1;
	int Dump_Dim=0;
	m_ny = -1;
	for (int n=0; n<3; ++n)
	{
		if (start[n]>stop[n])
		{
			unsigned int help=start[n];
			start[n]=stop[n];
			stop[n]=help;
		}

		//exclude boundaries from mode-matching, a closed direction has none
		if (!IsClosed(n))
		{
			if (start[n]==0)
				++start[n];
			if (stop[n]==Op->GetNumberOfLines(n)-1)
				--stop[n];
			else if ((dualMesh) && (stop[n]>(start[n]+1)))
				// stop is on the end of the box,
				// the dual mesh add half a cell and would go beyond the box
				--stop[n];
		}

		if (stop[n]!=start[n])
			++Dump_Dim;

		if (stop[n] == start[n])
			m_ny = n;
	}

	if ((Dump_Dim!=2) || (m_ny<0))
	{
		cerr << "ProcessModeMatch::InitProcess(): Warning Mode Matching Integration Box \"" << m_filename << "\" is not a surface (found dimension: " << Dump_Dim << ")" << endl;
		SetEnable(false);
		Reset();
		return;
	}

	int nP = (m_ny+1)%3;
	int nPP = (m_ny+2)%3;
	m_numLines[0] = stop[nP] - start[nP] + 1;
	m_numLines[1] = stop[nPP] - start[nPP] + 1;

	// Check that this isn't a custom mode, before running this test
	if (m_WeightFile.empty())
	{
		for (int n=0; n<2; ++n)
		{
			int ny = (m_ny+n+1)%3;
			int res = m_ModeParser[n]->Parse(m_WeightFunction[ny], "x,y,z,rho,a,r,t");
			if (res >= 0)
			{
				cerr << "ProcessModeMatch::InitProcess(): Warning, an error occurred parsing the mode matching function (see below) ..." << endl;
				cerr << m_WeightFunction[ny] << "\n" << string(res, ' ') << "^\n" << m_ModeParser[n]->ErrorMsg() << "\n";
				SetEnable(false);
				Reset();
			}
		}
	}

	m_ModeDist.Init("ModeDist", {2, m_numLines[0], m_numLines[1]});

	unsigned int pos[3] = {0,0,0};
	double discLine[3] = {0,0,0};
	double var[7];
	pos[m_ny] = start[m_ny];
	discLine[m_ny] = Op->GetDiscLine(m_ny,pos[m_ny],dualMesh);
	double norm = 0;
	double area = 0;

	// If necessary, load the HDF5 mode file now
	CSModeData modeFile;
	if (!m_WeightFile.empty())
	{
		if (!modeFile.ReadFromHDF5(m_WeightFile))
		{
			cerr << "ProcessModeMatch::InitProcess(): Error loading mode file '" << m_WeightFile << "', disabling probe." << endl;
			SetEnable(false);
			Reset();
			return;
		}
	}

	for (unsigned int posP = 0; posP < m_numLines[0]; ++posP)
	{
		pos[nP] = start[nP] + posP;
		discLine[nP] = Op->GetDiscLine(nP,pos[nP],dualMesh);
		for (unsigned int posPP = 0; posPP<m_numLines[1]; ++posPP)
		{
			pos[nPP] = start[nPP] + posPP;
			discLine[nPP] = Op->GetDiscLine(nPP,pos[nPP],dualMesh);

			// Convert the mesh coordinates to Cartesian first, then apply the local
			// coordinate origin, then derive all variables from the shifted point.
			// This must stay identical to CSPropExcitation::GetWeightedExcitation(),
			// otherwise the excited and the probed mode differ and the mode match
			// silently degrades.
			double cart[3] = {discLine[0], discLine[1], discLine[2]};
			if (m_Mesh_Type == CYLINDRICAL_MESH)
			{
				cart[0] = discLine[0] * cos(discLine[1]); // x = rho*cos(a)
				cart[1] = discLine[0] * sin(discLine[1]); // y = rho*sin(a)
			}

			// m_WeightOrigin is a Cartesian point, for any mesh type
			double lx = cart[0] - m_WeightOrigin[0];
			double ly = cart[1] - m_WeightOrigin[1];
			double lz = cart[2] - m_WeightOrigin[2];

			var[0] = lx; // x
			var[1] = ly; // y
			var[2] = lz; // z
			var[3] = sqrt(lx*lx + ly*ly); // rho = sqrt(x^2 + y^2)
			var[4] = atan2(ly, lx); // a = atan(y,x)
			var[5] = sqrt(lx*lx + ly*ly + lz*lz); // r
			var[6] = asin(1)-atan(lz/var[3]); //theta (t)

			area = Op->GetNodeArea(m_ny,pos,dualMesh);

			if (!m_WeightFile.empty())
			{
				auto fields = modeFile.LinInterp2(var[nP], var[nPP]);
				m_ModeDist(0, posP, posPP) = fields[0];
				m_ModeDist(1, posP, posPP) = fields[1];
			}
			else
				for (int n = 0; n < 2; ++n)
				{
					m_ModeDist(n, posP, posPP) = m_ModeParser[n]->Eval(var);
					if ((std::isnan(m_ModeDist(n, posP, posPP))) || (std::isinf(m_ModeDist(n, posP, posPP))))
						m_ModeDist(n, posP, posPP) = 0.0;
				}

			for (int n=0; n<2; ++n)
				norm += pow(m_ModeDist(n, posP, posPP),2) * area;

		}
	}

	norm = sqrt(norm);
	// normalize template function...
	for (unsigned int posP = 0; posP<m_numLines[0]; ++posP)
		for (unsigned int posPP = 0; posPP<m_numLines[1]; ++posPP)
		{
			for (int n=0; n<2; ++n)
			{
				m_ModeDist(n, posP, posPP) /= norm;
			}
		}

	ProcessIntegral::InitProcess();
}

void ProcessModeMatch::Reset()
{
	ProcessIntegral::Reset();
	m_ModeDist.Reset();
}

void ProcessModeMatch::SetWeightFunction(int ny, string function)
{
	if ((ny<0) || (ny>2)) return;
	m_WeightFunction[ny] = function;

	this->m_WeightFile.clear();
}

void ProcessModeMatch::SetFieldType(int type)
{
	m_ModeFieldType = type;
	if ((type<0) || (type>1))
		cerr << "ProcessModeMatch::SetFieldType: Warning, unknown field type..." << endl;
}

double* ProcessModeMatch::CalcMultipleIntegrals()
{
	double value = 0;
	double field = 0;
	double purity = 0;
	double area = 0;
	bool dualMesh = m_ModeFieldType==1;

	int nP = (m_ny+1)%3;
	int nPP = (m_ny+2)%3;

	unsigned int pos[3] = {0,0,0};
	pos[m_ny] = start[m_ny];

	double out[3]={0,0,0};

	for (unsigned int posP = 0; posP<m_numLines[0]; ++posP)
	{
		pos[nP] = start[nP] + posP;
		for (unsigned int posPP = 0; posPP<m_numLines[1]; ++posPP)
		{
			pos[nPP] = start[nPP] + posPP;
			area = Op->GetNodeArea(m_ny,pos,dualMesh);
			if (m_ModeFieldType==0)
				m_Eng_Interface->GetEField(pos,out);
			if (m_ModeFieldType==1)
				m_Eng_Interface->GetHField(pos,out);

			for (int n=0; n<2; ++n)
			{
				field = out[(m_ny+n+1)%3];
				value += field * m_ModeDist(n, posP, posPP) * area;
				purity += field*field * area;
			}
		}
	}
	if (purity!=0)
		m_Results[1] = value*value/purity;
	else
		m_Results[1] = 0;
	m_Results[0] = value;
	return m_Results;
}

void ProcessModeMatch::SetWeightFile(std::string fileName)
{
	m_WeightFile = fileName;
}
