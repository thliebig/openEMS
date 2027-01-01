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

#include <fstream>
#include <atomic>
#include <cstring>
#include <memory>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include <algorithm>
#include <stdexcept>
#include "operator.h"
#include "tools/useful.h"
#include "engine.h"
#include "engine_sse.h"
#include "engine_cpu.h"
#include "engine_gpu.h"
#include "gpu_backend.h"
#include "extensions/operator_extension.h"
#include "extensions/operator_ext_excitation.h"
#include "Common/processfields.h"
#include "tools/vtk_file_writer.h"
#include "surface_snap.h"
#include "CSPropMetal.h"
#include "fparser.hh"
#include "extensions/operator_ext_excitation.h"

#include "CSPrimBox.h"
#include "CSPrimCurve.h"

#include "CSPropExcitation.h"
#include "CSPropMaterial.h"
#include "CSPropLumpedElement.h"

using std::cout;
using std::cerr;
using std::endl;
using std::flush;

Operator* Operator::New(unsigned int numThreads)
{
	Operator* op = new Operator();
	op->SetNumThreads(numThreads);
	op->Init();
	return op;
}

Operator::Operator() : Operator_Base()
{
	m_Exc = 0;
	m_TimeStepVar = 3;
	m_numThreads = 0;
	m_Coeffs = NULL;
	m_ECCoeffs = NULL;
	m_EngineType = Engine::UNKNOWN;   // SetEngineType() before the build
	m_GPU_Backend = NULL;
	m_GPU_Parent = NULL;
}

Operator::~Operator()
{
	for (size_t n=0; n<m_Op_exts.size(); ++n)
		delete m_Op_exts.at(n);
	m_Op_exts.clear();

	Delete();
	delete m_Coeffs;
	delete m_GPU_Backend;
}

void Operator::SetEngineType(Engine_Types::EngineType type)
{
	if ((type!=Engine::BASIC) && (type!=Engine::SSE) && (type!=Engine::GPU) && (type!=Engine::CPU))
		throw std::invalid_argument("Operator::SetEngineType: no such engine type");
	if (m_Coeffs)
		throw std::logic_error("Operator::SetEngineType: the operator is built already, for another engine type");
	m_EngineType = type;
}

void Operator::SetGPUBackend(GPU_Backend* backend, GPU_Backend* parent)
{
	if (backend!=m_GPU_Backend)
		delete m_GPU_Backend;
	m_GPU_Backend = backend;
	m_GPU_Parent = parent;
}

Engine* Operator::CreateEngine()
{
	switch (m_EngineType)
	{
	case Engine::GPU:
		// as the CPU engine: the coefficients and the circuit values they are computed from freed once
		// the engine has its cell model, before it allocates its fields. GetVV() and friends are invalid
		// after this.
		m_Engine = Engine_GPU::New(this, TakeGPUBackend(), m_GPU_Parent, [this]() {FreeCoeffs();});
		break;
	case Engine::SSE:
		m_Engine = Engine_sse::New(this, m_numThreads);
		break;
	case Engine::BASIC:
		m_Engine = Engine::New(this, m_numThreads);
		break;
	case Engine::CPU:
		// the engine holds its runs once they are built: it has the coefficients and the circuit values
		// they are computed from freed then, before it allocates its fields
		m_Engine = Engine_CPU::New(this, m_numThreads, [this]() {FreeCoeffs();});
		break;
	default:
		throw std::logic_error("Operator::CreateEngine: no engine type set (SetEngineType())");
	}
	return m_Engine;
}

void Operator::Init()
{
	CSX = NULL;
	m_Engine = NULL;

	Operator_Base::Init();

	delete m_Coeffs;
	m_Coeffs = NULL;
	m_ECCoeffs = NULL;

	m_epsR_ptr = NULL;
	m_kappa_ptr = NULL;
	m_mueR_ptr = NULL;
	m_sigma_ptr = NULL;

	MainOp=NULL;

	for (int n=0; n<3; ++n)
	{
		EC_C[n]=NULL;
		EC_G[n]=NULL;
		EC_L[n]=NULL;
		EC_R[n]=NULL;
	}
	m_ECTable = NULL;
	m_ECKeep = false;
	m_ECZeroLines = 0;
	m_ECTableLimit = 0;
	m_TableGeometry = false;

	m_Exc = 0;
	m_TimeStepFactor = 1;
	opt_dT = 0;
	for (int n=0; n<6; ++n)
		m_BC_Size[n] = 0;
	SetMaterialAvgMethod(QuarterCell);
}

void Operator::Delete()
{
	CSX = NULL;
	for (int d=0; d<2; ++d)
		for (int n=0; n<3; ++n)
		{
			m_LineTable[d][n].clear();
			m_EdgeLengthTable[d][n].clear();
		}

	delete m_Coeffs;
	m_Coeffs = NULL;
	m_ECCoeffs = NULL;

	FreeEC();
	FreeECTable();
	delete MainOp; MainOp=0;

	delete m_epsR_ptr;
	m_epsR_ptr = NULL;
	delete m_kappa_ptr;
	m_kappa_ptr = NULL;
	delete m_mueR_ptr;
	m_mueR_ptr = NULL;
	delete m_sigma_ptr;
	m_sigma_ptr = NULL;
}

void Operator::Reset()
{
	Delete();
	Operator_Base::Reset();
}

double Operator::GetDiscLine(int n, unsigned int pos, bool dualMesh) const
{
	if ((n<0) || (n>2)) return 0.0;
	if (pos>=numLines[n]) return 0.0;
	const std::vector<double>& table = m_LineTable[dualMesh][n];
	if (!table.empty())
		return table[pos];
	if (dualMesh==false)
		return discLines[n][pos];

	// return dual mesh node
	if (pos<numLines[n]-1)
		return 0.5*(discLines[n][pos] + discLines[n][pos+1]);

	// dual node for the last line (outside the field domain)
	return discLines[n][pos] + 0.5*(discLines[n][pos] - discLines[n][pos-1]);
}

double Operator::GetDiscDelta(int n, unsigned int pos, bool dualMesh) const
{
	if ((n<0) || (n>2)) return 0.0;
	if (pos>=numLines[n]) return 0.0;
	double delta=0;
	if (dualMesh==false)
	{
		if (pos<numLines[n]-1)
			delta = GetDiscLine(n,pos+1,false) - GetDiscLine(n,pos,false);
		else
			delta = GetDiscLine(n,pos,false) - GetDiscLine(n,pos-1,false);
		return delta;
	}
	else
	{
		if (pos>0)
			delta = GetDiscLine(n,pos,true) - GetDiscLine(n,pos-1,true);
		else
			delta = GetDiscLine(n,1,false) - GetDiscLine(n,0,false);
		return delta;
	}
}

bool Operator::GetYeeCoords(int ny, unsigned int pos[3], double* coords, bool dualMesh) const
{
	for (int n=0;n<3;++n)
		coords[n]=GetDiscLine(n,pos[n],dualMesh);
	coords[ny]=GetDiscLine(ny,pos[ny],!dualMesh);

	//check if position is inside the FDTD domain
	if (dualMesh==false) //main grid
	{
		if (pos[ny]>=numLines[ny]-1)
			return false;
	}
	else	//dual grid
	{
		int nP = (ny+1)%3;
		int nPP = (ny+2)%3;
		if ((pos[nP]>=numLines[nP]-1) || (pos[nPP]>=numLines[nPP]-1))
			return false;
	}
	return true;
}

bool Operator::GetNodeCoords(const unsigned int pos[3], double* coords, bool dualMesh, CoordinateSystem c_system) const
{
	for (int n=0;n<3;++n)
		coords[n]=GetDiscLine(n,pos[n],dualMesh);
	TransformCoordSystem(coords,coords,m_MeshType,c_system);
	return true;
}

double Operator::GetEdgeLength(int n, const unsigned int* pos, bool dualMesh) const
{
	const std::vector<double>& table = m_EdgeLengthTable[dualMesh][n];
	if (pos[n]<table.size())
		return table[pos[n]];
	return GetDiscDelta(n,pos[n],dualMesh)*gridDelta;
}

void Operator::InitGeometry()
{
	// from the functions themselves, the same values: lines first, the lengths from them
	for (int d=0; d<2; ++d)
		for (int n=0; n<3; ++n)
		{
			m_LineTable[d][n].clear();
			m_EdgeLengthTable[d][n].clear();
		}
	for (int d=0; d<2; ++d)
		for (int n=0; n<3; ++n)
		{
			std::vector<double> lines(numLines[n]);
			for (unsigned int i=0; i<numLines[n]; ++i)
				lines[i] = GetDiscLine(n, i, d==1);
			m_LineTable[d][n].swap(lines);
		}
	for (int d=0; d<2; ++d)
		for (int n=0; n<3; ++n)
		{
			std::vector<double> lengths(numLines[n]);
			unsigned int pos[3] = {0, 0, 0};
			for (pos[n]=0; pos[n]<numLines[n]; ++pos[n])
				lengths[pos[n]] = GetDiscDelta(n, pos[n], d==1)*gridDelta;
			m_EdgeLengthTable[d][n].swap(lengths);
		}
	m_TableGeometry = TableGeometry();
}

double Operator::GetCellVolume(const unsigned int pos[3], bool dualMesh) const
{
	double vol=1;
	for (int n=0;n<3;++n)
		vol*=GetEdgeLength(n,pos,dualMesh);
	return vol;
}

double Operator::GetNodeWidth(int ny, const int pos[3], bool dualMesh) const
{
	if ( (pos[0]<0) || (pos[1]<0) || (pos[2]<0) )
		return 0.0;

	//call the unsigned int version of GetNodeWidth
	unsigned int uiPos[]={(unsigned int)pos[0],(unsigned int)pos[1],(unsigned int)pos[2]};
	return GetNodeWidth(ny, uiPos, dualMesh);
}

double Operator::GetNodeArea(int ny, const unsigned int pos[3], bool dualMesh) const
{
	int nyP = (ny+1)%3;
	int nyPP = (ny+2)%3;
	return GetNodeWidth(nyP,pos,dualMesh) * GetNodeWidth(nyPP,pos,dualMesh);
}

double Operator::GetNodeArea(int ny, const int pos[3], bool dualMesh) const
{
	if ( (pos[0]<0) || (pos[1]<0) || (pos[2]<0) )
		return 0.0;

	//call the unsigned int version of GetNodeArea
	unsigned int uiPos[]={(unsigned int)pos[0],(unsigned int)pos[1],(unsigned int)pos[2]};
	return GetNodeArea(ny, uiPos, dualMesh);
}

unsigned int Operator::SnapToMeshLine(int ny, double coord, bool &inside, bool dualMesh, bool fullMesh) const
{
	inside = false;
	if ((ny<0) || (ny>2))
		return 0;
	if (coord<GetDiscLine(ny,0))
		return 0;
	unsigned int numLines = GetNumberOfLines(ny, fullMesh);
	if (coord>GetDiscLine(ny,numLines-1))
		return numLines-1;
	inside=true;
	if (dualMesh==false)
	{
		for (unsigned int n=0;n<numLines;++n)
		{
			if (coord<=GetDiscLine(ny,n,true))
				return n;
		}
	}
	else
	{
		for (unsigned int n=1;n<numLines;++n)
		{
			if (coord<=GetDiscLine(ny,n,false))
				return n-1;
		}
	}
	//should not happen
	return 0;
}

bool Operator::SnapToMesh(const double* dcoord, unsigned int* uicoord, bool dualMesh, bool fullMesh, bool* inside) const
{
	bool meshInside=false;
	bool ok=true;
	for (int n=0; n<3; ++n)
	{
		uicoord[n] = SnapToMeshLine(n,dcoord[n],meshInside,dualMesh,fullMesh);
		ok &= meshInside;
		if (inside)
			inside[n]=meshInside;
	}
	return ok;
}

int Operator::SnapBox2Mesh(const double* start, const double* stop, unsigned int* uiStart, unsigned int* uiStop, bool dualMesh, bool fullMesh, int SnapMethod, bool* bStartIn, bool* bStopIn) const
{
	double l_start[3], l_stop[3];
	for (int n=0;n<3;++n)
	{
		l_start[n] = fmin(start[n],stop[n]);
		l_stop[n] = fmax(start[n], stop[n]);
		double min = GetDiscLine(n,0);
		double max = GetDiscLine(n,GetNumberOfLines(n, fullMesh)-1);
		if ( ((l_start[n]<min) && (l_stop[n]<min)) || ((l_start[n]>max) && (l_stop[n]>max)) )
		{
			return -2;
		}
	}

	SnapToMesh(l_start, uiStart, dualMesh, fullMesh, bStartIn);
	SnapToMesh(l_stop, uiStop, dualMesh, fullMesh, bStopIn);
	int iDim = 0;

	if (SnapMethod==0)
	{
		for (int n=0;n<3;++n)
			if (uiStop[n]>uiStart[n])
				++iDim;
		return iDim;
	}
	else if (SnapMethod==1)
	{
		for (int n=0;n<3;++n)
		{
			if (uiStop[n]>uiStart[n])
			{
				if ((GetDiscLine( n, uiStart[n], dualMesh ) > l_start[n]) && (uiStart[n]>0))
					--uiStart[n];
				if ((GetDiscLine( n, uiStop[n], dualMesh ) < l_stop[n]) && (uiStop[n]<GetNumberOfLines(n, fullMesh)-1))
					++uiStop[n];
			}
			if (uiStop[n]>uiStart[n])
				++iDim;
		}
		return iDim;
	}
	else if (SnapMethod==2)
	{
		for (int n=0;n<3;++n)
		{
			if (uiStop[n]>uiStart[n])
			{
				if ((GetDiscLine( n, uiStart[n], dualMesh ) < l_start[n]) && (uiStart[n]<GetNumberOfLines(n, fullMesh)-1))
					++uiStart[n];
				if ((GetDiscLine( n, uiStop[n], dualMesh ) > l_stop[n]) && (uiStop[n]>0))
					--uiStop[n];
			}
			if (uiStop[n]>uiStart[n])
				++iDim;
		}
		return iDim;
	}
	else
		cerr << "Operator::SnapBox2Mesh: Unknown snapping method!" << endl;
	return -1;
}

int Operator::SnapLine2Mesh(const double* start, const double* stop, unsigned int* uiStart, unsigned int* uiStop, bool dualMesh, bool fullMesh) const
{
	bool bStartIn[3];
	bool bStopIn[3];
	SnapToMesh(start, uiStart, dualMesh, fullMesh, bStartIn);
	SnapToMesh(stop, uiStop, dualMesh, fullMesh, bStopIn);

	for (int n=0;n<3;++n)
	{
		if ((start[n]<GetDiscLine(n,0)) && (stop[n]<GetDiscLine(n,0)))
			return -1; //lower bound violation
		if ((start[n]>GetDiscLine(n,GetNumberOfLines(n,true)-1)) && (stop[n]>GetDiscLine(n,GetNumberOfLines(n,true)-1)))
			return -1; //upper bound violation
	}

	int ret = 0;
	if (!(bStartIn[0] && bStartIn[1] && bStartIn[2]))
		ret = ret + 1;
	if (!(bStopIn[0] && bStopIn[1] && bStopIn[2]))
		ret = ret + 2;
	if (ret==0)
		return ret;

	//fixme, do we need to do something about start or stop being outside the field domain?
	//maybe calculate the intersection point and snap to that?
	//it seems to work like this as well...

	return ret;
}

Grid_Path Operator::FindPath(double start[], double stop[])
{
	Grid_Path path;
	unsigned int currPos[3], uiStop[3];
	if (SnapLine2Mesh(start, stop, currPos, uiStop, false, true)<0)
		return path;

	// from node to node, only toward the stop: always to the one nearest to the line
	while (true)
	{
		int minDir = -1;
		double minDist = 0;
		for (int n=0; n<3; ++n)
		{
			if (currPos[n]==uiStop[n])
				continue;
			double P[3] = {discLines[0][currPos[0]], discLines[1][currPos[1]], discLines[2][currPos[2]]};
			P[n] = discLines[n][(currPos[n]<uiStop[n]) ? currPos[n]+1 : currPos[n]-1];
			double foot, dist;
			Point_Line_Distance(P, start, stop, foot, dist, m_MeshType);
			if ((minDir<0) || (dist<minDist))
			{
				minDir = n;
				minDist = dist;
			}
		}
		if (minDir<0)
			return path;
		const bool up = currPos[minDir]<uiStop[minDir];
		if (!up)
			--currPos[minDir];
		for (int n=0; n<3; ++n)
			path.posPath[n].push_back(currPos[n]);
		path.dir.push_back(minDir);
		if (up)
			++currPos[minDir];
	}
}

void Operator::SetMaterialAvgMethod(MatAverageMethods method)
{
	switch (method)
	{
	default:
	case QuarterCell:
		return SetQuarterCellMaterialAvg();
	case CentralCell:
		return SetCellConstantMaterial();
	}
}

double Operator::GetNumberCells() const
{
	return (double)numLines[0]*numLines[1]*numLines[2];
}

void Operator::ShowStat() const
{
	size_t OpSize = 12*(size_t)numLines[0]*numLines[1]*numLines[2]*sizeof(FDTD_FLOAT);
	size_t FieldSize = 6*(size_t)numLines[0]*numLines[1]*numLines[2]*sizeof(FDTD_FLOAT);
	double MBdiff = 1024*1024;

	cout << "------- Stat: FDTD Operator -------" << endl;
	cout << "Dimensions\t\t: " << numLines[0] << "x" << numLines[1] << "x" << numLines[2] << " = " <<  GetNumberCells() << " Cells (" << GetNumberCells()/1e6 << " MCells)" << endl;
	cout << "Size of Operator\t: " << OpSize << " Byte (" << (double)OpSize/MBdiff << " MiB) " << endl;
	cout << "Size of Field-Data\t: " << FieldSize << " Byte (" << (double)FieldSize/MBdiff << " MiB) " << endl;
	cout << "-----------------------------------" << endl;
	cout << "Background materials (epsR/mueR/kappa/sigma): " << GetBackgroundEpsR() << "/" << GetBackgroundMueR() << "/" << GetBackgroundKappa() << "/" << GetBackgroundSigma() << endl;
	cout << "-----------------------------------" << endl;
	cout << "Number of PEC edges\t: " << m_Nr_PEC[0]+m_Nr_PEC[1]+m_Nr_PEC[2] << endl;
	cout << "in " << GetDirName(0) << " direction\t\t: " << m_Nr_PEC[0] << endl;
	cout << "in " << GetDirName(1) << " direction\t\t: " << m_Nr_PEC[1] << endl;
	cout << "in " << GetDirName(2) << " direction\t\t: " << m_Nr_PEC[2] << endl;
	cout << "-----------------------------------" << endl;
	cout << "Timestep (s)\t\t: " << dT ;
	if (opt_dT)
		cout <<"\t(" << opt_dT << ")";
	cout << endl;
	cout << "Timestep method name\t: " << m_Used_TS_Name << endl;
	cout << "Nyquist criteria (TS)\t: " << m_Exc->GetNyquistNum() << endl;
	cout << "Nyquist criteria (s)\t: " << m_Exc->GetNyquistNum()*dT << endl;
	cout << "-----------------------------------" << endl;
	if (m_Coeffs)
		m_Coeffs->ShowStat(cout);
}

void Operator::ShowExtStat() const
{
	if (m_Op_exts.size()==0) return;
	cout << "-----------------------------------" << endl;
	for (size_t n=0; n<m_Op_exts.size(); ++n)
		m_Op_exts.at(n)->ShowStat(cout);
	cout << "-----------------------------------" << endl;
}

void Operator::DumpOperator2File(std::string filename)
{
#ifdef OUTPUT_IN_DRAWINGUNITS
	double discLines_scaling = 1;
#else
	double discLines_scaling = GetGridDelta();
#endif

	cout << "Operator: Dumping FDTD operator information to vtk file: " << filename << " ..." << flush;

	VTK_File_Writer* vtk_Writer = new VTK_File_Writer(filename.c_str(), m_MeshType);
	vtk_Writer->SetMeshLines(discLines,numLines,discLines_scaling);
	vtk_Writer->SetHeader("openEMS - Operator dump");

	vtk_Writer->SetNativeDump(true);

	//find excitation extension
	Operator_Ext_Excitation* Op_Ext_Exc=GetExcitationExtension();

	if (Op_Ext_Exc)
	{
		if (Op_Ext_Exc->Volt_Count>0)
		{
			ArrayLib::ArrayNIJK<FDTD_FLOAT> exc("exc", numLines);

			for (size_t n=0; n<Op_Ext_Exc->Volt_Count; ++n)
				exc(Op_Ext_Exc->Volt_dir[n], Op_Ext_Exc->Volt_index[0][n], Op_Ext_Exc->Volt_index[1][n], Op_Ext_Exc->Volt_index[2][n]) =   Op_Ext_Exc->Volt_amp[n];
			vtk_Writer->AddVectorField("exc_volt",exc);
		}

		if (  Op_Ext_Exc->Curr_Count>0)
		{
			ArrayLib::ArrayNIJK<FDTD_FLOAT> exc("exc", numLines);

			for (size_t n=0; n<Op_Ext_Exc->Curr_Count; ++n)
				exc(Op_Ext_Exc->Curr_dir[n], Op_Ext_Exc->Curr_index[0][n], Op_Ext_Exc->Curr_index[1][n], Op_Ext_Exc->Curr_index[2][n]) =   Op_Ext_Exc->Curr_amp[n];
			vtk_Writer->AddVectorField("exc_curr",exc);
		}
	}

	ArrayLib::ArrayNIJK<FDTD_FLOAT> vv_temp("vv", numLines);
	ArrayLib::ArrayNIJK<FDTD_FLOAT> vi_temp("vi", numLines);
	ArrayLib::ArrayNIJK<FDTD_FLOAT> iv_temp("iv", numLines);
	ArrayLib::ArrayNIJK<FDTD_FLOAT> ii_temp("ii", numLines);

	unsigned int pos[3], n;
	for (n=0; n<3; n++)
		for (pos[0]=0; pos[0]<numLines[0]; pos[0]++)
			for (pos[1]=0; pos[1]<numLines[1]; pos[1]++)
				for (pos[2]=0; pos[2]<numLines[2]; pos[2]++)
				{
					vv_temp(n, pos[0], pos[1], pos[2]) = GetVV(n,pos);
					vi_temp(n, pos[0], pos[1], pos[2]) = GetVI(n,pos);
					iv_temp(n, pos[0], pos[1], pos[2]) = GetIV(n,pos);
					ii_temp(n, pos[0], pos[1], pos[2]) = GetII(n,pos);
				}


	vtk_Writer->AddVectorField("vv",vv_temp);
	vtk_Writer->AddVectorField("vi",vi_temp);
	vtk_Writer->AddVectorField("iv",iv_temp);
	vtk_Writer->AddVectorField("ii",ii_temp);

	if (vtk_Writer->Write()==false)
		cerr << "Operator::DumpOperator2File: Error: Can't write file... skipping!" << endl;

	delete vtk_Writer;
}

//! \brief dump PEC (perfect electric conductor) information (into VTK-file)
//! visualization via paraview
//! visualize only one component (x, y or z)
void Operator::DumpPEC2File(std::string filename , unsigned int *range)
{
	cout << "Operator: Dumping PEC information to vtk file: " << filename << " ..." << flush;

#ifdef OUTPUT_IN_DRAWINGUNITS
	double scaling = 1.0;
#else
	double scaling = GetGridDelta();;
#endif

	unsigned int start[3] = {0, 0, 0};
	unsigned int stop[3] = {numLines[0]-1,numLines[1]-1,numLines[2]-1};

	if (range!=NULL)
		for (int n=0;n<3;++n)
		{
			start[n] = range[2*n];
			stop[n] = range[2*n+1];
		}

	std::vector<float> points;
	std::vector<int64_t> lines;

	int* pointIdx[2];
	pointIdx[0] = new int[numLines[0]*numLines[1]];
	pointIdx[1] = new int[numLines[0]*numLines[1]];
	// init point idx
	for (unsigned int n=0;n<numLines[0]*numLines[1];++n)
	{
		pointIdx[0][n]=-1;
		pointIdx[1][n]=-1;
	}

	int nP,nPP;
	double coord[3];
	unsigned int pos[3],rpos[3];
	unsigned int mesh_idx=0;
	for (pos[2]=start[2];pos[2]<stop[2];++pos[2])
	{ // each xy-plane
		for (unsigned int n=0;n<numLines[0]*numLines[1];++n)
		{
			pointIdx[0][n]=pointIdx[1][n];
			pointIdx[1][n]=-1;
		}
		for (pos[0]=start[0];pos[0]<stop[0];++pos[0])
			for (pos[1]=start[1];pos[1]<stop[1];++pos[1])
			{
				for (int n=0;n<3;++n)
				{
					nP = (n+1)%3;
					nPP = (n+2)%3;
					if ((GetVV(n,pos) == 0) && (GetVI(n,pos) == 0) && (pos[nP]>0) && (pos[nPP]>0))
					{
						rpos[0]=pos[0];
						rpos[1]=pos[1];
						rpos[2]=pos[2];


						mesh_idx = rpos[0] + rpos[1]*numLines[0];
						if (pointIdx[0][mesh_idx]<0)
						{
							for (int m=0;m<3;++m)
								coord[m] = discLines[m][rpos[m]];
							TransformCoordSystem(coord, coord, m_MeshType, CARTESIAN);
							for (int m=0;m<3;++m)
								coord[m] *= scaling;
							pointIdx[0][mesh_idx] = (int)(points.size()/3);
							points.insert(points.end(), coord, coord+3);
						}
						lines.push_back(pointIdx[0][mesh_idx]);

						++rpos[n];
						mesh_idx = rpos[0] + rpos[1]*numLines[0];
						if (pointIdx[n==2][mesh_idx]<0)
						{
							for (int m=0;m<3;++m)
								coord[m] = discLines[m][rpos[m]];
							TransformCoordSystem(coord, coord, m_MeshType, CARTESIAN);
							for (int m=0;m<3;++m)
								coord[m] *= scaling;
							pointIdx[n==2][mesh_idx] = (int)(points.size()/3);
							points.insert(points.end(), coord, coord+3);
						}
						lines.push_back(pointIdx[n==2][mesh_idx]);
					}
				}
			}
	}
	delete[] pointIdx[0];
	delete[] pointIdx[1];

	if (VTK_File_Writer::WriteLines(filename + ".vtp", points, lines))
		cout << " done." << endl;
}

void Operator::DumpMaterial2File(std::string filename)
{
#ifdef OUTPUT_IN_DRAWINGUNITS
	double discLines_scaling = 1;
#else
	double discLines_scaling = GetGridDelta();
#endif

	cout << "Operator: Dumping material information to vtk file: " << filename << " ..."  << flush;

	ArrayLib::ArrayNIJK<FDTD_FLOAT> epsilon("epsilonR", numLines);
	ArrayLib::ArrayNIJK<FDTD_FLOAT> mue("mueR", numLines);
	ArrayLib::ArrayNIJK<FDTD_FLOAT> kappa("kappa", numLines);
	ArrayLib::ArrayNIJK<FDTD_FLOAT> sigma("sigma", numLines);

	unsigned int pos[3];
	for (pos[0]=0; pos[0]<numLines[0]; ++pos[0])
	{
		for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
		{
			std::vector<CSPrimitives*> vPrims = this->GetPrimitivesBoundBox(
				pos[0], pos[1], -1,
				CSProperties::MATERIAL
			);

			for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
			{
				for (int n=0; n<3; ++n)
				{
					double inMat[4];
					Calc_EffMatPos(n, pos, inMat, vPrims);
					epsilon(n, pos[0], pos[1], pos[2]) = inMat[0]/EPS0;
					mue(n, pos[0], pos[1], pos[2])     = inMat[2]/MUE0;
					kappa(n, pos[0], pos[1], pos[2])   = inMat[1];
					sigma(n, pos[0], pos[1], pos[2])   = inMat[3];
				}
			}
		}
	}

	VTK_File_Writer* vtk_Writer = new VTK_File_Writer(filename.c_str(), m_MeshType);
	vtk_Writer->SetMeshLines(discLines,numLines,discLines_scaling);
	vtk_Writer->SetHeader("openEMS - material dump");

	vtk_Writer->SetNativeDump(true);

	vtk_Writer->AddVectorField("epsilon",epsilon);
	vtk_Writer->AddVectorField("mue",mue);
	vtk_Writer->AddVectorField("kappa",kappa);
	vtk_Writer->AddVectorField("sigma",sigma);

	if (vtk_Writer->Write()==false)
		cerr << "Operator::DumpMaterial2File: Error: Can't write file... skipping!" << endl;

	delete vtk_Writer;
}

void Operator::SetupCSXGrid(CSRectGrid* grid)
 {
	 for (int n=0; n<3; ++n)
	 {
		 discLines[n] = grid->GetLines(n,discLines[n],numLines[n],true);
		 if (numLines[n]<3)
		 {
			 const std::string found = std::to_string(numLines[n]) + " in " + GetDirName(n);
			 Reset();
			 throw std::runtime_error("the mesh needs at least 3 mesh lines in every direction, it has " + found);
		 }
	 }
	 MainOp = new AdrOp(numLines[0],numLines[1],numLines[2]);
	 MainOp->SetGrid(discLines[0],discLines[1],discLines[2]);
	 if (grid->GetDeltaUnit()<=0)
	 {
		 Reset();
		 throw std::runtime_error("the drawing unit of the mesh must be larger than 0");
	 }
	 else gridDelta=grid->GetDeltaUnit();
	 MainOp->SetGridDelta(1);
	 MainOp->AddCellAdrOp();

	 //delete the grid clone...
	 delete grid;
 }

void Operator::SetGeometryCSX(ContinuousStructure* geo)
{
	CSX = geo;

	CSBackgroundMaterial* bg_mat=CSX->GetBackgroundMaterial();
	SetBackgroundEpsR(bg_mat->GetEpsilon());
	SetBackgroundMueR(bg_mat->GetMue());
	SetBackgroundKappa(bg_mat->GetKappa());
	SetBackgroundSigma(bg_mat->GetSigma());
	SetBackgroundDensity(0);

	CSRectGrid* grid=CSX->GetGrid();
	SetupCSXGrid(CSRectGrid::Clone(grid));

	// a mesh line closer to a primitive's surface than this lies on it, e.g. for the single
	// precision coordinates of an STL file or coordinates rounded in the XML; an operator of a
	// multi grid sets it again, the smallest wins
	double tol = 1e-3*GetMinMeshStep();
	if (tol>0 && (CSX->GetDrawingTolerance()<=0 || tol<CSX->GetDrawingTolerance()))
		CSX->SetDrawingTolerance(tol);
}

double Operator::GetMinMeshStep() const
{
	double step = 0;
	for (int n=0;n<3;++n)
		for (unsigned int i=0;i+1<numLines[n];++i)
		{
			double d = discLines[n][i+1]-discLines[n][i];
			if (d>0 && (step==0 || d<step))
				step = d;
		}
	return step;
}

void Operator::InitOperator()
{
	// the layout the engine reads
	if (m_EngineType==Engine::UNKNOWN)
		throw std::logic_error("Operator::InitOperator: no engine type set (SetEngineType())");
	delete m_Coeffs;
	m_ECCoeffs = NULL;
	if (m_EngineType==Engine::SSE)
		m_Coeffs = new Coeffs_SSE_Compressed();
	else if (m_EngineType==Engine::BASIC)
		m_Coeffs = new Coeffs_Basic();
	else
	{
		// the CPU and GPU engines read each coefficient once to build their own form of them:
		// computed from the circuit values when read, no array of their own
		m_ECCoeffs = new Coeffs_EC();
		m_Coeffs = m_ECCoeffs;
	}
	m_Coeffs->Init(numLines);
	if (m_ECCoeffs)
		m_ECCoeffs->SetEC(this, dT);
}

void Operator::FreeEC()
{
	for (int n=0; n<3; ++n)
	{
		delete[] EC_C[n];
		EC_C[n]=NULL;
		delete[] EC_G[n];
		EC_G[n]=NULL;
		delete[] EC_L[n];
		EC_L[n]=NULL;
		delete[] EC_R[n];
		EC_R[n]=NULL;
	}
	if (!m_ECKeep)
		FreeECTable();
}

void Operator::FreeECTable()
{
	delete m_ECTable;
	m_ECTable = NULL;
	m_ECIndex.Reset();
	m_ECKeep = false;
}

void Operator::FreeCoeffs()
{
	m_Coeffs->Free();
	FreeEC();
}

void Operator::InitDataStorage()
{
	// those of a build before
	delete m_epsR_ptr; m_epsR_ptr = NULL;
	delete m_kappa_ptr; m_kappa_ptr = NULL;
	delete m_mueR_ptr; m_mueR_ptr = NULL;
	delete m_sigma_ptr; m_sigma_ptr = NULL;
	if (m_ECTable)
	{
		// the dumps read the material from the table: it stays until CleanupMaterialStorage()
		m_ECKeep = m_StoreMaterial[0] || m_StoreMaterial[1] || m_StoreMaterial[2] || m_StoreMaterial[3];
		return;
	}
	AllocMaterialArrays();
}

void Operator::AllocMaterialArrays()
{
	if (m_StoreMaterial[0])
	{
		if (g_settings.GetVerboseLevel()>0)
			cerr << "Operator::InitDataStorage(): Storing epsR material data..." << endl;
		m_epsR_ptr = new ArrayLib::ArrayNIJK<float>("m_epsR", numLines);
	}
	if (m_StoreMaterial[1])
	{
		if (g_settings.GetVerboseLevel()>0)
			cerr << "Operator::InitDataStorage(): Storing kappa material data..." << endl;
		m_kappa_ptr = new ArrayLib::ArrayNIJK<float>("m_kappa", numLines);
	}
	if (m_StoreMaterial[2])
	{
		if (g_settings.GetVerboseLevel()>0)
			cerr << "Operator::InitDataStorage(): Storing muR material data..." << endl;
		m_mueR_ptr = new ArrayLib::ArrayNIJK<float>("m_mueR", numLines);
	}
	if (m_StoreMaterial[3])
	{
		if (g_settings.GetVerboseLevel()>0)
			cerr << "Operator::InitDataStorage(): Storing sigma material data..." << endl;
		m_sigma_ptr = new ArrayLib::ArrayNIJK<float>("m_sigma", numLines);
	}
}

void Operator::CleanupMaterialStorage()
{
	if (!m_StoreMaterial[0] && m_epsR_ptr)
	{
		if (g_settings.GetVerboseLevel()>0)
			cerr << "Operator::CleanupMaterialStorage(): Delete epsR material data..." << endl;
		delete m_epsR_ptr;
		m_epsR_ptr = NULL;
	}
	if (!m_StoreMaterial[1] && m_kappa_ptr)
	{
		if (g_settings.GetVerboseLevel()>0)
			cerr << "Operator::CleanupMaterialStorage(): Delete kappa material data..." << endl;
		delete m_kappa_ptr;
		m_kappa_ptr = NULL;
	}
	if (!m_StoreMaterial[2] && m_mueR_ptr)
	{
		if (g_settings.GetVerboseLevel()>0)
			cerr << "Operator::CleanupMaterialStorage(): Delete mueR material data..." << endl;
		delete m_mueR_ptr;
		m_mueR_ptr = NULL;
	}
	if (!m_StoreMaterial[3] && m_sigma_ptr)
	{
		if (g_settings.GetVerboseLevel()>0)
			cerr << "Operator::CleanupMaterialStorage(): Delete sigma material data..." << endl;
		delete m_sigma_ptr;
		m_sigma_ptr = NULL;
	}
	if (m_ECKeep && !(m_StoreMaterial[0] || m_StoreMaterial[1] || m_StoreMaterial[2] || m_StoreMaterial[3]))
	{
		if (g_settings.GetVerboseLevel()>0)
			cerr << "Operator::CleanupMaterialStorage(): Delete the material table, no dump needs it..." << endl;
		FreeECTable();
	}
}

bool Operator::HasDiscMaterial(int type) const
{
	if (m_ECKeep && m_ECTable)
		return true;
	const ArrayLib::ArrayNIJK<float>* mat[4] = {m_epsR_ptr, m_kappa_ptr, m_mueR_ptr, m_sigma_ptr};
	return (type>=0) && (type<4) && mat[type];
}

uint32_t Operator::MaterialEntry(const EC_Table::Entry& e)
{
	// the material of the entry: its values but the circuit values set, those from base if kept, else 0
	EC_Table::Entry m = e;
	m.abs_mask = m.keep_mask = 0;
	m.base = 0;
	for (int s=0; s<12; ++s)
		if (e.abs_mask & (1u<<s))
			m.v[s] = (e.keep_mask & (1u<<s)) ? (*m_ECTable)[e.base].v[s] : 0;
	return m_ECTable->Intern(m);
}

double Operator::GetTableMaterial(int type, int n, const unsigned int pos[3]) const
{
	const EC_Table::Entry& e = (*m_ECTable)[m_ECIndex(pos[0], pos[1], pos[2])];
	const int s = 4*n + type;
	if (!(e.abs_mask & (1u<<s)))
		return (float)e.v[s];   // as the material arrays: float
	if (e.keep_mask & (1u<<s))
		return (float)(*m_ECTable)[e.base].v[s];   // the material of the node, the circuit value is not one of its own
	// a circuit value an extension set (a lumped element, a conducting sheet): the effective material of it
	const bool dual = (type>=2);
	const double area = GetEdgeArea(n, pos, dual);
	if (area==0)
		return 0;
	return (float)(e.v[s] * GetEdgeLength(n, pos, dual) / area);
}

double Operator::GetDiscMaterial(int type, int n, const unsigned int pos[3]) const
{
	if (m_ECKeep && m_ECTable)
		return ((type>=0) && (type<4)) ? GetTableMaterial(type, n, pos) : 0;
	switch (type)
	{
	case 0:
		if (m_epsR_ptr == NULL)
			return 0;
		else
		{
			ArrayLib::ArrayNIJK<float>& m_epsR = *m_epsR_ptr;
			return m_epsR(n, pos[0], pos[1], pos[2]);
		}
	case 1:
		if (m_kappa_ptr == NULL)
			return 0;
		else
		{
			ArrayLib::ArrayNIJK<float>& m_kappa = *m_kappa_ptr;
			return m_kappa(n, pos[0], pos[1], pos[2]);
		}
	case 2:
		if (m_mueR_ptr == NULL)
			return 0;
		else
		{
			ArrayLib::ArrayNIJK<float>& m_mueR = *m_mueR_ptr;
			return m_mueR(n, pos[0], pos[1], pos[2]);
		}
	case 3:
		if (m_sigma_ptr == NULL)
			return 0;
		else
		{
			ArrayLib::ArrayNIJK<float>& m_sigma = *m_sigma_ptr;
			return m_sigma(n, pos[0], pos[1], pos[2]);
		}
	}
	return 0;
}

void Operator::SetExcitationSignal(Excitation* exc)
{
	m_Exc=exc;
}

void Operator::Calc_ECOperatorPos(int n, unsigned int* pos)
{
	if (m_ECCoeffs)
	{
		// computed from the circuit values when read
		m_ECCoeffs->Reset(n, pos[0], pos[1], pos[2]);
		return;
	}
	FDTD_FLOAT self, curl, ec0, ec1;
	GetECPair(0, n, pos, ec0, ec1);
	Coeffs_FromEC(ec0, ec1, dT, self, curl);
	SetVV(n,pos[0],pos[1],pos[2], self);
	SetVI(n,pos[0],pos[1],pos[2], curl);
	GetECPair(1, n, pos, ec0, ec1);
	Coeffs_FromEC(ec0, ec1, dT, self, curl);
	SetII(n,pos[0],pos[1],pos[2], self);
	SetIV(n,pos[0],pos[1],pos[2], curl);
}

void Operator::Calc_ECVoltagePos(int n, const unsigned int pos[3])
{
	const FDTD_FLOAT ii = GetII(n,pos[0],pos[1],pos[2]), iv = GetIV(n,pos[0],pos[1],pos[2]);
	unsigned int p[3] = {pos[0], pos[1], pos[2]};
	Calc_ECOperatorPos(n, p);
	if (GetII(n,pos[0],pos[1],pos[2])!=ii)
		SetII(n,pos[0],pos[1],pos[2], ii);
	if (GetIV(n,pos[0],pos[1],pos[2])!=iv)
		SetIV(n,pos[0],pos[1],pos[2], iv);
}

void Operator::GetECGeometry(int n, bool dual, const unsigned int pos[3], double& area, double& delta) const
{
	delta = GetEdgeLength(n, pos, dual);
	area = GetEdgeArea(n, pos, dual);
}

// inline: per edge, and only this file calls it (an exported function of the library would be called
// through the PLT, -fPIC)
inline void Operator::ECGeometry(int n, bool dual, const unsigned int pos[3], double& area, double& delta) const
{
	if (!m_TableGeometry)
	{
		GetECGeometry(n, dual, pos, area, delta);
		return;
	}
	// GetEdgeLength() and GetEdgeArea() (GetNodeArea(): the product of the node widths, the
	// edge lengths of the other mesh) of this class, from the same tables in the same order
	delta = m_EdgeLengthTable[dual][n][pos[n]];
	const int nP = (n+1)%3, nPP = (n+2)%3;
	area = m_EdgeLengthTable[!dual][nP][pos[nP]] * m_EdgeLengthTable[!dual][nPP][pos[nPP]];
}

FDTD_FLOAT Operator::GetEC(int k, int n, const unsigned int pos[3]) const
{
	const size_t i = GetECIndex(pos);
	if (m_ECTable==NULL)
	{
		const FDTD_FLOAT* const* ec[4] = {EC_C, EC_G, EC_L, EC_R};
		return ec[k][n][i];
	}
	const EC_Table::Entry& e = (*m_ECTable)[m_ECIndex.data(i)];
	const int s = 4*n + k;
	if (e.abs_mask & (1u<<s))
		return e.v[s];
	if (pos[0]<m_ECZeroLines)
		return 0;
	// as Calc_ECPos(): the material times area/length of the edge, on the dual mesh for L and R
	double area, delta;
	ECGeometry(n, (k>=EC_IND), pos, area, delta);
	return (delta==0) ? 0 : (FDTD_FLOAT)(e.v[s] * area/delta);
}

void Operator::GetECPair(int f, int n, const unsigned int pos[3], FDTD_FLOAT& a, FDTD_FLOAT& b) const
{
	if ((m_ECTable==NULL) || (pos[0]<m_ECZeroLines))
	{
		a = GetEC(2*f, n, pos);
		b = GetEC(2*f+1, n, pos);
		return;
	}
	// GetEC() of both, the entry and the geometry once
	const EC_Table::Entry& e = (*m_ECTable)[m_ECIndex(pos[0], pos[1], pos[2])];
	const int s = 4*n + 2*f;
	double area, delta;
	ECGeometry(n, (f==1), pos, area, delta);
	a = (e.abs_mask & (1u<<s)) ? (FDTD_FLOAT)e.v[s] : ((delta==0) ? 0 : (FDTD_FLOAT)(e.v[s] * area/delta));
	b = (e.abs_mask & (1u<<(s+1))) ? (FDTD_FLOAT)e.v[s+1] : ((delta==0) ? 0 : (FDTD_FLOAT)(e.v[s+1] * area/delta));
}

void Operator::SetEC(int n, const unsigned int pos[3], unsigned int mask, const double values[4], bool keepMaterial)
{
	const size_t i = GetECIndex(pos);
	if (m_ECTable==NULL)
	{
		FDTD_FLOAT* const* ec[4] = {EC_C, EC_G, EC_L, EC_R};
		for (int k=0; k<4; ++k)
			if (mask & (1u<<k))
				ec[k][n][i] = values[k];
		return;
	}
	// the node gets an entry of its own: the values as they are, the other edges and values keep the material
	EC_Table::Entry e = (*m_ECTable)[m_ECIndex.data(i)];
	if (keepMaterial && (e.keep_mask==0))
		e.base = (e.abs_mask==0) ? m_ECIndex.data(i) : MaterialEntry(e);
	for (int k=0; k<4; ++k)
		if (mask & (1u<<k))
		{
			const uint16_t bit = (uint16_t)(1u<<(4*n+k));
			e.v[4*n+k] = (FDTD_FLOAT)values[k];   // as the dense arrays: the circuit values are float
			e.abs_mask |= bit;
			if (keepMaterial)
				e.keep_mask |= bit;
			else
				e.keep_mask &= (uint16_t)~bit;
		}
	if (e.keep_mask==0)
		e.base = 0;
	m_ECIndex.data(i) = m_ECTable->Intern(e);
	if (m_ECTable->Size()>m_ECTableLimit)
		ECTableToDense();
}

// the circuit values and the largest stable timestep for them, 0 if there is no geometry
double Operator::CalcMaxTimestep()
{
	Init_EC();
	InitDataStorage();

	if (Calc_EC()==0)
		return 0;

	CalcTimestep();
	return dT;
}

int Operator::CalcECOperator( DebugFlags debugFlags )
{
	m_DebugFlags = debugFlags;
	const double forced_dT = dT;
	dT = CalcMaxTimestep();
	if (dT==0)
		return -1;

	if (forced_dT>0)
	{
		opt_dT = dT;
		if (forced_dT<=dT)
			dT = forced_dT;
		else   // never above the limit: the fields would overflow
			cerr << "Operator::CalcECOperator: Warning, the forced timestep of " << forced_dT << " s is too large, using the largest stable one: " << dT << " s" << endl;
	}

	dT*=m_TimeStepFactor;

	if (m_Exc->GetSignalPeriod()>0)
	{
		unsigned int TS = ceil(m_Exc->GetSignalPeriod()/dT);
		double new_dT = m_Exc->GetSignalPeriod()/TS;
		cout << "Operartor::CalcECOperator: Decreasing timestep by " << round((dT-new_dT)/dT*1000)/10.0 << "% to " << new_dT << " (" << dT << ") to match periodic signal" << endl;
		dT = new_dT;
	}

	m_Exc->Reset(dT);

	BuildOperator();
	return 0;
}

// the coefficients, boundaries and extensions for the timestep dT
void Operator::BuildOperator()
{
	InitOperator();

	if (m_ECCoeffs==NULL)   // else computed from the circuit values when read
		ParallelFor(numLines[0], [this](unsigned int, size_t begin, size_t end) {
			unsigned int pos[3];
			for (int n=0; n<3; ++n)
				for (pos[0]=begin; pos[0]<end; ++pos[0])
					for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
						for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
							Calc_ECOperatorPos(n,pos);
		});

	//Apply PEC to all boundary's
	bool PEC[6]={1,1,1,1,1,1};
	//make an exception for BC == -1
	for (int n=0; n<6; ++n)
		if (m_BC[n]==-1)
			PEC[n] = false;
	//and for one that is set by an extension
	for (const Operator_Extension* ext : m_Op_exts)
		for (int n=0; n<6; ++n)
			if (ext->SetsBoundary(n))
				PEC[n] = false;
	ApplyElectricBC(PEC);

	CalcPEC();

	Calc_LumpedElements();

	bool PMC[6];
	for (int n=0; n<6; ++n)
		PMC[n] = m_BC[n]==1;
	ApplyMagneticBC(PMC);

	//all information available for extension... create now...
	for (size_t n=0; n<m_Op_exts.size(); ++n)
		if (m_Op_exts.at(n)->BuildExtension()==false)
			m_Op_exts.at(n)->SetActive(false); //extension has nothing to do or failed to build, drop it below

	//remove inactive extensions
	std::vector<Operator_Extension*>::iterator it = m_Op_exts.begin();
	while (it!=m_Op_exts.end())
	{
		if ( (*it)->IsActive() == false)
		{
			DeleteExtension((*it));
			it = m_Op_exts.begin(); //restart search for inactive extension
		}
		else
			++it;
	}

	if (m_DebugFlags & debugMaterial)
		DumpMaterial2File( "material_dump" );
	if (m_DebugFlags & debugOperator)
		DumpOperator2File( "operator_dump" );
	if (m_DebugFlags & debugPEC)
		DumpPEC2File( "PEC_dump" );

	if (m_ECTable && (g_settings.GetVerboseLevel()>0))
		cout << "Operator: " << m_ECTable->Size() << " entries in the material table with the extensions, " << m_ECTable->Bytes()/1024 << " KiB" << endl;

	// the circuit values are no longer needed, unless the coefficients are computed from them (FreeCoeffs())
	if (m_ECCoeffs==NULL)
		FreeEC();

	m_Coeffs->Finalize();
}

bool Operator::IsInPML(const unsigned int pos[3]) const
{
	for (int n=0; n<3; ++n)
	{
		const int lo = m_BC_Size[2*n], hi = m_BC_Size[2*n+1];
		if (((lo>0) && (pos[n]<=(unsigned int)lo)) || ((hi>0) && (pos[n]+hi+1>=numLines[n])))
			return true;
	}
	return false;
}

void Operator::ApplyElectricBC(bool* dirs)
{
	if (!dirs)
		return;

	unsigned int pos[3];
	for (int n=0; n<3; ++n)
	{
		int nP = (n+1)%3;
		int nPP = (n+2)%3;
		for (pos[nP]=0; pos[nP]<numLines[nP]; ++pos[nP])
		{
			for (pos[nPP]=0; pos[nPP]<numLines[nPP]; ++pos[nPP])
			{
				if (dirs[2*n])
				{
					// set to PEC
					pos[n] = 0;
					SetVV(nP, pos[0],pos[1],pos[2], 0 );
					SetVI(nP, pos[0],pos[1],pos[2], 0 );
					SetVV(nPP,pos[0],pos[1],pos[2], 0 );
					SetVI(nPP,pos[0],pos[1],pos[2], 0 );
				}

				if (dirs[2*n+1])
				{
					// set to PEC
					pos[n] = numLines[n]-1;
					SetVV(n,  pos[0],pos[1],pos[2], 0 ); // these are outside the FDTD-domain as defined by the main disc
					SetVI(n,  pos[0],pos[1],pos[2], 0 ); // these are outside the FDTD-domain as defined by the main disc

					SetVV(nP, pos[0],pos[1],pos[2], 0 );
					SetVI(nP, pos[0],pos[1],pos[2], 0 );
					SetVV(nPP,pos[0],pos[1],pos[2], 0 );
					SetVI(nPP,pos[0],pos[1],pos[2], 0 );
				}
			}
		}
	}
}

void Operator::ApplyMagneticBC(bool* dirs)
{
	if (!dirs)
		return;

	unsigned int pos[3];
	for (int n=0; n<3; ++n)
	{
		int nP = (n+1)%3;
		int nPP = (n+2)%3;
		for (pos[nP]=0; pos[nP]<numLines[nP]; ++pos[nP])
		{
			for (pos[nPP]=0; pos[nPP]<numLines[nPP]; ++pos[nPP])
			{
				if (dirs[2*n])
				{
					// set to PMC
					pos[n] = 0;
					SetII(n,  pos[0],pos[1],pos[2], 0 );
					SetIV(n,  pos[0],pos[1],pos[2], 0 );
					SetII(nP, pos[0],pos[1],pos[2], 0 );
					SetIV(nP, pos[0],pos[1],pos[2], 0 );
					SetII(nPP,pos[0],pos[1],pos[2], 0 );
					SetIV(nPP,pos[0],pos[1],pos[2], 0 );
				}

				if (dirs[2*n+1])
				{
					// set to PMC
					pos[n] = numLines[n]-2;
					SetII(nP, pos[0],pos[1],pos[2], 0 );
					SetIV(nP, pos[0],pos[1],pos[2], 0 );
					SetII(nPP,pos[0],pos[1],pos[2], 0 );
					SetIV(nPP,pos[0],pos[1],pos[2], 0 );
				}

				// the last current lines are outside the FDTD domain and cannot be iterated by the FDTD engine
				pos[n] = numLines[n]-1;
				SetII(n,  pos[0],pos[1],pos[2], 0 );
				SetIV(n,  pos[0],pos[1],pos[2], 0 );
				SetII(nP, pos[0],pos[1],pos[2], 0 );
				SetIV(nP, pos[0],pos[1],pos[2], 0 );
				SetII(nPP,pos[0],pos[1],pos[2], 0 );
				SetIV(nPP,pos[0],pos[1],pos[2], 0 );
			}
		}
	}
}

void Operator::StoreMaterial(int ny, const unsigned int* pos, const double* EffMat) const
{
	if (m_epsR_ptr)
		(*m_epsR_ptr)(ny, pos[0], pos[1], pos[2]) = EffMat[0];
	if (m_kappa_ptr)
		(*m_kappa_ptr)(ny, pos[0], pos[1], pos[2]) = EffMat[1];
	if (m_mueR_ptr)
		(*m_mueR_ptr)(ny, pos[0], pos[1], pos[2]) = EffMat[2];
	if (m_sigma_ptr)
		(*m_sigma_ptr)(ny, pos[0], pos[1], pos[2]) = EffMat[3];
}

bool Operator::Calc_ECPos(int ny, const unsigned int* pos, double* EC, const std::vector<CSPrimitives*>& vPrims) const
{
	double EffMat[4];
	Calc_EffMatPos(ny,pos,EffMat, vPrims);
	StoreMaterial(ny, pos, EffMat);

	double delta = GetEdgeLength(ny,pos);
	double area  = GetEdgeArea(ny,pos);

	if (delta)
	{
		EC[0] = EffMat[0] * area/delta;
		EC[1] = EffMat[1] * area/delta;
	}
	else
	{
		EC[0] = 0;
		EC[1] = 0;
	}

	delta = GetEdgeLength(ny,pos,true);
	area  = GetEdgeArea(ny,pos,true);

	if (delta)
	{
		EC[2] = EffMat[2] * area/delta;
		EC[3] = EffMat[3] * area/delta;
	}
	else
	{
		EC[2] = 0;
		EC[3] = 0;
	}

	return true;
}

double Operator::GetRawDiscDelta(int ny, const int pos) const
{
	//numLines[ny] is expected to be larger then 1 !

	if (pos<0)
		return (discLines[ny][0] - discLines[ny][1]);
	if (pos>=(int)numLines[ny]-1)
		return (discLines[ny][numLines[ny]-2] - discLines[ny][numLines[ny]-1]);

	return (discLines[ny][pos+1] - discLines[ny][pos]);
}

bool Operator::GetCellCenterMaterialAvgCoord(const int pos[], double coord[3]) const
{
	unsigned int ui_pos[3];
	for (int n=0;n<3;++n)
	{
		if ((pos[n]<0) || (pos[n]>=(int)numLines[n]))
			return false;
		ui_pos[n] = pos[n];
	}
	GetNodeCoords(ui_pos, coord, true);
	return true;
}

double Operator::GetMaterial(int ny, const double* coords, int MatType, const std::vector<CSPrimitives*>& vPrims, bool markAsUsed) const
{
	return GetMaterialValue(CSX->GetPropertyByCoordPriority(coords,vPrims,markAsUsed), ny, coords, MatType);
}

void Operator::GetMaterials(int ny, const double* coords, int type1, int type2, double& val1, double& val2, const std::vector<CSPrimitives*>& vPrims, bool markAsUsed) const
{
	CSProperties* prop = CSX->GetPropertyByCoordPriority(coords,vPrims,markAsUsed);
	val1 = GetMaterialValue(prop, ny, coords, type1);
	val2 = GetMaterialValue(prop, ny, coords, type2);
}

double Operator::GetMaterialValue(CSProperties* prop, int ny, const double* coords, int MatType) const
{
	// only CSPropMaterial and its subclasses have the type MATERIAL: no dynamic_cast, which compares type names across the libraries
	CSPropMaterial* mat = (prop && (prop->GetType() & CSProperties::MATERIAL)) ? static_cast<CSPropMaterial*>(prop) : NULL;
	if (mat)
	{
		switch (MatType)
		{
		case 0:
			return mat->GetEpsilonWeighted(ny,coords);
		case 1:
			return mat->GetKappaWeighted(ny,coords);
		case 2:
			return mat->GetMueWeighted(ny,coords);
		case 3:
			return mat->GetSigmaWeighted(ny,coords);
		case 4:
			return mat->GetDensityWeighted(coords);
		default:
			cerr << "Operator::GetMaterial: Error: unknown material type" << endl;
			return 0;
		}
	}

	switch (MatType)
	{
	case 0:
		return GetBackgroundEpsR();
	case 1:
		return GetBackgroundKappa();
	case 2:
		return GetBackgroundMueR();
	case 3:
		return GetBackgroundSigma();
	case 4:
		return GetBackgroundDensity();
	default:
		cerr << "Operator::GetMaterial: Error: unknown material type" << endl;
		return 0;
	}
}

bool Operator::AverageMatCellCenter(int ny, const unsigned int* pos, double* EffMat, const std::vector<CSPrimitives*>& vPrims) const
{
	double eps, kappa, mue;   // GetMaterials()
	int n=ny;
	double coord[3];
	int nP = (n+1)%3;
	int nPP = (n+2)%3;

	int loc_pos[3] = {(int)pos[0],(int)pos[1],(int)pos[2]};
	// the cell above the last line is outside of the mesh: the material of the one below, as AverageMatQuarterCell()
	auto cellCenter = [&]() {
		if (!GetCellCenterMaterialAvgCoord(loc_pos,coord))
			return false;
		for (int i=0; i<3; ++i)
			if (coord[i] > discLines[i][numLines[i]-1])
				coord[i] = 0.5*(discLines[i][numLines[i]-2] + discLines[i][numLines[i]-1]);
		return true;
	};
	double A_n;
	double area = 0;
	EffMat[0] = 0;
	EffMat[1] = 0;
	EffMat[2] = 0;
	EffMat[3] = 0;

	//******************************* epsilon,kappa averaging *****************************//
	//shift up-right
	if (cellCenter())
	{
		A_n = GetNodeArea(ny,loc_pos,true);
		GetMaterials(n, coord, 0, 1, eps, kappa, vPrims);
		EffMat[0] += eps*A_n;
		EffMat[1] += kappa*A_n;
		area+=A_n;
	}

	//shift up-left
	--loc_pos[nP];
	if (cellCenter())
	{
		A_n = GetNodeArea(ny,loc_pos,true);
		GetMaterials(n, coord, 0, 1, eps, kappa, vPrims);
		EffMat[0] += eps*A_n;
		EffMat[1] += kappa*A_n;
		area+=A_n;
	}

	//shift down-right
	++loc_pos[nP];
	--loc_pos[nPP];
	if (cellCenter())
	{
		A_n = GetNodeArea(ny,loc_pos,true);
		GetMaterials(n, coord, 0, 1, eps, kappa, vPrims);
		EffMat[0] += eps*A_n;
		EffMat[1] += kappa*A_n;
		area+=A_n;
	}

	//shift down-left
	--loc_pos[nP];
	if (cellCenter())
	{
		A_n = GetNodeArea(ny,loc_pos,true);
		GetMaterials(n, coord, 0, 1, eps, kappa, vPrims);
		EffMat[0] += eps*A_n;
		EffMat[1] += kappa*A_n;
		area+=A_n;
	}

	EffMat[0]*=EPS0/area;
	EffMat[1]/=area;

	//******************************* mu,sigma averaging *****************************//
	loc_pos[0]=pos[0];
	loc_pos[1]=pos[1];
	loc_pos[2]=pos[2];
	double length=0;
	double delta_ny,sigma;
	//shift down
	--loc_pos[n];
	if (cellCenter())
	{
		delta_ny = GetNodeWidth(n,loc_pos,true);
		GetMaterials(n, coord, 2, 3, mue, sigma, vPrims);
		EffMat[2] += delta_ny / mue;
		if (sigma)
			EffMat[3] += delta_ny / sigma;
		else
			EffMat[3] = 0;
		length+=delta_ny;
	}

	//shift up
	++loc_pos[n];
	if (cellCenter())
	{
		delta_ny = GetNodeWidth(n,loc_pos,true);
		GetMaterials(n, coord, 2, 3, mue, sigma, vPrims);
		EffMat[2] += delta_ny / mue;
		if (sigma)
			EffMat[3] += delta_ny / sigma;
		else
			EffMat[3] = 0;
		length+=delta_ny;
	}

	EffMat[2] = length * MUE0 / EffMat[2];
	if (EffMat[3]) EffMat[3]=length / EffMat[3];

	for (int n=0; n<4; ++n)
		if (std::isnan(EffMat[n]) || std::isinf(EffMat[n]))
		{
			cerr << "Operator::" << __func__ << ": Error, an effective material parameter is not a valid result, this should NOT have happened..." << endl;
			cerr << ny << "@" << n << " : " << pos[0] << "," << pos[1] << ","  << pos[2] << endl;
			throw std::runtime_error("Operator: effective material parameter is NaN/Inf");
		}
	return true;
}

bool Operator::AverageMatQuarterCell(int ny, const unsigned int* pos, double* EffMat, const std::vector<CSPrimitives*>& vPrims) const
{
	double eps, kappa, mue;   // GetMaterials()
	int n=ny;
	double coord[3];
	double shiftCoord[3];
	int nP = (n+1)%3;
	int nPP = (n+2)%3;
	coord[0] = discLines[0][pos[0]];
	coord[1] = discLines[1][pos[1]];
	coord[2] = discLines[2][pos[2]];
	double delta=GetRawDiscDelta(n,pos[n]);
	double deltaP=GetRawDiscDelta(nP,pos[nP]);
	double deltaPP=GetRawDiscDelta(nPP,pos[nPP]);
	double delta_M=GetRawDiscDelta(n,pos[n]-1);
	double deltaP_M=GetRawDiscDelta(nP,pos[nP]-1);
	double deltaPP_M=GetRawDiscDelta(nPP,pos[nPP]-1);

	int loc_pos[3] = {(int)pos[0],(int)pos[1],(int)pos[2]};
	double A_n;
	double area = 0;

	//******************************* epsilon,kappa averaging *****************************//
	//shift up-right
	shiftCoord[n] = coord[n]+delta*0.5;
	shiftCoord[nP] = coord[nP]+deltaP*0.25;
	shiftCoord[nPP] = coord[nPP]+deltaPP*0.25;
	A_n = GetNodeArea(ny,loc_pos,true);
	GetMaterials(n, shiftCoord, 0, 1, eps, kappa, vPrims);
	EffMat[0] = eps*A_n;
	EffMat[1] = kappa*A_n;
	area+=A_n;

	//shift up-left
	shiftCoord[n] = coord[n]+delta*0.5;
	shiftCoord[nP] = coord[nP]-deltaP_M*0.25;
	shiftCoord[nPP] = coord[nPP]+deltaPP*0.25;

	--loc_pos[nP];
	A_n = GetNodeArea(ny,loc_pos,true);
	GetMaterials(n, shiftCoord, 0, 1, eps, kappa, vPrims);
	EffMat[0] += eps*A_n;
	EffMat[1] += kappa*A_n;
	area+=A_n;

	//shift down-right
	shiftCoord[n] = coord[n]+delta*0.5;
	shiftCoord[nP] = coord[nP]+deltaP*0.25;
	shiftCoord[nPP] = coord[nPP]-deltaPP_M*0.25;
	++loc_pos[nP];
	--loc_pos[nPP];
	A_n = GetNodeArea(ny,loc_pos,true);
	GetMaterials(n, shiftCoord, 0, 1, eps, kappa, vPrims);
	EffMat[0] += eps*A_n;
	EffMat[1] += kappa*A_n;
	area+=A_n;

	//shift down-left
	shiftCoord[n] = coord[n]+delta*0.5;
	shiftCoord[nP] = coord[nP]-deltaP_M*0.25;
	shiftCoord[nPP] = coord[nPP]-deltaPP_M*0.25;
	--loc_pos[nP];
	A_n = GetNodeArea(ny,loc_pos,true);
	GetMaterials(n, shiftCoord, 0, 1, eps, kappa, vPrims);
	EffMat[0] += eps*A_n;
	EffMat[1] += kappa*A_n;
	area+=A_n;

	EffMat[0]*=EPS0/area;
	EffMat[1]/=area;

	//******************************* mu,sigma averaging *****************************//
	loc_pos[0]=pos[0];
	loc_pos[1]=pos[1];
	loc_pos[2]=pos[2];
	double length=0;

	//shift down
	shiftCoord[n] = coord[n]-delta_M*0.25;
	shiftCoord[nP] = coord[nP]+deltaP*0.5;
	shiftCoord[nPP] = coord[nPP]+deltaPP*0.5;
	--loc_pos[n];
	double delta_ny = GetNodeWidth(n,loc_pos,true);
	double sigma;
	GetMaterials(n, shiftCoord, 2, 3, mue, sigma, vPrims);
	EffMat[2] = delta_ny / mue;
	if (sigma)
		EffMat[3] = delta_ny / sigma;
	else
		EffMat[3] = 0;
	length=delta_ny;

	//shift up
	shiftCoord[n] = coord[n]+delta*0.25;
	shiftCoord[nP] = coord[nP]+deltaP*0.5;
	shiftCoord[nPP] = coord[nPP]+deltaPP*0.5;
	++loc_pos[n];
	delta_ny = GetNodeWidth(n,loc_pos,true);
	GetMaterials(n, shiftCoord, 2, 3, mue, sigma, vPrims);
	EffMat[2] += delta_ny / mue;
	if (sigma)
		EffMat[3] += delta_ny / sigma;
	else
		EffMat[3] = 0;
	length+=delta_ny;

	EffMat[2] = length * MUE0 / EffMat[2];
	if (EffMat[3]) EffMat[3]=length / EffMat[3];

	for (int n=0; n<4; ++n)
		if (std::isnan(EffMat[n]) || std::isinf(EffMat[n]))
		{
			cerr << "Operator::" << __func__ << ": Error, An effective material parameter is not a valid result, this should NOT have happened..." << endl;
			cerr << ny << "@" << n << " : " << pos[0] << "," << pos[1] << ","  << pos[2] << endl;
			throw std::runtime_error("Operator: effective material parameter is NaN/Inf");
		}

	return true;
}

bool Operator::Calc_EffMatPos(int ny, const unsigned int* pos, double* EffMat, const std::vector<CSPrimitives*>& vPrims) const
{
	switch (m_MatAverageMethod)
	{
	case QuarterCell:
		return AverageMatQuarterCell(ny, pos, EffMat, vPrims);
	case CentralCell:
		return AverageMatCellCenter(ny, pos, EffMat, vPrims);
	default:
		throw std::runtime_error(std::string("Operator::") + __func__ + ": Error, unknown material averaging method");
	}
}

double Operator::SetLumpedEdge(int n, const unsigned int pos[3], double C, double G)
{
	const auto edge = m_LumpedEdges.emplace(3*GetECIndex(pos) + n, GetEC(EC_CAP, n, pos));
	if (edge.second && (G<0))
		G = 0;   // not the conductivity of the material
	const double C_cell = edge.first->second;
	const double ec[4] = {std::max(C, C_cell), G, 0, 0};
	const unsigned int mask = ((C>0) ? (1u<<EC_CAP) : 0) | ((G>=0) ? (1u<<EC_CON) : 0);
	if (mask)
		SetEC(n, pos, mask, ec);
	return GetEC(EC_CAP, n, pos);
}

int Operator::SnapLumpedBox(const double* start, const double* stop, int ny, unsigned int* uiStart, unsigned int* uiStop) const
{
	int dim = Operator::SnapBox2Mesh(start, stop, uiStart, uiStop, false, true);
	if (dim<0)
		return dim;
	for (int n=0; n<3; ++n)
	{
		if ((n==ny) || (uiStop[n]==uiStart[n]))
			continue;
		// a box that only touches the range of a line does not have it, whatever the rounding; an end may be far outside
		const double tol = 1e-6*std::min(fabs(stop[n]-start[n]), discLines[n][numLines[n]-1]-discLines[n][0]);
		bool inside;
		uiStart[n] = SnapToMeshLine(n, std::min(start[n],stop[n])+tol, inside, false, true);
		uiStop[n] = SnapToMeshLine(n, std::max(start[n],stop[n])-tol, inside, false, true);
		if (uiStop[n]==uiStart[n])
			--dim;
	}
	return dim;
}

int Operator::GetLumpedEdges(CSPrimBox* box, int n, std::vector<std::vector<LumpedEdge>>& planes, std::vector<LumpedEdge>& caps) const
{
	planes.clear();
	caps.clear();
	unsigned int start[3], stop[3];
	// snap to the native coordinate system
	const int dim = SnapLumpedBox(box->GetStartCoord()->GetCoords(m_MeshType), box->GetStopCoord()->GetCoords(m_MeshType), n, start, stop);
	if (dim<=0)
		return dim;

	unsigned int turn[3] = {0, 0, 0};   // the lines of a full turn, in a closed direction
	unsigned int edges[3], lines[3];
	for (int m=0; m<3; ++m)
	{
		unsigned int first, last;
		if (GetClosedMeshLines(m, first, last))
			turn[m] = last-first;
		edges[m] = stop[m]-start[m];
		lines[m] = edges[m]+1;
		if (turn[m] && (lines[m]>turn[m]))   // all the way round
			lines[m] = turn[m];
	}
	auto add = [&](std::vector<LumpedEdge>& list, int d, const unsigned int* i) {
		LumpedEdge edge = {d, {start[0]+i[0], start[1]+i[1], start[2]+i[2]}, false};
		for (int m=0; m<3; ++m)
			if (turn[m] && (edge.pos[m]>=turn[m]))
				edge.pos[m] -= turn[m];
		list.push_back(edge);
		edge.copy = true;
		for (int m=0; m<3; ++m)
			if (turn[m] && (edge.pos[m]==0))
			{
				edge.pos[m] = turn[m];
				list.push_back(edge);
			}
	};

	const int nP = (n+1)%3, nPP = (n+2)%3;
	unsigned int i[3];
	planes.resize(edges[n]);
	for (i[n]=0; i[n]<edges[n]; ++i[n])
		for (i[nP]=0; i[nP]<lines[nP]; ++i[nP])
			for (i[nPP]=0; i[nPP]<lines[nPP]; ++i[nPP])
				add(planes[i[n]], n, i);
	for (unsigned int side : {0u, edges[n]})
	{
		i[n] = side;
		for (i[nP]=0; i[nP]<edges[nP]; ++i[nP])
			for (i[nPP]=0; i[nPP]<lines[nPP]; ++i[nPP])
				add(caps, nP, i);
		for (i[nP]=0; i[nP]<lines[nP]; ++i[nP])
			for (i[nPP]=0; i[nPP]<edges[nPP]; ++i[nPP])
				add(caps, nPP, i);
	}
	return dim;
}

bool Operator::Calc_LumpedElements()
{
	std::vector<CSProperties*> props = CSX->GetPropertyByType(CSProperties::LUMPED_ELEMENT);

	for (size_t i=0;i<props.size();++i)
	{

		CSPropLumpedElement* PLE = dynamic_cast<CSPropLumpedElement*>(props.at(i));

		if (PLE==NULL)
			return false; //sanity check: this should never happen!

		std::vector<CSPrimitives*> prims = PLE->GetAllPrimitives();
		for (size_t bn=0;bn<prims.size();++bn)
		{
			CSPrimBox* box = dynamic_cast<CSPrimBox*>(prims.at(bn));
			if (box)
			{	//calculate lumped element parameter

				double C = PLE->GetCapacity();
				if (C<=0)
					C = NAN;
				double R = PLE->GetResistance();
				if (R<0)
					R = NAN;

				// If this is not a parallel RC, skip this.
				if (!(this->IsLEparRC(PLE)))
					continue;


				if ((std::isnan(R)) && (std::isnan(C)))
				{
					cerr << "Operator::Calc_LumpedElements(): Warning: Lumped Element R or C not specified! skipping. "
							<< " ID: " << prims.at(bn)->GetID() << " @ Property: " << PLE->GetName() << endl;
					continue;
				}

				int ny = PLE->GetDirection();
				if ((ny<0) || (ny>2))
				{
					cerr << "Operator::Calc_LumpedElements(): Warning: Lumped Element direction is invalid! skipping. "
							<< " ID: " << prims.at(bn)->GetID() << " @ Property: " << PLE->GetName() << endl;
					continue;
				}
				std::vector<std::vector<LumpedEdge>> planes;
				std::vector<LumpedEdge> caps;
				int Snap_Dimension = GetLumpedEdges(box, ny, planes, caps);
				if (Snap_Dimension<=0)
				{
					if (Snap_Dimension>=-1)
						cerr << "Operator::Calc_LumpedElements(): Warning: Lumped Element snapping failed! Dimension is: " << Snap_Dimension << " skipping. "
								<< " ID: " << prims.at(bn)->GetID() << " @ Property: " << PLE->GetName() << endl;
					// Snap_Dimension == -2 means outside the simulation domain --> no special warning, but box probably marked as unused!
					continue;
				}

				if (planes.empty())
				{
					cerr << "Operator::Calc_LumpedElements(): Warning: Lumped Element with zero (snapped) length is invalid! skipping. "
							<< " ID: " << prims.at(bn)->GetID() << " @ Property: " << PLE->GetName() << endl;
					continue;
				}

				//calculate geometric property for this lumped element
				double unitGC=0;
				for (const std::vector<LumpedEdge>& plane : planes)
				{
					double unitGC_Plane=0;
					// capacity/conductivity in parallel: add values
					for (const LumpedEdge& edge : plane)
						if (!edge.copy)
							unitGC_Plane += GetEdgeArea(ny,edge.pos)/GetEdgeLength(ny,edge.pos);

					//capacity/conductivity in series: add reciprocal values
					unitGC += 1/unitGC_Plane;
				}
				unitGC = 1/unitGC;

				double kappa = 0;
				double epsilon = 0;
				if (R>0)
					kappa = 1 / R / unitGC;
				if (C>0)
					epsilon =  C / unitGC;
				bool smallC = false;

				for (std::vector<LumpedEdge>& plane : planes)
					for (LumpedEdge& edge : plane)
					{
						unsigned int* pos = edge.pos;
						const double A_l = GetEdgeArea(ny,pos)/GetEdgeLength(ny,pos);
						const double C_edge = SetLumpedEdge(ny, pos, epsilon*A_l, (R>0) ? kappa*A_l : -1);
						smallC |= (C>0) && (C_edge > epsilon*A_l*(1+1e-6));

						if (R==0) //make lumped element a PEC if resistance is zero
							SetPEC(ny, pos);
						else //recalculate operator inside the lumped element
							Calc_ECOperatorPos(ny,pos);
					}
				if (smallC)
					cerr << "Operator::Calc_LumpedElements(): Warning: Lumped Element capacity is smaller than that of its mesh cells, using the capacity of the cells. "
							<< " ID: " << prims.at(bn)->GetID() << " @ Property: " << PLE->GetName() << endl;

				// setup metal caps
				if (PLE->GetCaps())
					for (const LumpedEdge& edge : caps)
					{
						SetPEC(edge.n, edge.pos);
						++m_Nr_PEC[edge.n];
					}
				box->SetPrimitiveUsed(true);

			}
			else
				cerr << "Operator::Calc_LumpedElements(): Warning: Primitives other than boxes are not supported for lumped elements! skipping "
						<< prims.at(bn)->GetTypeName() << " ID: " << prims.at(bn)->GetID() << " @ Property: " << PLE->GetName() << endl;
		}
	}
	return true;
}

bool Operator::IsLEparRC(const CSPropLumpedElement* const p_prop)
{
	CSPropLumpedElement::LEtype lumpedType = p_prop->GetLEtype();

	double L = p_prop->GetInductance();

	bool IsParallelRC = (lumpedType == CSPropLumpedElement::PARALLEL) && !(L > 0.0);

	// This needs to be something that isn't a parallel RC circuit to add data to this extension.
	return IsParallelRC;
}

void Operator::Init_EC(bool dense)
{
	InitGeometry();
	FreeEC();
	FreeECTable();
	m_LumpedEdges.clear();
	m_ECZeroLines = 0;
	const size_t nodes = MainOp->GetSize();
	m_ECTableLimit = GetECTableLimit(nodes);
	if (!dense)
	{
		// zero filled: entry 0 is no material, a multi-grid leaves out the lines of its sub-grid
		m_ECTable = new EC_Table();
		m_ECIndex.Init("m_ECIndex", numLines);
		return;
	}
	for (int n=0; n<3; ++n)
	{
		EC_C[n] = new FDTD_FLOAT[nodes];
		EC_G[n] = new FDTD_FLOAT[nodes];
		EC_L[n] = new FDTD_FLOAT[nodes];
		EC_R[n] = new FDTD_FLOAT[nodes];
	}
	// all 0 (a multi-grid leaves out the lines of its sub-grid), on the build threads
	ParallelFor(nodes, [this](unsigned int, size_t begin, size_t end) {
		for (int n=0; n<3; ++n)
		{
			std::fill(EC_C[n]+begin, EC_C[n]+end, 0);
			std::fill(EC_G[n]+begin, EC_G[n]+end, 0);
			std::fill(EC_L[n]+begin, EC_L[n]+end, 0);
			std::fill(EC_R[n]+begin, EC_R[n]+end, 0);
		}
	});
}

void Operator::ReleaseFreedMemory()
{
#ifdef __GLIBC__
	// the tables of the build threads came from the arenas of these threads: glibc keeps their memory
	// for them when freed, so it would count for the rest of the run
	malloc_trim(0);
#endif
}

size_t Operator::GetECTableLimit(size_t nodes) const
{
	// an entry costs about 140 bytes with its lookup, the dense circuit values 48 per node: beyond a
	// quarter of the nodes the table does not pay; never more than the 32 bit index can address
	size_t limit = std::min<size_t>(nodes/4, UINT32_MAX-1);
	if (const char* env = getenv("OPENEMS_EC_TABLE_LIMIT"))   // for testing the dense fallback
		limit = std::min<size_t>(limit, strtoull(env, NULL, 10));
	return std::max<size_t>(limit, 1);
}

void Operator::ECTableToDense()
{
	if (m_ECTable==NULL)
		return;
	if (g_settings.GetVerboseLevel()>0)
		cout << "Operator: " << m_ECTable->Size() << " distinct materials, more than the material table is worth: the circuit values go dense" << endl;
	const size_t nodes = MainOp->GetSize();
	FDTD_FLOAT* ec[4][3];
	for (int k=0; k<4; ++k)
		for (int n=0; n<3; ++n)
			ec[k][n] = new FDTD_FLOAT[nodes];
	ParallelFor(numLines[0], [&](unsigned int, size_t begin, size_t end) {
		unsigned int pos[3];
		for (pos[0]=begin; pos[0]<end; ++pos[0])
			for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
				for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
				{
					const size_t i = GetECIndex(pos);
					for (int k=0; k<4; ++k)
						for (int n=0; n<3; ++n)
							ec[k][n][i] = GetEC(k, n, pos);
				}
	});
	// the dumps' material in arrays, from the table
	if (m_ECKeep)
	{
		AllocMaterialArrays();
		ArrayLib::ArrayNIJK<float>* mat[4] = {m_epsR_ptr, m_kappa_ptr, m_mueR_ptr, m_sigma_ptr};
		ParallelFor(numLines[0], [&](unsigned int, size_t begin, size_t end) {
			unsigned int pos[3];
			for (pos[0]=begin; pos[0]<end; ++pos[0])
				for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
					for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
						for (int t=0; t<4; ++t)
							if (mat[t])
								for (int n=0; n<3; ++n)
									(*mat[t])(n, pos[0], pos[1], pos[2]) = GetTableMaterial(t, n, pos);
		});
	}
	FreeEC();
	FreeECTable();
	for (int n=0; n<3; ++n)
	{
		EC_C[n] = ec[EC_CAP][n];
		EC_G[n] = ec[EC_CON][n];
		EC_L[n] = ec[EC_IND][n];
		EC_R[n] = ec[EC_RES][n];
	}
}

bool Operator::Calc_EC()
{
	if (CSX==NULL)
	{
		cerr << "CartOperator::Calc_EC: CSX not given or invalid!!!" << endl;
		return false;
	}

	MainOp->SetPos(0,0,0);

	unsigned int numThreads = GetBuildThreads();
	std::vector<unsigned int> start, stop;
	CalcStartStopLines(numThreads, start, stop);
	if (g_settings.GetVerboseLevel()>0)
		cout << "Building the operator on " << numThreads << " threads." << endl;

	// the x lines one by one to the threads as they get done: the material lookups cost unevenly
	std::vector<unsigned int> lines;
	for (unsigned int n=0; n<numThreads; ++n)
		for (unsigned int x=start.at(n); x<=stop.at(n); ++x)
			lines.push_back(x);

	if (m_ECTable==NULL)
	{
		ParallelForEach(lines.size(), numThreads, [&](unsigned int, size_t i) {
			Calc_EC_Range(lines[i], lines[i]);
		});
		return true;
	}

	// the material table: each thread finds the materials of its lines in a table of its own, the
	// tables are merged and the index of each node mapped to the merged one
	const size_t limit = m_ECTableLimit;
	std::vector<std::unique_ptr<EC_Table> > local(numThreads);
	std::vector<unsigned int> lineThread(numLines[0], 0);
	std::atomic<size_t> entries(0);
	std::atomic<bool> tooMany(false);
	ParallelForEach(lines.size(), numThreads, [&](unsigned int t, size_t i) {
		if (tooMany)
			return;
		if (!local[t])
			local[t].reset(new EC_Table());
		lineThread[lines[i]] = t;
		const size_t before = local[t]->Size();
		Calc_EC_Range(lines[i], lines[i], local[t].get());
		if ((entries += local[t]->Size()-before) > limit)
			tooMany = true;
	});
	if (tooMany)
	{
		// the materials hardly repeat (a weighting function, a discrete material): build again, dense
		local.clear();
		ReleaseFreedMemory();
		if (g_settings.GetVerboseLevel()>0)
			cout << "Operator: more than " << limit << " distinct materials, more than the material table is worth: the circuit values go dense" << endl;
		Init_EC(true);
		InitDataStorage();   // the dumps' material in arrays, as Calc_EC_Range() fills them
		ParallelForEach(lines.size(), numThreads, [&](unsigned int, size_t i) {
			Calc_EC_Range(lines[i], lines[i]);
		});
		return true;
	}

	std::vector<std::vector<uint32_t> > remap(numThreads);
	for (unsigned int t=0; t<numThreads; ++t)
	{
		if (!local[t])
			continue;
		remap[t].resize(local[t]->Size());
		for (size_t j=0; j<local[t]->Size(); ++j)
			remap[t][j] = m_ECTable->Intern((*local[t])[j]);
		local[t].reset();
	}
	ReleaseFreedMemory();
	ParallelFor(numLines[0], [&](unsigned int, size_t begin, size_t end) {
		unsigned int pos[3] = {0, 0, 0};
		for (pos[0]=begin; pos[0]<end; ++pos[0])
		{
			// a line no thread built (a multi-grid's sub-grid) has index 0 everywhere, entry 0 in every table
			const std::vector<uint32_t>& r = remap[lineThread[pos[0]]];
			if (r.empty())
				continue;
			uint32_t* idx = &m_ECIndex(pos[0], 0, 0);
			for (size_t j=0; j<(size_t)numLines[1]*numLines[2]; ++j)
				idx[j] = r[idx[j]];
		}
	});
	if (g_settings.GetVerboseLevel()>0)
		cout << "Operator: " << m_ECTable->Size() << " distinct materials for " << MainOp->GetSize() << " nodes (" << entries << " in the tables of the build threads)" << endl;
	return true;
}

unsigned int Operator::GetBuildThreads() const
{
	if ((m_numThreads==0) || (m_numThreads>AvailableThreads()))
		return AvailableThreads();
	return m_numThreads;
}

void Operator::ParallelFor(size_t count, const std::function<void(unsigned int thread, size_t begin, size_t end)>& fn) const
{
	::ParallelFor(count, GetBuildThreads(), fn);
}

void Operator::CalcStartStopLines(unsigned int &numThreads, std::vector<unsigned int> &start, std::vector<unsigned int> &stop) const
{
	std::vector<unsigned int> jpt = AssignJobs2Threads(numLines[0], numThreads, true);

	numThreads = jpt.size();

	start.resize(numThreads);
	stop.resize(numThreads);

	start.at(0)=0;
	stop.at(0)=jpt.at(0)-1;

	for (unsigned int n=1; n<numThreads; n++)
	{
		start.at(n) = stop.at(n-1)+1;
		stop.at(n) = start.at(n) + jpt.at(n) - 1;
	}
}

// the box reaches to the neighboring mesh lines, or over the whole axis for a negative position
void Operator::GetNodeBox(int posX, int posY, int posZ, double boundBox[6]) const
{
	int BBpos[3] = {posX, posY, posZ};
	for (int n=0;n<3;++n)
	{
		if (BBpos[n]<0)
		{
			boundBox[2*n]   = this->GetDiscLine(n,0);
			boundBox[2*n+1] = this->GetDiscLine(n,numLines[n]-1);
		}
		else
		{
			boundBox[2*n]   = this->GetDiscLine(n, std::max(0, BBpos[n]-1));
			boundBox[2*n+1] = this->GetDiscLine(n, std::min(int(numLines[n])-1, BBpos[n]+1));
		}
		// one cell beyond the mesh: the material of the last line is also taken from outside of it
		int last = (int)numLines[n]-1;
		if (BBpos[n]<=0)                          // the first line or the whole axis
			boundBox[2*n]   -= this->GetDiscLine(n,1) - this->GetDiscLine(n,0);
		if ((BBpos[n]<0) || (BBpos[n]==last))     // the last line or the whole axis
			boundBox[2*n+1] += this->GetDiscLine(n,last) - this->GetDiscLine(n,last-1);
	}
}

std::vector<CSPrimitives*> Operator::GetPrimitivesBoundBox(int posX, int posY, int posZ, CSProperties::PropertyType type) const
{
	double boundBox[6];
	GetNodeBox(posX, posY, posZ, boundBox);
	return CSX->GetPrimitivesByBoundBox(boundBox, true, type);
}

// a search in fewer primitives, which are not sorted again
std::vector<CSPrimitives*> Operator::GetPrimitivesBoundBox(int posX, int posY, int posZ, const std::vector<CSPrimitives*>& prims) const
{
	double boundBox[6];
	GetNodeBox(posX, posY, posZ, boundBox);
	return CSX->GetPrimitivesByBoundBox(boundBox, prims);
}

// the primitives of the node among those of its column, these among those of its x line
const std::vector<CSPrimitives*>& PrimitiveLookup::Near(const unsigned int pos[3])
{
	const int x = pos[0], y = pos[1];
	if (x!=m_X)
		m_Line = m_Op->GetPrimitivesBoundBox(x, -1, -1, m_Type);
	if ((x!=m_X) || (y!=m_Y))
		m_Column = m_Op->GetPrimitivesBoundBox(x, y, -1, m_Line);
	m_X = x;
	m_Y = y;
	if (m_Column.empty())
		return m_Column;
	m_Node = m_Op->GetPrimitivesBoundBox(x, y, pos[2], m_Column);
	return m_Node;
}

void Operator::Calc_EC_Range(unsigned int xStart, unsigned int xStop, EC_Table* table)
{
	unsigned int ipos;
	unsigned int pos[3];
	double inEC[4];
	EC_Table::Entry entry;
	std::memset(&entry, 0, sizeof(entry));
	PrimitiveLookup lookup(this, CSProperties::MATERIAL);
	for (pos[0]=xStart; pos[0]<=xStop; ++pos[0])
	{
		for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
		{
			for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
			{
				const std::vector<CSPrimitives*>& vPrims = lookup.Near(pos);
				ipos = GetECIndex(pos);
				if (table)
				{
					// the effective material of the node, GetEC() multiplies it with the geometry of the edge
					for (int n=0; n<3; ++n)
					{
						Calc_EffMatPos(n, pos, entry.v+4*n, vPrims);
						StoreMaterial(n, pos, entry.v+4*n);
					}
					m_ECIndex.data(ipos) = table->Intern(entry);
					continue;
				}
				for (int n=0; n<3; ++n)
				{
					Calc_ECPos(n,pos,inEC,vPrims);
					EC_C[n][ipos]=inEC[0];
					EC_G[n][ipos]=inEC[1];
					EC_L[n][ipos]=inEC[2];
					EC_R[n][ipos]=inEC[3];
				}
			}
		}
	}
}

void Operator::SetTimestepFactor(double factor)
{
	if ((factor<=0) || (factor>1))
	{
		cerr << "Operator::SetTimestepFactor: Warning, invalid timestep factor, skipping!" << endl;
		return;
	}

	cout << "Operator::SetTimestepFactor: Setting timestep factor to " << factor << endl;
	m_TimeStepFactor=factor;
}

namespace
{
//! the smallest timestep a search found and where; on equal values the first in the order of the serial loops (n, z, y, x),
//! so the result does not depend on how the search is split over the threads
struct Timestep_Min
{
	double dT = 1e200;
	unsigned int n = 0;
	unsigned int pos[3] = {0, 0, 0};

	//! (n1, p1) before (n2, p2) in the order n, z, y, x
	static bool Earlier(unsigned int n1, const unsigned int p1[3], unsigned int n2, const unsigned int p2[3])
	{
		if (n1!=n2)
			return n1<n2;
		for (int a=2; a>=0; --a)
			if (p1[a]!=p2[a])
				return p1[a]<p2[a];
		return false;
	}
	void Add(double newT, unsigned int ny, const unsigned int p[3])
	{
		if (!(newT>0.0))
			return;
		if ((newT<dT) || ((newT==dT) && Earlier(ny, p, n, pos)))
		{
			dT = newT;
			n = ny;
			pos[0] = p[0]; pos[1] = p[1]; pos[2] = p[2];
		}
	}
	void Join(const Timestep_Min& o)
	{
		if ((o.dT<dT) || ((o.dT==dT) && Earlier(o.n, o.pos, n, pos)))
			*this = o;
	}
};

//! the smallest of the per thread results
double Timestep_Result(const std::vector<Timestep_Min>& found, const char* name)
{
	Timestep_Min best;
	for (size_t t=0; t<found.size(); ++t)
		best.Join(found[t]);
	if (best.dT==0)
		throw std::runtime_error("Operator::CalcTimestep: Timestep is zero... this is not supposed to happen!");
	if (g_settings.GetVerboseLevel()>1)
		cout << "Operator::" << name << ": Smallest timestep (" << best.dT << "s) found at position: " <<  best.n << " : " << best.pos[0] << ";" <<  best.pos[1] << ";" <<  best.pos[2] << endl;
	return best.dT;
}
}

double Operator::CalcTimestep()
{
	if (m_TimeStepVar==3)
		return CalcTimestep_Var3(); //the biggest one for cartesian meshes

	//variant 1 is default
	return CalcTimestep_Var1();
}

// inline: per node in the timestep loops below, the only callers (see ECGeometry())
inline void Operator::GetShiftedPos(const unsigned int pos[3], int a, int step, unsigned int q[3]) const
{
	q[0] = pos[0]; q[1] = pos[1]; q[2] = pos[2];
	const int p = (int)pos[a] + step;
	q[a] = (unsigned int)(std::min)((std::max)(p, 0), (int)numLines[a]-1);
}

////Berechnung nach Andreas Rennings Dissertation 2008, Seite 66, Formel 4.52
double Operator::CalcTimestep_Var1()
{
	m_Used_TS_Name = std::string("Rennings_1");
	// on the build threads along x
	std::vector<Timestep_Min> found(GetBuildThreads());
	ParallelFor(numLines[0], [&](unsigned int thread, size_t begin, size_t end) {
		Timestep_Min& m = found[thread];
		unsigned int pos[3], pPm[3], pPPm[3];
		for (int n=0; n<3; ++n)
		{
			int nP = (n+1)%3;
			int nPP = (n+2)%3;
			for (pos[0]=begin; pos[0]<end; ++pos[0])
				for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
					for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
					{
						GetShiftedPos(pos, nP, -1, pPm);
						GetShiftedPos(pos, nPP, -1, pPPm);
						m.Add(2/sqrt( ( 4/GetEC(EC_IND,nP,pos) + 4/GetEC(EC_IND,nP,pPPm) + 4/GetEC(EC_IND,nPP,pos) + 4/GetEC(EC_IND,nPP,pPm)) / GetEC(EC_CAP,n,pos) ), n, pos);
					}
		}
	});
	dT = Timestep_Result(found, "CalcTimestep_Var1");
	return 0;
}

double min(double* val, unsigned int count)
{
	if (count==0)
		return 0.0;
	double min = val[0];
	for (unsigned int n=1; n<count; ++n)
		if (val[n]<min)
			min = val[n];
	return min;
}

//Berechnung nach Andreas Rennings Dissertation 2008, Seite 76 ff, Formel 4.77 ff
double Operator::CalcTimestep_Var3()
{
	m_Used_TS_Name = std::string("Rennings_2");
	// on the build threads along x
	std::vector<Timestep_Min> found(GetBuildThreads());
	ParallelFor(numLines[0], [&](unsigned int thread, size_t begin, size_t end) {
		Timestep_Min& m = found[thread];
		auto L = [this](int d, const unsigned int* p) {return GetEC(EC_IND, d, p);};
		auto C = [this](int d, const unsigned int* p) {return GetEC(EC_CAP, d, p);};
		unsigned int pos[3], pP[3], pPP[3], pN[3], pPm[3], pPPm[3];
		double w_total=0;
		double wqp=0,wt1=0,wt2=0;
		double wt_4[4]={0,0,0,0};
		for (int n=0; n<3; ++n)
		{
			int nP = (n+1)%3;
			int nPP = (n+2)%3;

			for (pos[0]=begin; pos[0]<end; ++pos[0])
			{
				for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
				{
					for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
					{
						// the neighbours, clamped into the mesh at its borders
						GetShiftedPos(pos, nP, 1, pP);
						GetShiftedPos(pos, nPP, 1, pPP);
						GetShiftedPos(pos, n, 1, pN);
						GetShiftedPos(pos, nP, -1, pPm);
						GetShiftedPos(pos, nPP, -1, pPPm);
						// each circuit value once: computed when read (GetEC())
						const FDTD_FLOAT Lpp_0 = L(nPP,pos), Lp_0 = L(nP,pos), Lpp_Pm = L(nPP,pPm), Lp_PPm = L(nP,pPPm);
						const FDTD_FLOAT C_0 = C(n,pos), C_P = C(n,pP), C_PP = C(n,pPP), C_Pm = C(n,pPm), C_PPm = C(n,pPPm);
						const FDTD_FLOAT Cp_0 = C(nP,pos), Cpp_0 = C(nPP,pos), Cp_N = C(nP,pN), Cpp_N = C(nPP,pN);
						wqp  = 1/(Lpp_0*C_P) + 1/(Lpp_0*C_0);
						wqp += 1/(Lp_0*C_PP) + 1/(Lp_0*C_0);
						wqp += 1/(Lpp_Pm*C_0) + 1/(Lpp_Pm*C_Pm);
						// TODO check against Rennings, formula 4.77: the mirror of the term above. Up to openEMS 0.37 this
						// term read at the diagonal neighbour (nP-1, nPP-1): the former AdrOp code did not reset its
						// Shift(nP,-1) before Shift(nPP,-1)
						wqp += 1/(Lp_PPm*C_0) + 1/(Lp_PPm*C_PPm);

						wt_4[0] = 1/(Lpp_0 *Cp_0);
						wt_4[1] = 1/(Lpp_Pm*Cp_0);
						wt_4[2] = 1/(Lp_0  *Cpp_0);
						wt_4[3] = 1/(Lp_PPm*Cpp_0);

						wt1 = wt_4[0]+wt_4[1]+wt_4[2]+wt_4[3] - 2*min(wt_4,4);

						wt_4[0] = 1/(Lpp_0 *Cp_N);
						wt_4[1] = 1/(Lpp_Pm*Cp_N);
						wt_4[2] = 1/(Lp_0  *Cpp_N);
						wt_4[3] = 1/(Lp_PPm*Cpp_N);

						wt2 = wt_4[0]+wt_4[1]+wt_4[2]+wt_4[3] - 2*min(wt_4,4);

						w_total = wqp + wt1 + wt2;
						m.Add(2/sqrt( w_total ), n, pos);
					}
				}
			}
		}
	});
	dT = Timestep_Result(found, "CalcTimestep_Var3");
	return 0;
}

// The primitives of metal that is meshed without gaps
std::vector<CSPrimitives*> Operator::GetSeamlessMetal() const
{
	std::vector<CSPrimitives*> seamless;
	for (CSProperties* prop : CSX->GetPropertyByType(CSProperties::METAL))
	{
		// not the conducting sheets: they are metal as well, but have extensions of their own
		CSPropMetal* metal = prop->ToMetal();
		if (metal && (metal->GetType()==CSProperties::METAL) && metal->GetSeamless(m_SeamlessMetal))
			for (CSPrimitives* prim : metal->GetAllPrimitives())
				seamless.push_back(prim);
	}
	return seamless;
}

bool Operator::CalcPEC()
{
	unsigned int numThreads = GetBuildThreads();

	const std::vector<CSPrimitives*> seamless = GetSeamlessMetal();
	std::unique_ptr<SurfaceSnap> snap;
	if (!seamless.empty())
	{
		snap = CreateSurfaceSnap();
		snap->Run(seamless);
		if (g_settings.GetVerboseLevel()>0)
			snap->ShowStat(cout);
		m_Snap = snap.get();
	}

	std::vector<unsigned int> start, stop;
	CalcStartStopLines(numThreads, start, stop);

	std::vector<unsigned int> counter(3*numThreads, 0);   // three PEC counters per thread, summed up below
	// the x lines one by one to the threads as they get done, as in Calc_EC()
	std::vector<unsigned int> lines;
	for (unsigned int n=0; n<numThreads; ++n)
		for (unsigned int x=start.at(n); x<=stop.at(n); ++x)
			lines.push_back(x);
	ParallelForEach(lines.size(), numThreads, [&](unsigned int thread, size_t i) {
		CalcPEC_Range(lines[i], lines[i], &counter[3*thread]);
	});

	for (int n=0; n<3; ++n)
	{
		m_Nr_PEC[n] = 0;
		for (unsigned int t=0; t<numThreads; ++t)
			m_Nr_PEC[n] += counter[3*t+n];
	}

	CalcPEC_Curves();
	CalcPEC_Sources();
	m_Snap = NULL;
	m_SnapLineEdges.clear();

	return true;
}

std::unique_ptr<SurfaceSnap> Operator::CreateSurfaceSnap() const
{
	std::vector<double> lines[3];
	for (int n=0; n<3; ++n)
		lines[n].assign(discLines[n], discLines[n]+numLines[n]);
	unsigned int first, last;
	const bool closed = GetClosedMeshLines(1, first, last);
	if (closed)
		lines[1].resize(last+1);
	return std::unique_ptr<SurfaceSnap>(new SurfaceSnap(CSX, lines, GetBuildThreads(), m_MeshType, closed));
}

void Operator::SetPEC(int n, const unsigned int pos[3])
{
	SetVV(n, pos[0], pos[1], pos[2], 0);
	SetVI(n, pos[0], pos[1], pos[2], 0);
}

void Operator::CalcPEC_Range(unsigned int startX, unsigned int stopX, unsigned int* counter)
{
	double coord[3];
	unsigned int pos[3];
	PrimitiveLookup lookup(this, CSProperties::MATERIAL | CSProperties::METAL);
	for (pos[0]=startX; pos[0]<=stopX; ++pos[0])
	{
		for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
		{
			for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
			{
				const std::vector<CSPrimitives*>& vPrims = lookup.Near(pos);
				for (int n=0; n<3; ++n)
				{
					// on or inside seamless metal, or in metal that is meshed by its edges
					bool pec = m_Snap && m_Snap->IsConductorEdge(n, pos);
					if (!pec || m_Snap->HasEdgePrimitives())
					{
						GetYeeCoords(n,pos,coord,false);
						CSPrimitives* prim = NULL;
						// a snapped primitive is used if it gave something, not by the edges in it
						CSProperties* prop = CSX->GetPropertyByCoordPriority(coord, vPrims, m_Snap==NULL, &prim);
						if (prop && !(m_Snap && m_Snap->IsSnapped(prim)))
						{
							if (!prim->GetPrimitiveUsed())
								prim->SetPrimitiveUsed(true);
							pec |= prop->GetType()==CSProperties::METAL;
						}
					}
					if (pec) //set to PEC
					{
						SetPEC(n, pos);
						++counter[n];
					}
				}
			}
		}
	}
}

void Operator::CalcPEC_Curves()
{
	//special treatment for primitives of type curve (treated as wires)
	double p1[3];
	double p2[3];
	Grid_Path path;
	auto setPEC = [&](size_t t) {
		const unsigned int pos[3] = {path.posPath[0].at(t), path.posPath[1].at(t), path.posPath[2].at(t)};
		SetPEC(path.dir.at(t), pos);
		++m_Nr_PEC[path.dir.at(t)];
	};
	std::vector<CSProperties*> vec_prop = CSX->GetPropertyByType(CSProperties::METAL);
	for (size_t p=0; p<vec_prop.size(); ++p)
	{
		CSProperties* prop = vec_prop.at(p);
		for (size_t n=0; n<prop->GetQtyPrimitives(); ++n)
		{
			CSPrimitives* prim = prop->GetPrimitive(n);
			CSPrimCurve* curv = prim->ToCurve();
			if (curv)
			{
				for (size_t i=1; i<curv->GetNumberOfPoints(); ++i)
				{
					curv->GetPoint(i-1,p1,m_MeshType);
					curv->GetPoint(i,p2,m_MeshType);
					path = FindPath(p1,p2);
					if (path.dir.size()>0)
						prim->SetPrimitiveUsed(true);
					for (size_t t=0; t<path.dir.size(); ++t)
						setPEC(t);
				}
			}
		}
	}
	if (!m_Snap)
		return;
	ForSegments(*m_Snap, false, [&](size_t segment, int n, const unsigned int pos[3], CSPrimitives*) {
		SetPEC(n, pos);
		++m_Nr_PEC[n];
		const int prio = m_Snap->GetPrimitive(m_Snap->GetSegments()[segment])->GetPriority();
		auto edge = m_SnapLineEdges.insert(std::make_pair(3*GetECIndex(pos)+n, prio)).first;
		edge->second = std::max(edge->second, prio);
	});
}

void Operator::ForSegments(const SurfaceSnap& snap, bool isLossy,
						   const std::function<void(size_t segment, int n, const unsigned int pos[3], CSPrimitives* owner)>& func)
{
	for (size_t s=0; s<snap.GetSegments().size(); ++s)
	{
		const SurfaceSnap::Segment& seg = snap.GetSegments()[s];
		double p1[3], p2[3];
		TransformCoordSystem(seg.p[0], p1, CARTESIAN, m_MeshType);
		TransformCoordSystem(seg.p[1], p2, CARTESIAN, m_MeshType);
		const Grid_Path path = FindPath(p1,p2);
		for (size_t t=0; t<path.dir.size(); ++t)
		{
			unsigned int pos[3] = {path.posPath[0].at(t), path.posPath[1].at(t), path.posPath[2].at(t)};
			double coord[3];
			GetYeeCoords(path.dir.at(t), pos, coord, false);
			TransformCoordSystem(coord, coord, m_MeshType, CARTESIAN);
			CSPrimitives* owner = snap.GetOwner(seg, coord);
			if (!owner || (((owner->GetProperty()->GetType() & CSProperties::CONDUCTINGSHEET)!=0)!=isLossy))
				continue;
			owner->SetPrimitiveUsed(true);
			func(s, path.dir.at(t), pos, owner);
		}
	}
}

void Operator::CalcPEC_Sources()
{
	m_SourceTaken.clear();
	if (!m_Snap)
		return;
	const CSProperties::PropertyType solid = (CSProperties::PropertyType)(CSProperties::MATERIAL | CSProperties::METAL);
	std::vector<SurfaceSnap::Edge> edges;
	std::vector<int> prio;      // of the source
	auto add = [&](CSPrimitives* prim, int n, unsigned int pos[3], const std::vector<CSPrimitives*>& vPrims) {
		CSPropExcitation* exc = prim->GetProperty()->ToExcitation();
		if (!exc || !exc->GetEnabled() || (exc->GetExcitType()!=0) || !exc->GetActiveDir(n))
			return;
		double coord[3];
		GetYeeCoords(n, pos, coord, false);
		CSProperties* prop = CSX->GetPropertyByCoordPriority(coord, vPrims, false);
		if (prop && (prop->GetType()==CSProperties::METAL))
			return;
		SurfaceSnap::Edge e = {n, {pos[0], pos[1], pos[2]}};
		edges.push_back(e);
		prio.push_back(prim->GetPriority());
	};
	// a closed mesh has no border in alpha and none at the axis
	unsigned int first, last;
	const bool closed = GetClosedMeshLines(1, first, last), axis = closed && (discLines[0][0]==0);
	auto snapped = [&](int n, const unsigned int pos[3]) {
		for (int m=0; m<3; ++m)
			if ((m!=n) && !(closed && (m==1)) && (((pos[m]==0) && !(axis && (m==0))) || (pos[m]+1==numLines[m])))
				return false;
		return m_Snap->IsConductorEdge(n, pos) || (m_SnapLineEdges.count(3*GetECIndex(pos)+n)>0);
	};

	unsigned int pos[3];
	for (pos[0]=0; pos[0]<numLines[0]; ++pos[0])
		for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
		{
			std::vector<CSPrimitives*> vSource = GetPrimitivesBoundBox(pos[0], pos[1], -1, CSProperties::EXCITATION), vPrims;
			if (vSource.empty())
				continue;
			vPrims = GetPrimitivesBoundBox(pos[0], pos[1], -1, solid);
			for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
				for (int n=0; n<3; ++n)
				{
					double coord[3];
					CSPrimitives* prim = NULL;
					if (snapped(n, pos) && GetYeeCoords(n, pos, coord, false) && CSX->GetPropertyByCoordPriority(coord, vSource, false, &prim))
						add(prim, n, pos, vPrims);
				}
		}
	for (CSProperties* prop : CSX->GetPropertyByType(CSProperties::EXCITATION))
		for (CSPrimitives* prim : prop->GetAllPrimitives())
		{
			CSPrimCurve* curv = prim->ToCurve();
			for (size_t i=1; curv && (i<curv->GetNumberOfPoints()); ++i)
			{
				double p1[3], p2[3];
				curv->GetPoint(i-1, p1, m_MeshType);
				curv->GetPoint(i, p2, m_MeshType);
				Grid_Path path = FindPath(p1, p2);
				for (size_t t=0; t<path.dir.size(); ++t)
				{
					for (int m=0; m<3; ++m)
						pos[m] = path.posPath[m].at(t);
					if (snapped(path.dir.at(t), pos))
						add(prim, path.dir.at(t), pos, GetPrimitivesBoundBox(pos[0], pos[1], pos[2], solid));
				}
			}
		}

	std::vector<int> metal = m_Snap->GetPriorities(edges);
	for (size_t i=0; i<edges.size(); ++i)
	{
		size_t key = 3*GetECIndex(edges[i].pos)+edges[i].n;
		auto line = m_SnapLineEdges.find(key);
		if (line!=m_SnapLineEdges.end())
			metal[i] = m_Snap->IsConductorEdge(edges[i].n, edges[i].pos) ? std::max(metal[i], line->second) : line->second;
		if (metal[i]>=prio[i])
			m_SourceTaken.insert(key);
	}
	if (!m_SourceTaken.empty() && (g_settings.GetVerboseLevel()>0))
		cout << " Seamless metal: takes " << m_SourceTaken.size() << " edges of a source next to it" << endl;
}

Operator_Ext_Excitation* Operator::GetExcitationExtension() const
{
	//search for excitation extension
	Operator_Ext_Excitation* Op_Ext_Exc=0;
	for (size_t n=0; n<m_Op_exts.size(); ++n)
	{
		Op_Ext_Exc = dynamic_cast<Operator_Ext_Excitation*>(m_Op_exts.at(n));
		if (Op_Ext_Exc)
			break;
	}
	return Op_Ext_Exc;
}

void Operator::AddExtension(Operator_Extension* op_ext)
{
	m_Op_exts.push_back(op_ext);
}

void Operator::DeleteExtension(Operator_Extension* op_ext)
{
	for (size_t n=0;n<m_Op_exts.size();++n)
	{
		if (m_Op_exts.at(n)==op_ext)
		{
			m_Op_exts.erase(m_Op_exts.begin()+n);
			delete op_ext; //the operator owns its extensions
			return;
		}
	}
}

double Operator::CalcNumericPhaseVelocity(unsigned int start[3], unsigned int stop[3], double propDir[3], float freq) const
{
	double average_mesh_disc[3];
	double c0 = C0/sqrt(GetBackgroundEpsR()*GetBackgroundMueR());

	//calculate average mesh deltas
	for (int n=0;n<3;++n)
	{
		average_mesh_disc[n] = fabs(GetDiscLine(n,start[n])-GetDiscLine(n,stop[n]))*GetGridDelta() / (fabs(stop[n]-start[n]));
	}

	// if propagation is in a Cartesian direction, return analytic solution
	for (int n=0;n<3;++n)
	{
		int nP = (n+1)%3;
		int nPP = (n+2)%3;
		if ((fabs(propDir[n])==1) && (propDir[nP]==0) && (propDir[nPP]==0))
		{
			double kx = asin(average_mesh_disc[n]/c0/dT*sin(2*PI*freq*dT/2))*2/average_mesh_disc[n];
			return 2*PI*freq/kx;
		}
	}

	// else, do an newton iterative estimation
	double k0=2*PI*freq/c0;
	double k=k0;
	double RHS = pow(sin(2*PI*freq*dT/2)/c0/dT,2);
	double fk=1,fdk=0;
	double old_phv=0;
	double phv=c0;
	double err_est = 1e-6;
	int it_count=0;
	while (fabs(old_phv-phv)>err_est)
	{
		++it_count;
		old_phv=phv;
		fk=0;
		fdk=0;
		for (int n=0;n<3;++n)
		{
			fk+= pow(sin(propDir[n]*k*average_mesh_disc[n]/2)/average_mesh_disc[n],2);
			fdk+= propDir[n]*sin(propDir[n]*k*average_mesh_disc[n]/2)*cos(propDir[n]*k*average_mesh_disc[n]/2)/average_mesh_disc[n];
		}
		fk -= RHS;
		k-=fk/fdk;

		// do not allow a speed greater than c0 due to a numerical inaccuracy
		if (k<k0)
			k=k0;

		phv=2*PI*freq/k;

		//abort if iteration count is getting to high!
		if (it_count>99)
		{
			cerr << "Operator::CalcNumericPhaseVelocity: Error, newton iteration estimation can't find a solution!!" << endl;
			break;
		}
	}

	if (g_settings.GetVerboseLevel()>1)
		cerr << "Operator::CalcNumericPhaseVelocity: Newton iteration estimated solution: " << phv/C0 << "*c0 in " <<  it_count << " iterations." << endl;

	return phv;
}
