/*
*	Copyright (C) 2010 Thorsten Liebig (Thorsten.Liebig@gmx.de)
*
*	This program is free software: you can redistribute it and/or modify
*	it under the terms of the GNU General Public License as published by
*	the Free Software Foundation, either version 3 of the License, or
*	(at your option) any later version.
*
*	This program is distributed in the hope that it will be useful,
*	but WITHOUT ANY WARRANTY{} without even the implied warranty of
*	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*	GNU General Public License for more details.
*
*	You should have received a copy of the GNU General Public License
*	along with this program.  If not, see <http://www.gnu.org/licenses/>.
*/

#include "operator_cylindermultigrid.h"
#include "engine_gpu.h"
#include "engine_subgrid.h"
#include "extensions/operator_ext_cylinder.h"
#include "tools/useful.h"
#include "CSUseful.h"
#include <cstring>
#include <stdexcept>

using std::cout;
using std::cerr;
using std::endl;

Operator_CylinderMultiGrid::Operator_CylinderMultiGrid(
	std::vector<double> Split_Radii,
	unsigned int level
) : Operator_Cylinder()
{
	m_Split_Radii = Split_Radii;
	m_Split_Rad = m_Split_Radii.back();
	m_Split_Radii.pop_back();
	m_MultiGridLevel = level;
}

Operator_CylinderMultiGrid::~Operator_CylinderMultiGrid()
{
	Delete();
}

Operator_CylinderMultiGrid* Operator_CylinderMultiGrid::New(
	std::vector<double> Split_Radii,
	unsigned int numThreads,
	unsigned int level
)
{
	if ((Split_Radii.size()==0) || (Split_Radii.size()>CYLIDINDERMULTIGRID_LIMIT))
	{
		cerr << "Operator_CylinderMultiGrid::New: Warning: Number of multigrids invalid! Split-Number: " << Split_Radii.size() << endl;
		return NULL;
	}
	Operator_CylinderMultiGrid* op = new Operator_CylinderMultiGrid(Split_Radii, level);
	op->SetNumThreads(numThreads);
	op->Init();

	return op;
}

void Operator_CylinderMultiGrid::SetEngineType(Engine_Types::EngineType type)
{
	Operator_Cylinder::SetEngineType(type);
	m_InnerOp->SetEngineType(type);
}

void Operator_CylinderMultiGrid::SetSeamlessMetal(bool val)
{
	Operator_Cylinder::SetSeamlessMetal(val);
	m_InnerOp->SetSeamlessMetal(val);
}

Engine* Operator_CylinderMultiGrid::CreateEngine()
{
	// the engine of this grid, of the chosen type, then the one of the sub-grid (created by its
	// operator, so the field processing finds it; on the GPU sharing the work stream of this
	// grid), coupled for their field layout
	Operator_Cylinder::CreateEngine();
	Engine* sub = NULL;
	try
	{
		if (m_EngineType==Engine::GPU)
			m_InnerOp->SetGPUBackend(NULL, static_cast<Engine_GPU*>(m_Engine)->GetBackend());
		sub = m_InnerOp->CreateEngine();
		m_Engine->SetSubGrid(sub, Engine_SubGridCoupling::New(m_Engine, sub, this));
	}
	catch (...)
	{
		if (m_Engine->GetSubGridEngine()!=sub)
			delete sub;
		delete m_Engine;
		m_Engine = NULL;
		throw;
	}
	return m_Engine;
}

double Operator_CylinderMultiGrid::GetNumberCells() const
{
	return (double)(numLines[0]-m_Split_Pos)*numLines[1]*numLines[2] + m_InnerOp->GetNumberCells();
}

void Operator_CylinderMultiGrid::SetupCSXGrid(CSRectGrid* grid)
{
	Operator_Cylinder::SetupCSXGrid(grid);

	// make this multigrid use the larger timestep by method 3, since no r==0 singularity can be part of this engine
	m_TimeStepVar = 3;

	if ((numLines[1]-CC_closedAlpha)%2 != 1)
		throw std::runtime_error("the multi grid needs an odd number of mesh lines in alpha, it has " + std::to_string(numLines[1]-CC_closedAlpha));

	m_Split_Pos = 0;
	for (unsigned int n=0; n<numLines[0]; ++n)
	{
		if (m_Split_Rad < discLines[0][n])
		{
			m_Split_Pos = n;
			if (g_settings.GetVerboseLevel()>0)
				cout << "Operator_CylinderMultiGrid::SetupCSXGrid: Found mesh split position @" << m_Split_Pos << endl;
			m_Split_Rad = discLines[0][n];
			break;
		}
	}
	if ((m_Split_Pos<4) || (m_Split_Pos>numLines[0]-4))
		throw std::runtime_error("the multi grid needs at least 4 mesh lines in r on both sides of its radius");
}

void Operator_CylinderMultiGrid::SetGeometryCSX(ContinuousStructure* geo)
{
	Operator_Cylinder::SetGeometryCSX(geo);

	// the inner grid is set up on the mesh of the user, cut to it for that time; discLines cannot restore
	// it, they have one more line if alpha is closed
	CSRectGrid* grid = geo->GetGrid();
	const CSRectGrid user_grid(*grid);

	grid->ClearLines(0);
	grid->ClearLines(1);
	for (unsigned int n=0; n<m_Split_Pos ; ++n)
		grid->AddDiscLine(0,discLines[0][n]);
	for (unsigned int n=0; n<numLines[1]; n+=2)
		grid->AddDiscLine(1,discLines[1][n]);

	try
	{
		m_InnerOp->SetGeometryCSX(CSX);
	}
	catch (...)
	{
		*grid = user_grid;
		throw;
	}
	*grid = user_grid;
}

void Operator_CylinderMultiGrid::Init()
{
	Operator_Cylinder::Init();

	if (m_Split_Radii.empty())
		m_InnerOp = Operator_Cylinder::New(m_numThreads);
	else
		m_InnerOp = Operator_CylinderMultiGrid::New(m_Split_Radii,m_numThreads, m_MultiGridLevel+1);
	if (m_EngineType!=Engine::UNKNOWN)   // on a new operator SetEngineType() hands it on
		m_InnerOp->SetEngineType(m_EngineType);

	m_Interpol = MultiGridInterpolation();
}

bool Operator_CylinderMultiGrid::GetYeeCoords(int ny, unsigned int pos[3], double* coords, bool dualMesh) const
{
	bool ret = Operator_Cylinder::GetYeeCoords(ny,pos,coords,dualMesh);

	if (pos[0]<(m_Split_Pos-1))
		ret = false;

	return ret;
}

void Operator_CylinderMultiGrid::CalcStartStopLines(unsigned int &numThreads, std::vector<unsigned int> &start, std::vector<unsigned int> &stop) const
{
	std::vector<unsigned int> jpt = AssignJobs2Threads(
		numLines[0]- m_Split_Pos + 1, numThreads, true
	);

	numThreads = jpt.size();

	start.resize(numThreads);
	stop.resize(numThreads);

	start.at(0)= m_Split_Pos-1;
	stop.at(0)= jpt.at(0)-1  + m_Split_Pos-1;

	for (unsigned int n=1; n<numThreads; n++)
	{
		start.at(n) = stop.at(n-1)+1;
		stop.at(n) = start.at(n) + jpt.at(n) - 1;
	}
}


void Operator_CylinderMultiGrid::FillMissingDataStorage()
{
	unsigned int pos[3];
	double EffMat[4];
	if (m_ECTable)
	{
		// the material table: the nodes of the sub-grid's region get the material the dumps read, their
		// circuit values stay 0 (m_ECZeroLines), but for the values an extension set there
		if (!m_ECKeep)
			return;
		m_ECZeroLines = m_Split_Pos-1;
		for (pos[0]=0; pos[0]<m_Split_Pos-1; ++pos[0])
			for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
			{
				std::vector<CSPrimitives*> vPrims = this->GetPrimitivesBoundBox(
					pos[0], pos[1], -1, CSProperties::MATERIAL
				);
				for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
				{
					EC_Table::Entry mat;
					std::memset(&mat, 0, sizeof(mat));
					for (int ny=0; ny<3; ++ny)
						Calc_EffMatPos(ny, pos, mat.v+4*ny, vPrims);
					uint32_t& index = m_ECIndex(pos[0], pos[1], pos[2]);
					EC_Table::Entry e = (*m_ECTable)[index];
					if (e.abs_mask==0)
						e = mat;
					else
					{
						for (int s=0; s<12; ++s)
							if (!(e.abs_mask & (1u<<s)))
								e.v[s] = mat.v[s];
						if (e.keep_mask)
							e.base = m_ECTable->Intern(mat);
					}
					index = m_ECTable->Intern(e);
				}
			}
		if (m_ECTable->Size()>m_ECTableLimit)
		{
			ECTableToDense();
			if (m_ECCoeffs==NULL)   // as BuildOperator(): the coefficients have them already, the dumps need the material only
				FreeEC();
		}
		return;
	}
	for (int ny=0; ny<3; ++ny)
	{
		for (pos[0]=0; pos[0]<m_Split_Pos-1; ++pos[0])
		{
			for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
			{
				std::vector<CSPrimitives*> vPrims = this->GetPrimitivesBoundBox(
					pos[0], pos[1], -1, CSProperties::MATERIAL
				);

				for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
				{
					Calc_EffMatPos(ny,pos,EffMat,vPrims);
					StoreMaterial(ny, pos, EffMat);
				}
			}
		}
	}
}

bool Operator_CylinderMultiGrid::GetCellCenterMaterialAvgCoord(const int pos[3], double coord[3]) const
{
	if (Operator_Cylinder::GetCellCenterMaterialAvgCoord(pos, coord)==false)
		return false;

	if (pos[0]>=((int)m_Split_Pos))
		return true;

	int pos_a = MapAlphaIndex2Range(pos[1])/2;
	if ((pos_a<0) || (pos_a>=(int)m_InnerOp->numLines[1]))
		return false;
	coord[1] = m_InnerOp->GetDiscLine(1,pos_a,true);
	return true;
}

// the smallest timestep of all grids: they have to run with the same one
double Operator_CylinderMultiGrid::CalcMaxTimestep(double& forced_dT)
{
	const double inner_dT = m_InnerOp->CalcMaxTimestep(forced_dT);
	const double outer_dT = Operator_Cylinder::CalcMaxTimestep(forced_dT);
	if (outer_dT<forced_dT)
	{
		cerr << "Operator_CylinderMultiGrid::CalcMaxTimestep: Warning, forced timestep: " << forced_dT
		     << "s is larger than calculated timestep: " << outer_dT << "s! Resetting..." << endl;
		forced_dT = outer_dT;
	}
	return std::min(inner_dT, outer_dT);
}

// every grid once, with the final timestep
void Operator_CylinderMultiGrid::BuildOperator()
{
	//calc inner child first
	m_InnerOp->SetTimestep(dT);
	m_InnerOp->BuildOperator();
	Operator_Cylinder::BuildOperator();

	SetupInterpolation();

	//the data storage will only be filled up to m_Split_Pos-1, fill the remaining area here...
	FillMissingDataStorage();
}

void Operator_CylinderMultiGrid::DumpPEC2File( std::string filename, unsigned int *range)
{
	if (range!=NULL)
		return Operator_Cylinder::DumpPEC2File(filename, range);

	range = new unsigned int[6];
	for (int n=0;n<3;++n)
	{
		range[2*n] = 0;
		range[2*n+1] = numLines[n]-1;
	}
	range[0] = m_Split_Pos-1;
	Operator_Cylinder::DumpPEC2File(filename + "_S" + ConvertInt(m_MultiGridLevel), range);
	delete[] range;
	range=NULL;

	if (dynamic_cast<Operator_CylinderMultiGrid*>(m_InnerOp))
		m_InnerOp->DumpPEC2File(filename);
	else // base cylindrical grid
		m_InnerOp->DumpPEC2File(filename + "_S" + ConvertInt(m_MultiGridLevel+1));
}

void Operator_CylinderMultiGrid::SetupInterpolation()
{
	// n==0 --> interpolation in r&z-direction
	// n==1 --> interpolation in a-direction
	m_Interpol = MultiGridInterpolation();
	m_Interpol.split_pos = m_Split_Pos;
	for (int n=0;n<2;++n)
	{
		m_Interpol.pos_v_2p[n].assign(numLines[1], 0);
		m_Interpol.pos_v_2pp[n].assign(numLines[1], 0);
		m_Interpol.pos_i_2p[n].assign(numLines[1], 0);
		m_Interpol.pos_i_2pp[n].assign(numLines[1], 0);
		m_Interpol.w_v_2p[n].assign(numLines[1], 0);
		m_Interpol.w_v_2pp[n].assign(numLines[1], 0);
		m_Interpol.w_i_2p[n].assign(numLines[1], 0);
		m_Interpol.w_i_2pp[n].assign(numLines[1], 0);
	}

	bool isOdd, isEven;
	for (unsigned int a_n=0; a_n<numLines[1]; ++a_n)
	{
		isOdd = (a_n%2);
		isEven = !isOdd;

		/* current interpolation position for r,z direction
		  this       sub_grid 2p   sub_grid 2pp
		  0     <--		0			(-1) 0
		  1		<--		0			1
		  2		<--		1			0
		  3		<--		1			2
		  4		<--		2			1
		  5		<--		2			3
		  ...
		  */
		m_Interpol.pos_i_2p[0][a_n] = a_n/2;
		m_Interpol.pos_i_2pp[0][a_n] = a_n/2 + isOdd - isEven;
		if ((a_n==0) && CC_closedAlpha)
			m_Interpol.pos_i_2pp[0][a_n] = m_InnerOp->numLines[1]-3;
		else if ((a_n==0) && !CC_closedAlpha)
			m_Interpol.pos_i_2pp[0][a_n] = 0;

		//setup some special treatments for not closed alpha mesh
		if ((a_n==numLines[1]-2) && !CC_closedAlpha)
			m_Interpol.pos_i_2pp[0][a_n] = a_n/2 - 1;
		if ((a_n==numLines[1]-1) && !CC_closedAlpha)
			m_Interpol.pos_i_2p[0][a_n] = m_Interpol.pos_i_2pp[0][a_n] = a_n/2;

		double dl_p=m_InnerOp->GetDiscLine(1,m_Interpol.pos_i_2p[0][a_n],true);
		double dl_pp=m_InnerOp->GetDiscLine(1,m_Interpol.pos_i_2pp[0][a_n],true);
		if ((a_n==0) && CC_closedAlpha)
			dl_pp -= 2*PI;

		if (m_Interpol.pos_i_2p[0][a_n]==m_Interpol.pos_i_2pp[0][a_n])
			m_Interpol.w_i_2p[0][a_n] = 1.0;
		else
		{
			m_Interpol.w_i_2p[0][a_n] = (dl_pp-GetDiscLine(1,a_n,true)) / (dl_pp-dl_p);
			m_Interpol.w_i_2pp[0][a_n] = (GetDiscLine(1,a_n,true)-dl_p) / (dl_pp-dl_p);
		}

		/* voltage interpolation position for r,z direction
		  this       sub_grid 2p   sub_grid 2pp
		  0     <--		0			0
		  1		<--		0			1
		  2		<--		1			1
		  3		<--		1			2
		  4		<--		2			2
		  5		<--		2			3
		  ...
		  */
		m_Interpol.pos_v_2p[0][a_n] = a_n/2;
		m_Interpol.pos_v_2pp[0][a_n] = a_n/2 + isOdd;

		dl_p=m_InnerOp->GetDiscLine(1,m_Interpol.pos_v_2p[0][a_n],false);
		dl_pp=m_InnerOp->GetDiscLine(1,m_Interpol.pos_v_2pp[0][a_n],false);

		if (m_Interpol.pos_v_2p[0][a_n]==m_Interpol.pos_v_2pp[0][a_n])
			m_Interpol.w_v_2p[0][a_n] = 1.0;
		else
		{
			m_Interpol.w_v_2p[0][a_n] = (dl_pp-GetDiscLine(1,a_n,false)) / (dl_pp-dl_p);
			m_Interpol.w_v_2pp[0][a_n] = (GetDiscLine(1,a_n,false)-dl_p) / (dl_pp-dl_p);
		}

		/* current interpolation position for the alpha direction
		  this       sub_grid 2p   sub_grid 2pp
		  0     <--		0			0
		  1		<--		0			1
		  2		<--		1			1
		  3		<--		1			2
		  4		<--		2			2
		  5		<--		2			3
		  ...
		  */
		m_Interpol.pos_i_2p[1][a_n] = a_n/2;
		m_Interpol.pos_i_2pp[1][a_n] = a_n/2 + isOdd;

		//setup some special treatments for not closed alpha mesh
		if ((a_n==1) && !CC_closedAlpha)
			m_Interpol.pos_i_2p[1][a_n] = 2;
		if ((a_n==numLines[1]-2) && !CC_closedAlpha)
			m_Interpol.pos_i_2pp[1][a_n] = a_n/2 - 1;

		if (m_Interpol.pos_i_2p[1][a_n]==m_Interpol.pos_i_2pp[1][a_n])
			m_Interpol.w_i_2p[1][a_n] = GetDiscDelta(1,a_n,true)/m_InnerOp->GetDiscDelta(1,m_Interpol.pos_i_2p[1][a_n],true);
		else
		{
			m_Interpol.w_i_2p[1][a_n] = (m_InnerOp->GetDiscLine(1,m_Interpol.pos_i_2pp[1][a_n],false)-GetDiscLine(1,a_n,false)) /
					(m_InnerOp->GetDiscLine(1,m_Interpol.pos_i_2pp[1][a_n],false)-m_InnerOp->GetDiscLine(1,m_Interpol.pos_i_2p[1][a_n],false));
			m_Interpol.w_i_2p[1][a_n] *= GetDiscDelta(1,a_n,true)/m_InnerOp->GetDiscDelta(1,m_Interpol.pos_i_2p[1][a_n],true);

			m_Interpol.w_i_2pp[1][a_n] = (GetDiscLine(1,a_n,false)-m_InnerOp->GetDiscLine(1,m_Interpol.pos_i_2p[1][a_n],false)) /
					(m_InnerOp->GetDiscLine(1,m_Interpol.pos_i_2pp[1][a_n],false)-m_InnerOp->GetDiscLine(1,m_Interpol.pos_i_2p[1][a_n],false));
			m_Interpol.w_i_2pp[1][a_n] *= GetDiscDelta(1,a_n,true)/m_InnerOp->GetDiscDelta(1,m_Interpol.pos_i_2pp[1][a_n],true);
		}

		/* voltage interpolation position for the alpha direction
		  this       sub_grid 2p   sub_grid 2pp
		  0     <--		0			(-1) 0
		  1		<--		0			1
		  2		<--		1			0
		  3		<--		1			2
		  4		<--		2			1
		  5		<--		2			3
		  ...
		  */
		m_Interpol.pos_v_2p[1][a_n] = a_n/2;
		m_Interpol.pos_v_2pp[1][a_n] = a_n/2 + isOdd - isEven;

		if ((a_n==0) && CC_closedAlpha)
			m_Interpol.pos_v_2pp[1][a_n] = m_InnerOp->numLines[1]-3;
		else if ((a_n==0) && !CC_closedAlpha)
			m_Interpol.pos_v_2pp[1][a_n] = 1;

		//setup some special treatments for not closed alpha mesh
		if ((a_n==numLines[1]-2) && !CC_closedAlpha)
			m_Interpol.pos_v_2pp[1][a_n] = a_n/2 - 1;
		if ((a_n==numLines[1]-1) && !CC_closedAlpha)
		{
			m_Interpol.pos_v_2p[1][a_n] = 0;
			m_Interpol.pos_v_2pp[1][a_n] = 0;
		}

		dl_p=m_InnerOp->GetDiscLine(1,m_Interpol.pos_v_2p[1][a_n],true);
		dl_pp=m_InnerOp->GetDiscLine(1,m_Interpol.pos_v_2pp[1][a_n],true);
		if ((a_n==0) && CC_closedAlpha)
			dl_pp -= 2*PI;

		if (m_Interpol.pos_v_2p[1][a_n]==m_Interpol.pos_v_2pp[1][a_n])
			m_Interpol.w_v_2p[1][a_n] = m_Interpol.w_v_2pp[1][a_n] = 0;
		else
		{
			m_Interpol.w_v_2p[1][a_n] = (dl_pp-GetDiscLine(1,a_n,true)) / (dl_pp-dl_p);
			m_Interpol.w_v_2p[1][a_n] *= GetDiscDelta(1,a_n,false)/m_InnerOp->GetDiscDelta(1,m_Interpol.pos_v_2p[1][a_n],false);

			m_Interpol.w_v_2pp[1][a_n] = (GetDiscLine(1,a_n,true)-dl_p) / (dl_pp-dl_p);
			m_Interpol.w_v_2pp[1][a_n] *= GetDiscDelta(1,a_n,false)/m_InnerOp->GetDiscDelta(1,m_Interpol.pos_v_2pp[1][a_n],false);
		}
	}
}

void Operator_CylinderMultiGrid::SetExcitationSignal(Excitation* exc)
{
	m_InnerOp->SetExcitationSignal(exc);
	Operator_Cylinder::SetExcitationSignal(exc);
}

void Operator_CylinderMultiGrid::Delete()
{
	delete m_InnerOp;
	m_InnerOp=0;

	m_Interpol = MultiGridInterpolation();
}

void Operator_CylinderMultiGrid::Reset()
{
	Delete();
	Operator_Cylinder::Reset();
}

void Operator_CylinderMultiGrid::SetBoundaryCondition(int* BCs)
{
	Operator_Cylinder::SetBoundaryCondition(BCs);
	int oldBC = BCs[1];
	BCs[1] = 0; //always PEC in +r-direction
	m_InnerOp->SetBoundaryCondition(BCs);
	BCs[1] = oldBC;
}

void Operator_CylinderMultiGrid::SetBCSize(int dir, int size)
{
	Operator_Cylinder::SetBCSize(dir, size);
	// the sub-grid ends inside of this one in +r-direction
	m_InnerOp->SetBCSize(dir, (dir==1) ? 0 : size);
}

void Operator_CylinderMultiGrid::AddExtension(Operator_Extension* op_ext)
{
	//check whether extension is save to use in multi-grid
	if (op_ext->IsCylindricalMultiGridSave(false)==false)
	{
		cerr << "Operator_CylinderMultiGrid::AddExtension: Warning: Operator extension \"" << op_ext->GetExtensionName() << "\" is not compatible with cylindrical multi-grids!! skipping...!" << endl;
		delete op_ext;
		return;
	}

	Operator_Cylinder::AddExtension(op_ext);

	// cylinder extension does not need to be cloned, it will be created by each operator of its own...
	if (dynamic_cast<Operator_Ext_Cylinder*>(op_ext))
		return;

	//check whether extension is save to use in child multi-grid
	if (op_ext->IsCylindricalMultiGridSave(true))
	{
		Operator_Extension* child_Ext = op_ext->Clone(m_InnerOp);
		if (child_Ext==NULL)
		{
			cerr << "Operator_CylinderMultiGrid::AddExtension: Warning, extension: " << op_ext->GetExtensionName() << " can not be cloned for the child operator. Skipping Extension... " << endl;
			return;
		}
		//give the copy to child
		m_InnerOp->AddExtension(child_Ext);
	}
}

void Operator_CylinderMultiGrid::ShowStat() const
{
	m_InnerOp->ShowStat();
	m_InnerOp->ShowExtStat();
	Operator_Cylinder::ShowStat();
}
