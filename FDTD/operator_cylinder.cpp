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

#include "engine.h"
#include "Common/processfields.h"
#include "operator_cylinder.h"
#include "extensions/operator_extension.h"
#include "extensions/operator_ext_cylinder.h"
#include "tools/useful.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

using std::cout;
using std::cerr;
using std::endl;

Operator_Cylinder* Operator_Cylinder::New(unsigned int numThreads)
{
	Operator_Cylinder* op = new Operator_Cylinder();
	op->SetNumThreads(numThreads);
	op->Init();
	return op;
}

Operator_Cylinder::Operator_Cylinder() : Operator()
{
	m_MeshType = CYLINDRICAL;
	m_Cyl_Ext = NULL;
}

Operator_Cylinder::~Operator_Cylinder()
{
}

void Operator_Cylinder::Init()
{
	CC_closedAlpha = false;
	CC_R0_included = false;
	Operator::Init();
}

double Operator_Cylinder::GetRawDiscDelta(int ny, const int pos) const
{
	if (CC_closedAlpha && ny==1 && pos==-1)
		return (discLines[1][numLines[1]-2] - discLines[1][numLines[1]-3]);
	if (CC_closedAlpha && ny==1 && (pos==(int)numLines[ny]-1))
		return (discLines[1][2] - discLines[1][1]);

	return Operator::GetRawDiscDelta(ny,pos);
}

// The first dual cell of a closed alpha mesh is half of the last and half of the first cell
double Operator_Cylinder::GetDiscDelta(int n, unsigned int pos, bool dualMesh) const
{
	if (CC_closedAlpha && dualMesh && (n==1) && (pos==0))
		return 0.5*(GetRawDiscDelta(1,-1) + GetRawDiscDelta(1,0));
	return Operator::GetDiscDelta(n,pos,dualMesh);
}

void Operator_Cylinder::WrapAlpha(const double coords[3], double wrapped[3]) const
{
	wrapped[0] = coords[0];
	wrapped[1] = coords[1];
	wrapped[2] = coords[2];
	if (CC_closedAlpha && (coords[1]>GetDiscLine(1,0,false)+2*PI))
		wrapped[1] -= 2*PI;
	if (CC_closedAlpha && (coords[1]<GetDiscLine(1,0,false)))
		wrapped[1] += 2*PI;
}

double Operator_Cylinder::GetMaterial(int ny, const double* coords, int MatType, const std::vector<CSPrimitives*>& vPrims, bool markAsUsed) const
{
	double l_coords[3];
	WrapAlpha(coords, l_coords);
	return Operator::GetMaterial(ny,l_coords,MatType,vPrims,markAsUsed);
}

void Operator_Cylinder::GetMaterials(int ny, const double* coords, int type1, int type2, double& val1, double& val2, const std::vector<CSPrimitives*>& vPrims, bool markAsUsed) const
{
	double l_coords[3];
	WrapAlpha(coords, l_coords);
	Operator::GetMaterials(ny,l_coords,type1,type2,val1,val2,vPrims,markAsUsed);
}

int Operator_Cylinder::CalcECOperator( DebugFlags debugFlags )
{
	// debugs only work with the native vector dumps
	bool natDump = g_settings.NativeFieldDumps();
	g_settings.SetNativeFieldDumps(true);
	int rc = Operator::CalcECOperator(debugFlags);
	// reset original settings
	g_settings.SetNativeFieldDumps(natDump);
	return rc;
}

double Operator_Cylinder::CalcTimestep()
{
	if (discLines[0][0]==0.0)
		// use conservative timestep for a mesh including the r==0 singularity
		m_TimeStepVar = 1;

	return Operator::CalcTimestep();
}

inline unsigned int Operator_Cylinder::GetNumberOfLines(int ny, bool full) const
{
	if (full)
		return Operator::GetNumberOfLines(ny, full);

	//this is necessary for a correct field processing... cylindrical engine has to reset this by adding +1
	if (CC_closedAlpha && ny==1)
		return Operator::GetNumberOfLines(ny, true)-2;

	return Operator::GetNumberOfLines(ny, full);
}

bool Operator_Cylinder::GetClosedMeshLines(int ny, unsigned int &first, unsigned int &last) const
{
	if (!CC_closedAlpha || (ny!=1))
		return false;
	first = 0;
	last = GetNumberOfLines(1);
	return true;
}

std::string Operator_Cylinder::GetDirName(int ny) const
{
	if (ny==0) return "rho";
	if (ny==1) return "alpha";
	if (ny==2) return "z";
	return "";
}

bool Operator_Cylinder::GetYeeCoords(int ny, unsigned int pos[3], double* coords, bool dualMesh) const
{
	bool ret = Operator::GetYeeCoords(ny,pos,coords,dualMesh);

	if (CC_closedAlpha && (coords[1]>=GetDiscLine(1,0,false)+2*PI))
		coords[1]-=2*PI;
	if (CC_closedAlpha && (coords[1]<GetDiscLine(1,0,false)))
		coords[1]+=2*PI;

	return ret;
}

double Operator_Cylinder::GetNodeWidth(int ny, const unsigned int pos[3], bool dualMesh) const
{
	if ((ny<0) || (ny>2)) return 0.0;
	if (pos[ny]>=numLines[ny]) return 0.0;
	double width = Operator::GetEdgeLength(ny,pos,!dualMesh);
	if (ny==1)
		width *= GetDiscLine(0,pos[0],dualMesh);
	return width;
}

double Operator_Cylinder::GetNodeWidth(int ny, const int pos[3], bool dualMesh) const
{
	if ( (pos[0]<0) || (pos[1]<0 && CC_closedAlpha==false) || (pos[2]<0) )
		return 0.0;

	unsigned int uiPos[]={(unsigned int)pos[0],(unsigned int)pos[1],(unsigned int)pos[2]};
	if (pos[1]<0 && CC_closedAlpha==true)
		uiPos[1]+=numLines[1]-2;

	return GetNodeWidth(ny, uiPos, dualMesh);
}

double Operator_Cylinder::GetNodeArea(int ny, const unsigned int pos[3], bool dualMesh) const
{
	if (pos[ny]>=numLines[ny]) return 0.0;
	if (pos[0]>=numLines[0]) return 0.0;
	if (ny==2)
	{
		double da = Operator::GetEdgeLength(1,pos,!dualMesh)/gridDelta;
		double r1,r2;

		if (dualMesh)
		{
			r1 = GetDiscLine(0,pos[0],false)*gridDelta;
			r2 = r1 + GetEdgeLength(0,pos,false);
		}
		else
		{
			r2 = GetDiscLine(0,pos[0],!dualMesh)*gridDelta;
			r1 = r2 - GetEdgeLength(0,pos,true);
		}

		if (r1<=0)
			return da/2 * pow(r2,2);
		else
			return da/2* (pow(r2,2) - pow(r1,2));
	}

	return Operator::GetNodeArea(ny,pos,dualMesh);
}

double Operator_Cylinder::GetNodeArea(int ny, const int pos[3], bool dualMesh) const
{
	if ( (pos[0]<0) || (pos[1]<0 && CC_closedAlpha==false) || (pos[2]<0) )
		return 0.0;

	unsigned int uiPos[]={(unsigned int)pos[0],(unsigned int)pos[1],(unsigned int)pos[2]};
	if (pos[1]<0 && CC_closedAlpha==true)
		uiPos[1]+=numLines[1]-2;

	return GetNodeArea(ny, uiPos, dualMesh);
}

double Operator_Cylinder::GetEdgeLength(int ny, const unsigned int pos[3], bool dualMesh) const
{
	double length = Operator::GetEdgeLength(ny,pos,dualMesh);
	if (ny!=1)
		return length;
	return length * GetDiscLine(0,pos[0],dualMesh);
}

double Operator_Cylinder::GetMinMeshStep() const
{
	double step = 0, r_min = 0, da = 0;
	for (int n=0;n<3;++n)
		for (unsigned int i=0;i+1<numLines[n];++i)
		{
			double d = discLines[n][i+1]-discLines[n][i];
			if (d<=0)
				continue;
			if (n==1)
			{
				if (da==0 || d<da)
					da = d;
			}
			else if (step==0 || d<step)
				step = d;
		}
	for (unsigned int i=0;i<numLines[0];++i)
		if (discLines[0][i]>0)
		{
			r_min = discLines[0][i];
			break;
		}
	if (r_min*da>0 && (step==0 || r_min*da<step))
		step = r_min*da;
	return step;
}

double Operator_Cylinder::GetCellVolume(const unsigned int pos[3], bool dualMesh) const
{
	// the z-face of a cell is the area of an edge of the other mesh
	return GetEdgeArea(2,pos,!dualMesh)*GetEdgeLength(2,pos,dualMesh);
}

double Operator_Cylinder::GetEdgeArea(int ny, const unsigned int pos[3], bool dualMesh) const
{
	if (ny!=0)
		return GetNodeArea(ny,pos,dualMesh);

	return GetEdgeLength(1,pos,!dualMesh) * GetEdgeLength(2,pos,!dualMesh);
}

void Operator_Cylinder::GetECGeometry(int n, bool dual, const unsigned int pos[3], double& area, double& delta) const
{
	// GetEdgeLength() and GetEdgeArea() of this class from the tables of the mesh (GetDiscLine() reads them too),
	// in the same order of operations, without the calls through GetNodeArea() and GetNodeWidth()
	const std::vector<double>* length = m_EdgeLengthTable[dual];      // Operator::GetEdgeLength()
	const std::vector<double>* other  = m_EdgeLengthTable[!dual];
	delta = length[n][pos[n]];
	if (n==1)
		delta *= m_LineTable[dual][0][pos[0]];
	if (n==0)        // GetEdgeLength(1,pos,!dual) * GetEdgeLength(2,pos,!dual)
		area = other[1][pos[1]] * m_LineTable[!dual][0][pos[0]] * other[2][pos[2]];
	else if (n==1)   // Operator::GetNodeArea(1): GetNodeWidth(2) * GetNodeWidth(0)
		area = other[2][pos[2]] * other[0][pos[0]];
	else             // GetNodeArea(2): the ring segment
	{
		const double da = other[1][pos[1]]/gridDelta;
		double r1, r2;
		if (dual)
		{
			r1 = m_LineTable[0][0][pos[0]]*gridDelta;
			r2 = r1 + m_EdgeLengthTable[0][0][pos[0]];
		}
		else
		{
			r2 = m_LineTable[1][0][pos[0]]*gridDelta;
			r1 = r2 - m_EdgeLengthTable[1][0][pos[0]];
		}
		if (r1<=0)
			area = da/2 * pow(r2,2);
		else
			area = da/2* (pow(r2,2) - pow(r1,2));
	}
}

double Operator_Cylinder::FitToAlphaRange(double a_coord, bool fullMesh) const
{
	double min = GetDiscLine(1,0);
	double max = GetDiscLine(1,GetNumberOfLines(1, fullMesh)-1);
	if ((a_coord>=min) && (a_coord<=max))
		return a_coord;
	while (a_coord<min)
	{
		a_coord+=2*PI;
		if (a_coord>max)
			return a_coord-2*PI;
		if (a_coord>min)
			return a_coord;
	}
	while (a_coord>max)
	{
		a_coord-=2*PI;
		if (a_coord<min)
			return a_coord+2*PI;
		if (a_coord<max)
			return a_coord;
	}
	// this cannot happen
	return a_coord;
}

int Operator_Cylinder::MapAlphaIndex2Range(int pos) const
{
	if (!CC_closedAlpha)
		return pos;
	if (pos<0)
		return (int)numLines[1]+pos-2;
	else if (pos>=(int)numLines[1]-2)
		return pos-(int)numLines[1]+2;
	else
		return pos;
}

bool Operator_Cylinder::GetCellCenterMaterialAvgCoord(const int pos[3], double coord[3]) const
{
	if (!CC_closedAlpha || ((pos[1]>=0) && (pos[1]<(int)numLines[1]-2)))
	{
		return Operator::GetCellCenterMaterialAvgCoord(pos, coord);
	}
	if ((pos[0]<0) || (pos[2]<0))
		return false;
	int l_pos[3] = {pos[0], 0, pos[2]};
	l_pos[1] = MapAlphaIndex2Range(pos[1]);
	return Operator::GetCellCenterMaterialAvgCoord(l_pos, coord);
}

unsigned int Operator_Cylinder::SnapToMeshLine(int ny, double coord, bool &inside, bool dualMesh, bool fullMesh) const
{
	if (ny!=1)
		return Operator::SnapToMeshLine(ny, coord, inside, dualMesh, fullMesh);
	if (!CC_closedAlpha)
		return Operator::SnapToMeshLine(ny, FitToAlphaRange(coord), inside, dualMesh, fullMesh);
	// every angle is inside, also in the cell between the last line and the first one
	coord -= 2*PI*floor((coord-discLines[1][0])/(2*PI));
	const unsigned int line = Operator::SnapToMeshLine(ny, coord, inside, dualMesh, true);
	return fullMesh ? line : line % (numLines[1]-2);
}

bool Operator_Cylinder::SnapClosedRange(int ny, double start, double stop, unsigned int &uiStart, unsigned int &uiStop) const
{
	if (!CC_closedAlpha || (ny!=1))
		return false;
	const unsigned int turn = numLines[1]-2;
	const double size = fabs(stop-start);
	bool inside;
	uiStart = SnapToMeshLine(1, std::min(start, stop), inside);
	uiStop = SnapToMeshLine(1, std::max(start, stop), inside);
	if (size>2*PI-1e-6)
		uiStop = uiStart+turn;
	else if ((uiStop<uiStart) || ((uiStop==uiStart) && (size>PI)))   // across the first line
		uiStop += turn;
	return true;
}

int Operator_Cylinder::SnapBox2Mesh(const double* start, const double* stop, unsigned int* uiStart, unsigned int* uiStop, bool dualMesh, bool fullMesh, int SnapMethod, bool* bStartIn, bool* bStopIn) const
{
	double a_min = GetDiscLine(1,0);
	double a_max = GetDiscLine(1,GetNumberOfLines(1,fullMesh)-1);

	if (CC_closedAlpha && !fullMesh && (start[1]==stop[1]))
	{
		// no size in alpha: it has a line, also past the last one
		const double l_start[3] = {start[0], a_min, start[2]};
		const double l_stop[3]  = {stop[0] , a_min, stop[2] };
		const int dim = Operator::SnapBox2Mesh(l_start, l_stop, uiStart, uiStop, dualMesh, fullMesh, SnapMethod, bStartIn, bStopIn);
		bool inside;
		uiStart[1] = uiStop[1] = SnapToMeshLine(1, start[1], inside, dualMesh);
		return dim;
	}

	double a_size = stop[1] - start[1];
	double a_center = FitToAlphaRange(0.5*(stop[1]+start[1]));
	double a_start = a_center-a_size/2;
	double a_stop = a_start + a_size;
	if (CC_closedAlpha)
	{
		const double tol = 1e-6;
		if (fabs(a_size)>2*PI-tol) // all around, wherever the box starts
		{
			a_start = a_min;
			a_stop = a_min + 2*PI;
		}
		else if ((std::min(a_start,a_stop)<a_min-tol) || (std::max(a_start,a_stop)>a_max+tol))
			cerr << "Operator_Cylinder::SnapBox2Mesh: Warning: the box from alpha = " << start[1] << " to " << stop[1]
				 << " is cut off at the first alpha line (" << a_min << ") of the closed mesh" << endl;
	}
	if (a_stop>a_max)
		a_stop=a_max;
	if (a_stop<a_min)
		a_stop=a_min;
	if (a_start>a_max)
		a_start=a_max;
	if (a_start<a_min)
		a_start=a_min;

	double l_start[3] = {start[0], a_start, start[2]};
	double l_stop[3]  = {stop[0] , a_stop , stop[2] };
	return Operator::SnapBox2Mesh(l_start, l_stop, uiStart, uiStop, dualMesh, fullMesh, SnapMethod, bStartIn, bStopIn);
}

int Operator_Cylinder::SnapLumpedBox(const double* start, const double* stop, int ny, unsigned int* uiStart, unsigned int* uiStop) const
{
	const double a_min = discLines[1][0], a_max = discLines[1][numLines[1]-1];
	double l_start[3] = {start[0], a_min, start[2]};
	double l_stop[3]  = {stop[0] , a_min, stop[2] };
	if (CC_closedAlpha)
	{
		const int dim = Operator::SnapLumpedBox(l_start, l_stop, ny, uiStart, uiStop);
		if (dim<0)
			return dim;
		const double size = fabs(stop[1]-start[1]);
		const double tol = ((ny!=1) && (size<2*PI-1e-6)) ? 1e-6*size : 0;   // see Operator::SnapLumpedBox()
		SnapClosedRange(1, std::min(start[1],stop[1])+tol, std::max(start[1],stop[1])-tol, uiStart[1], uiStop[1]);
		return dim + (uiStop[1]>uiStart[1]);
	}

	const double tol = 1e-6;
	double a_start = std::min(start[1], stop[1]);
	double a_stop = std::max(start[1], stop[1]);
	if ((a_stop<a_min-tol) || (a_start>a_max+tol))
	{
		// by full turns to where the mesh is
		const double turns = 2*PI*ceil((a_start-a_max-tol)/(2*PI));
		a_start -= turns;
		a_stop -= turns;
	}
	if ((a_stop>=a_min-tol) && (a_start<=a_max+tol))
	{
		// SnapToMeshLine() could move an end outside the wedge by a full turn
		a_start = std::min(std::max(a_start, a_min), a_max);
		a_stop = std::max(std::min(a_stop, a_max), a_min);
	}
	l_start[1] = a_start;
	l_stop[1] = a_stop;
	return Operator::SnapLumpedBox(l_start, l_stop, ny, uiStart, uiStop);
}

bool Operator_Cylinder::CalcPEC()
{
	m_AxisPEC.assign(numLines[2], 0);
	return Operator::CalcPEC();
}

void Operator_Cylinder::SetPEC(int n, const unsigned int pos[3])
{
	Operator::SetPEC(n, pos);
	if ((n==2) && (pos[0]==0))
	{
		m_AxisPEC[pos[2]] = 1;
		if (m_Cyl_Ext)
			m_Cyl_Ext->SetAxisPEC(pos[2]);
	}
}

Grid_Path Operator_Cylinder::FindPath(double start[], double stop[])
{
	double A[3], D[3];
	TransformCoordSystem(start, A, m_MeshType, CARTESIAN);
	TransformCoordSystem(stop, D, m_MeshType, CARTESIAN);
	for (int n=0; n<3; ++n)
		D[n] -= A[n];

	unsigned int first, last;
	const bool closed = GetClosedMeshLines(1, first, last);
	const unsigned int num[3] = {numLines[0], closed ? last : numLines[1], numLines[2]};
	const double a0 = discLines[1][0];

	// A point belongs to the node nearest in r, alpha and z. The limits between two nodes, a little off the middle: a
	// line may lie on one, and stays with the lower node there; and the borders of the mesh, a little outside.
	std::vector<double> limit[3];
	double border[3][2], tol[3];
	for (int n=0; n<3; ++n)
	{
		tol[n] = 1e-9*(discLines[n][numLines[n]-1]-discLines[n][0]);
		for (unsigned int i=0; i+1<num[n]+(closed && (n==1)); ++i)
			limit[n].push_back(GetDiscLine(n, i, true)+tol[n]);
		border[n][0] = discLines[n][0]-tol[n];
		border[n][1] = discLines[n][numLines[n]-1]+tol[n];
	}
	// the nodes a sub-grid has as well, on its lines including the one it shares with this grid: every second in alpha
	const unsigned int coarse = GetCoarseLines();
	std::vector<double> limitCoarse;
	for (unsigned int i=0; coarse && (i+2<numLines[1]); i+=2)
		limitCoarse.push_back((discLines[1][i]+discLines[1][i+2])/2+tol[1]);

	// where the line passes from one node to the next one
	std::vector<double> pass(1, 0);
	auto add = [&](double t) {
		if ((t>0) && (t<1))
			pass.push_back(t);
	};
	auto addR = [&](double r) {
		double a = D[0]*D[0]+D[1]*D[1], b = A[0]*D[0]+A[1]*D[1], s = b*b-a*(A[0]*A[0]+A[1]*A[1]-r*r);
		if ((a>0) && (s>=0))
		{
			add((-b-sqrt(s))/a);
			add((-b+sqrt(s))/a);
		}
	};
	auto addA = [&](double alpha) {
		double s = sin(alpha), c = cos(alpha), d = c*D[1]-s*D[0];
		if (d!=0)
			add((s*A[0]-c*A[1])/d);
	};
	auto addZ = [&](double z) {
		if (D[2]!=0)
			add((z-A[2])/D[2]);
	};
	for (double r : limit[0])
		addR(r);
	for (const std::vector<double>* l : {&limit[1], &limitCoarse})
		for (double a : *l)
			addA(a);
	for (double z : limit[2])
		addZ(z);
	for (int k=0; k<2; ++k)
	{
		addR(border[0][k]);
		addA(border[1][k]);
		addZ(border[2][k]);
	}
	pass.push_back(1);
	std::sort(pass.begin(), pass.end());

	Grid_Path path;
	unsigned int node[3] = {0, 0, 0};
	bool inside = false;
	auto go = [&](int n, unsigned int to) {
		while (node[n]!=to)
		{
			bool up = to>node[n];
			if (closed && (n==1))      // the shorter way round
				up = (to+num[1]-node[1])%num[1]<=num[1]/2;
			unsigned int next = up ? node[n]+1 : node[n]-1+num[n]*(node[n]==0);
			if (closed && (n==1))
				next %= num[1];
			unsigned int edge[3] = {node[0], node[1], node[2]};
			edge[n] = up ? node[n] : next;
			node[n] = next;
			if ((n==1) && (discLines[0][edge[0]]==0))
				continue;              // no length on the axis
			if (!path.dir.empty() && (path.dir.back()==n) && (path.posPath[0].back()==edge[0])
				&& (path.posPath[1].back()==edge[1]) && (path.posPath[2].back()==edge[2]))
			{
				// there and back: not a part of the line
				path.dir.pop_back();
				for (int m=0; m<3; ++m)
					path.posPath[m].pop_back();
				continue;
			}
			path.dir.push_back(n);
			for (int m=0; m<3; ++m)
				path.posPath[m].push_back(edge[m]);
		}
	};
	for (size_t i=0; i+1<pass.size(); ++i)
	{
		if (pass[i+1]-pass[i]<1e-12)
			continue;
		double t = (pass[i]+pass[i+1])/2, x = A[0]+t*D[0], y = A[1]+t*D[1];
		double c[3] = {sqrt(x*x+y*y), atan2(y, x), A[2]+t*D[2]};
		if (c[0]<=tol[0])
			c[1] = a0;                 // any alpha on the axis
		while (c[1]<border[1][0])
			c[1] += 2*PI;
		while (c[1]>=border[1][0]+2*PI)
			c[1] -= 2*PI;
		bool in = true;
		unsigned int to[3];
		for (int n=0; n<3; ++n)
		{
			in = in && (c[n]>=border[n][0]) && (c[n]<=border[n][1]);
			to[n] = std::upper_bound(limit[n].begin(), limit[n].end(), c[n]) - limit[n].begin();
		}
		if (to[0]<coarse)
			to[1] = 2*(std::upper_bound(limitCoarse.begin(), limitCoarse.end(), c[1]) - limitCoarse.begin());
		to[1] %= num[1];
		if (in && inside)
		{
			if (discLines[0][node[0]]==0)
				go(1, to[1]);          // turn on the axis
			for (int n=0; n<3; ++n)
				go(n, to[n]);
		}
		else if (in)
			std::copy(to, to+3, node);
		inside = in;
	}
	if (!closed)
		return path;

	const size_t len = path.dir.size();
	for (size_t t=0; t<len; ++t)
		if ((path.dir[t]!=1) && (path.posPath[1][t]==first))
		{
			path.dir.push_back(path.dir[t]);
			path.posPath[0].push_back(path.posPath[0][t]);
			path.posPath[1].push_back(last);
			path.posPath[2].push_back(path.posPath[2][t]);
		}
	return path;
}

void Operator_Cylinder::SetupCSXGrid(CSRectGrid* grid)
{
	if ((grid->GetQtyLines(0)==0) || (grid->GetQtyLines(1)==0))
		return Operator::SetupCSXGrid(grid);   // no lines to look at below; this throws, it needs 3 in every direction

	unsigned int alphaNum;
	double* alphaLines = NULL;
	alphaLines = grid->GetLines(1,alphaLines,alphaNum,true);

	double minmaxA = fabs(alphaLines[alphaNum-1]-alphaLines[0]);
	if (fabs(minmaxA-2*PI) < OPERATOR_CYLINDER_CLOSED_ALPHA_THRESHOLD)
	{
		if (g_settings.GetVerboseLevel()>0)
			cout << "Operator_Cylinder::SetupCSXGrid: Alpha is a full 2*PI => closed Cylinder..." << endl;
		CC_closedAlpha = true;
		grid->SetLine(1,alphaNum-1,2*PI+alphaLines[0]);
		grid->AddDiscLine(1,2*PI+alphaLines[1]);
	}
	else if (minmaxA>2*PI)
	{
		Reset();
		throw std::runtime_error("the mesh must not cover more than 2*pi in alpha");
	}
	else
	{
		CC_closedAlpha=false;
	}

	CC_R0_included = false;
	if (grid->GetLine(0,0)<0)
	{
		Reset();
		throw std::runtime_error("the radius of a cylindrical mesh must not be negative");
	}
	else if (grid->GetLine(0,0)==0.0)
	{
		if (g_settings.GetVerboseLevel()>0)
			cout << "Operator_Cylinder::SetupCSXGrid: r=0 included..." << endl;
		CC_R0_included = CC_closedAlpha;  //needed for correct ec-calculation, deactivate if closed cylinder is false... --> E_r = 0 anyways
	}

	Operator::SetupCSXGrid(grid);

	if (CC_closedAlpha || CC_R0_included)
	{
		m_Cyl_Ext = new Operator_Ext_Cylinder(this);
		this->AddExtension(m_Cyl_Ext);
	}
}

// PEC boundaries, but none on the first alpha line of a closed mesh: it has no end there
void Operator_Cylinder::ApplyElectricBC(bool* dirs)
{
	if (dirs==NULL) return;
	if (CC_closedAlpha)
		dirs[2]=0; //the last stored line keeps its PEC: no currents are calculated there
	Operator::ApplyElectricBC(dirs);
}

void Operator_Cylinder::ApplyMagneticBC(bool* dirs)
{
	if (dirs==NULL) return;
	if (CC_closedAlpha)
	{
		dirs[2]=0;
		dirs[3]=0; //no PMC in alpha directions...
	}
	if (CC_R0_included)
	{
		dirs[0]=0;  //no PMC in r_min directions...
	}
	Operator::ApplyMagneticBC(dirs);
}

void Operator_Cylinder::AddExtension(Operator_Extension* op_ext)
{
	if (op_ext->IsCylinderCoordsSave(CC_closedAlpha, CC_R0_included))
		Operator::AddExtension(op_ext);
	else
	{
		cerr << "Operator_Cylinder::AddExtension: Warning: Operator extension \"" << op_ext->GetExtensionName() << "\" is not compatible with cylinder-coords!! skipping...!" << endl;
		delete op_ext;
	}
}
