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

/*
  Tests for FDTD/surface_snap on a 24^3 mesh of unit cells: metal thinner than a cell snaps to the
  nearest mesh planes, and a housing keeps its inside apart from its outside, whatever its walls are
  made of, their thickness and tilt. Bodies thinner than a cell in two directions become a line of edges.
  The same on cylindrical meshes, closed or a sector, with the axis r=0 or without. The open surfaces of
  conductors: their area, thickness and owner.

  Build with -DOPENEMS_BUILD_TESTS=ON and run it through ctest. Exits non-zero and prints
  "FAIL: ..." per failed check.
*/

#include "FDTD/excitation.h"
#include "FDTD/extensions/operator_ext_conductingsheet.h"
#include "FDTD/extensions/operator_ext_excitation.h"
#include "FDTD/extensions/operator_ext_surfaceimpedance.h"
#include "FDTD/operator.h"
#include "FDTD/operator_cylinder.h"
#include "FDTD/surface_snap.h"
#include "tools/constants.h"

#include "ContinuousStructure.h"
#include "CSPrimBox.h"
#include "CSPrimCurve.h"
#include "CSPrimCylinder.h"
#include "CSPrimLinPoly.h"
#include "CSPrimMultiBox.h"
#include "CSPrimRotPoly.h"
#include "CSPrimSphere.h"
#include "CSPrimWire.h"
#include "CSPropConductingSheet.h"
#include "CSPropExcitation.h"
#include "CSPropMaterial.h"
#include "CSPropMetal.h"
#include "CSTransform.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

static int failures = 0;

static void check(bool ok, const std::string& what)
{
	if (!ok)
	{
		++failures;
		std::cout << "FAIL: " << what << std::endl;
	}
}

static const unsigned int N = 24;    // cells, from -12 to 12

struct Model
{
	ContinuousStructure csx;
	CSPropMetal* metal;
	CSProperties* diel;
	std::unique_ptr<SurfaceSnap> snap;
	std::vector<double> lines[3];
	bool polar = false, closed = false;

	Model()
	{
		for (int n=0; n<3; ++n)
			for (unsigned int i=0; i<=N; ++i)
				lines[n].push_back(-12.0+i);
		csx.AddProperty(metal = new CSPropMetal(csx.GetParameterSet()));
		csx.AddProperty(diel = new CSPropMaterial(csx.GetParameterSet()));
	}
	// a cylindrical mesh of num cells from the angle a0, the primitives stay Cartesian
	Model(unsigned int num, double r0, double a0, double angle=0) : Model()
	{
		polar = true;
		closed = angle==0;
		csx.SetCoordInputType(CYLINDRICAL);
		lines[0].clear();
		lines[1].clear();
		for (unsigned int i=0; r0+i<=12; ++i)
			lines[0].push_back(r0+i);
		for (unsigned int i=0; i<=num; ++i)
			lines[1].push_back(a0 + (closed ? 2*PI : angle)*i/num);
	}
	unsigned int Cells(int n) const {return lines[n].size()-1;}
	void Box(CSProperties* prop, int prio, double x0, double x1, double y0, double y1, double z0, double z1)
	{
		CSPrimBox* box = new CSPrimBox(csx.GetParameterSet(), prop);
		double c[6] = {x0, x1, y0, y1, z0, z1};
		for (int n=0; n<6; ++n)
			box->SetCoord(n, c[n]);
		box->SetCoordinateSystem(CARTESIAN);
		box->SetPriority(prio);
	}
	void Sphere(CSProperties* prop, int prio, double r)
	{
		CSPrimSphere* sphere = new CSPrimSphere(csx.GetParameterSet(), prop);
		sphere->SetCoordinateSystem(CARTESIAN);
		sphere->SetRadius(r);
		sphere->SetPriority(prio);
	}
	void Snap(const double* angle=NULL)
	{
		double shift[3] = {0.413, -0.17, 0.29};
		if (angle)
			for (CSPrimitives* p : csx.GetAllPrimitives())
			{
				p->GetTransform()->RotateX(angle[0]);
				p->GetTransform()->RotateY(angle[1]);
				p->GetTransform()->RotateZ(angle[2]);
				p->GetTransform()->Translate(shift);
			}
		csx.Update();
		snap.reset(new SurfaceSnap(&csx, lines, 2, polar ? CYLINDRICAL : CARTESIAN, closed));
		snap->Run(metal->GetAllPrimitives(), true);
	}
	// the area of the open surfaces that carry a current along n, from those at the edges along n; the thickness of the
	// metal behind them, from the least to the most, how much of it is thin, and all without its steps
	struct Area
	{
		double all = 0, thin = 0, real = 0, least = 1e9, most = 0;
		std::vector<std::pair<double,double> > parts;      // thickness, area
		double Of(double thickness) const
		{
			double sum = 0;
			for (const auto& p : parts)
				sum += (std::fabs(p.first/thickness-1)<0.01) ? p.second : 0;
			return sum;
		}
	};
	Area GetArea(int n, CSPrimitives* prim=NULL) const
	{
		Area area;
		unsigned int p[3];
		for (p[0]=0; p[0]<lines[0].size(); ++p[0])
			for (p[1]=0; p[1]+closed<lines[1].size(); ++p[1])
				for (p[2]=0; p[2]<lines[2].size(); ++p[2])
					for (const SurfaceSnap::Surface& s : snap->GetSurfaces(n, p))
					{
						if (prim && (s.prim!=prim))
							continue;
						double len = lines[n][p[n]+1]-lines[n][p[n]];
						if (polar && (n==1))
							len *= lines[0][p[0]];
						area.all += s.width*len;
						area.thin += s.thin ? s.width*len : 0;
						area.real += s.width*len/s.steps;
						area.parts.push_back(std::make_pair(s.thickness, s.width*len));
						area.least = std::min(area.least, s.thickness);
						area.most = std::max(area.most, s.thickness);
					}
		return area;
	}
	// turned by angle about the axes and moved to pos
	void Place(const double angle[3], const double pos[3])
	{
		for (CSPrimitives* p : csx.GetAllPrimitives())
		{
			p->GetTransform()->RotateX(angle[0]);
			p->GetTransform()->RotateY(angle[1]);
			p->GetTransform()->RotateZ(angle[2]);
			p->GetTransform()->Translate(pos);
		}
	}
	size_t Edges() const
	{
		size_t num = 0;
		unsigned int p[3];
		for (p[0]=0; p[0]<=N; ++p[0])
			for (p[1]=0; p[1]<=N; ++p[1])
				for (p[2]=0; p[2]<=N; ++p[2])
					for (int n=0; n<3; ++n)
						num += snap->IsConductorEdge(n, p);
		return num;
	}
	// an edge along y on the mesh plane x
	bool OnPlane(int x) const
	{
		unsigned int p[3] = {(unsigned int)(x+12), 12, 12};
		return snap->IsConductorEdge(1, p);
	}
	// an edge of a face that is closed: metal, or without a length
	bool Closed(int n, const unsigned int p[3]) const
	{
		return (polar && (n==1) && (lines[0][p[0]]==0)) || snap->IsConductorEdge(n, p);
	}
	// the cell with the point in is reached from the first cell (the outermost in r), through mesh faces that
	// are not all conductor edges
	bool Leaks(const double* in=NULL) const
	{
		const unsigned int num[3] = {Cells(0), Cells(1), Cells(2)};
		unsigned int inside[3] = {num[0]/2, num[1]/2, num[2]/2};
		if (in)
		{
			double q[3];
			TransformCoordSystem(in, q, CARTESIAN, polar ? CYLINDRICAL : CARTESIAN);
			while (polar && (q[1]<lines[1].front()))
				q[1] += 2*PI;
			while (polar && (q[1]>=lines[1].back()))
				q[1] -= 2*PI;
			for (int n=0; n<3; ++n)
				for (inside[n]=0; lines[n][inside[n]+1]<=q[n]; ++inside[n]) {}
		}
		std::vector<char> seen((size_t)num[0]*num[1]*num[2], 0);
		std::vector<unsigned int> todo(1, polar ? (num[0]-1)*num[1]*num[2] : 0);
		seen[todo[0]] = 1;
		while (!todo.empty())
		{
			unsigned int id = todo.back();
			todo.pop_back();
			unsigned int c[3] = {id/num[2]/num[1], id/num[2]%num[1], id%num[2]};
			for (int a=0; a<3; ++a)
				for (int up=0; up<2; ++up)
				{
					bool wrap = closed && (a==1);
					if (!wrap && (up ? (c[a]+1==num[a]) : (c[a]==0)))
						continue;
					unsigned int e[3] = {c[0], c[1], c[2]}, f[3] = {c[0], c[1], c[2]};
					e[a] = (c[a]+(up ? 1 : num[a]-1))%num[a];
					f[a] += up;
					int u = (a+1)%3, v = (a+2)%3;
					unsigned int fu[3] = {f[0], f[1], f[2]}, fv[3] = {f[0], f[1], f[2]};
					++fu[u];
					++fv[v];
					if (Closed(u, f) && Closed(v, f) && Closed(v, fu) && Closed(u, fv))
						continue;
					unsigned int next = (e[0]*num[1]+e[1])*num[2]+e[2];
					if (!seen[next])
					{
						seen[next] = 1;
						todo.push_back(next);
					}
				}
		}
		return seen[(inside[0]*num[1]+inside[1])*num[2]+inside[2]];
	}
};

typedef std::array<unsigned int,3> Node;
typedef std::set<std::pair<Node,int> > EdgeSet;

// the operator of a model, NULL if that fails
static std::unique_ptr<Operator> Setup(Model& m, Excitation& exc, bool seamless)
{
	m.metal->SetName("metal");
	CSRectGrid* grid = m.csx.GetGrid();
	grid->SetDeltaUnit(1e-3);
	for (int n=0; n<3; ++n)
		for (double line : m.lines[n])
			grid->AddDiscLine(n, line);
	m.csx.Update();
	exc.SetupDiracPulse(1e9);
	std::unique_ptr<Operator> op(m.polar ? Operator_Cylinder::New() : Operator::New());
	op->SetExcitationSignal(&exc);
	op->SetEngineType(Engine_Types::BASIC);
	op->SetSeamlessMetal(seamless);
	op->AddExtension(new Operator_Ext_Excitation(op.get()));
	if (m.csx.GetQtyPropertyType(CSProperties::CONDUCTINGSHEET)>0)
	{
		op->AddExtension(new Operator_Ext_SurfaceImpedance(op.get(), 1e9));
		op->AddExtension(new Operator_Ext_ConductingSheet(op.get(), 1e9));
	}
	op->SetGeometryCSX(&m.csx);
	if (op->CalcECOperator()!=0)
	{
		check(false, "operator setup");
		op.reset();
	}
	return op;
}

// the PEC edges of an operator (off the border, which it closes itself)
static EdgeSet PecEdges(Model& m, bool seamless=true)
{
	Excitation exc;
	std::unique_ptr<Operator> op = Setup(m, exc, seamless);
	EdgeSet edges;
	if (!op)
		return edges;
	for (unsigned int x=1; x<N; ++x)
		for (unsigned int y=1; y<N; ++y)
			for (unsigned int z=1; z<N; ++z)
				for (int n=0; n<3; ++n)
					if ((op->GetVV(n, x, y, z)==0) && (op->GetVI(n, x, y, z)==0))
						edges.insert(std::make_pair(Node{{x, y, z}}, n));
	return edges;
}

// the edges along z at (x, y) from z0 to z1
static EdgeSet Line(int x, int y, int z0, int z1)
{
	EdgeSet edges;
	for (int z=z0; z<z1; ++z)
		edges.insert(std::make_pair(Node{{(unsigned int)(x+12), (unsigned int)(y+12), (unsigned int)(z+12)}}, 2));
	return edges;
}

static void Cylinder(Model& m, CSProperties* prop, int prio, const double p[6], double r)
{
	CSPrimCylinder* cyl = new CSPrimCylinder(m.csx.GetParameterSet(), prop);
	for (int n=0; n<6; ++n)
		cyl->SetCoord(n, p[n]);
	cyl->SetCoordinateSystem(CARTESIAN);
	cyl->SetRadius(r);
	cyl->SetPriority(prio);
}

static bool Connected(const EdgeSet& edges, const Node& from, const Node& to)
{
	std::set<Node> seen = {from};
	std::vector<Node> todo = {from};
	while (!todo.empty())
	{
		Node p = todo.back();
		todo.pop_back();
		for (int n=0; n<3; ++n)
			for (int up=0; up<2; ++up)
			{
				Node e = p, q = p;
				e[n] -= !up;
				q[n] += up ? 1 : -1;
				if (edges.count(std::make_pair(e, n)) && seen.insert(q).second)
					todo.push_back(q);
			}
	}
	return seen.count(to)>0;
}

static void TestThinLines()
{
	// a via, a strip and a line, on and off a mesh line
	for (double x : {5.0, 5.3, 4.6})
	{
		double axis[6] = {x, x, x, x, -4, 6};
		Model via, strip, line;
		Cylinder(via, via.metal, 0, axis, 0.2);
		check(PecEdges(via)==Line(5, 5, -4, 6), "via at " + std::to_string(x));
		strip.Box(strip.metal, 0, x, x, x-0.2, x+0.2, -4, 6);
		check(PecEdges(strip)==Line(5, 5, -4, 6), "strip at " + std::to_string(x));
		line.Box(line.metal, 0, x, x, x, x, -4, 6);
		check(PecEdges(line)==Line(5, 5, -4, 6), "line at " + std::to_string(x));
	}

	// cut by a dielectric that wins, not by one it only touches
	double axis[6] = {5, 5, 5, 5, -4, 6};
	for (double r : {0.0, 0.2})
	{
		Model cut, touch;
		for (Model* m : {&cut, &touch})
			if (r>0)
				Cylinder(*m, m->metal, 0, axis, r);
			else
				m->Box(m->metal, 0, 5, 5, 5, 5, -4, 6);
		cut.Box(cut.diel, 10, 2, 8, 2, 8, 0, 3);
		EdgeSet rest = Line(5, 5, -4, 0), top = Line(5, 5, 3, 6);
		rest.insert(top.begin(), top.end());
		check(PecEdges(cut)==rest, "line cut by a dielectric");
		touch.Box(touch.diel, 10, 5, 8, 2, 8, 0, 3);
		check(PecEdges(touch)==Line(5, 5, -4, 6), "line on the face of a dielectric");
	}

	// tilted, it is one path of edges: every node on it has two of them, except its ends
	std::mt19937 rng(2);
	std::uniform_real_distribution<double> uni(-8, 8);
	for (int k=0; k<20; ++k)
	{
		double p[6];
		for (int n=0; n<6; ++n)
			p[n] = uni(rng);
		Model m;
		if (k%2)
			Cylinder(m, m.metal, 0, p, 0.2);
		else
		{
			CSPrimWire* wire = new CSPrimWire(m.csx.GetParameterSet(), m.metal);
			double a[3] = {p[0], p[2], p[4]}, b[3] = {p[1], p[3], p[5]};
			wire->AddPoint(a);
			wire->AddPoint(b);
			wire->SetWireRadius(0.2);
		}
		std::vector<int> num((N+1)*(N+1)*(N+1), 0);
		for (const auto& e : PecEdges(m))
			for (int up=0; up<2; ++up)
			{
				Node q = e.first;
				q[e.second] += up;
				++num[(q[0]*(N+1)+q[1])*(N+1)+q[2]];
			}
		int ends = 0, more = 0;
		for (int c : num)
		{
			ends += c==1;
			more += c>2;
		}
		check((ends==2) && (more==0), "tilted wire " + std::to_string(k));
	}

	// a thick cylinder is a body, any other thin primitive has its edges
	Model thick, poly;
	Cylinder(thick, thick.metal, 0, axis, 1.2);
	check(PecEdges(thick).size()>10*Line(5, 5, -4, 6).size(), "thick cylinder");
	CSPrimLinPoly* lp = new CSPrimLinPoly(poly.csx.GetParameterSet(), poly.metal);
	double xy[4][2] = {{4.8, 4.8}, {5.2, 4.8}, {5.2, 5.2}, {4.8, 5.2}};
	for (int i=0; i<4; ++i)
	{
		lp->AddCoord(xy[i][0]);
		lp->AddCoord(xy[i][1]);
	}
	lp->SetNormDir(2);
	lp->SetElevation(-4);
	lp->SetLength(10);
	check(PecEdges(poly)==Line(5, 5, -4, 6), "thin polygon");


	// a wire is not lost in the coarse cells of a graded mesh, there it is thin
	for (unsigned int fine : {4, 12})     // it is thin on most of its length, and on less than half of it
	{
		Model m;
		for (int n=0; n<2; ++n)
			for (unsigned int i=0; i<N; ++i)
				m.lines[n][i+1] = m.lines[n][i] + ((std::abs(2*(int)i+1-(int)N)<(int)fine) ? 0.4 : 1.2);
		const std::vector<double>& L = m.lines[0];
		double ends[6] = {L[1], L[N-1], L[5], L[17], 0, 0};
		Cylinder(m, m.metal, 0, ends, 0.3);
		check(Connected(PecEdges(m), Node{{1, 5, N/2}}, Node{{N-1, 17, N/2}}), "wire on a graded mesh, fine cells " + std::to_string(fine));
	}

	// also with cells of different size a curve takes the shortest way, along the nodes nearest to it
	Model m;
	for (double& line : m.lines[0])
		line /= 4;
	CSPrimCurve* curve = new CSPrimCurve(m.csx.GetParameterSet(), m.metal);
	double p[2][3] = {{0, 0, 0}, {0.7, 1.8, -2.4}};
	curve->AddPoint(p[0]);
	curve->AddPoint(p[1]);
	const EdgeSet path = {{{{12, 12, 12}}, 0}, {{{13, 12, 12}}, 0}, {{{14, 12, 11}}, 2}, {{{14, 12, 11}}, 1},
						  {{{14, 13, 10}}, 2}, {{{14, 13, 10}}, 1}, {{{14, 14, 10}}, 0}};
	check(PecEdges(m, false)==path, "curve on cells of different size");
}

static CSPrimLinPoly* Post(Model& m, CSProperties* prop, int prio, double x, double y, double w, double z0, double z1)
{
	CSPrimLinPoly* lp = new CSPrimLinPoly(m.csx.GetParameterSet(), prop);
	double xy[4][2] = {{x-w, y-w}, {x+w, y-w}, {x+w, y+w}, {x-w, y+w}};
	for (int i=0; i<4; ++i)
	{
		lp->AddCoord(xy[i][0]);
		lp->AddCoord(xy[i][1]);
	}
	lp->SetNormDir(2);
	lp->SetElevation(z0);
	lp->SetLength(z1-z0);
	lp->SetPriority(prio);
	return lp;
}

static bool Near(double a, double b) {return std::fabs(a-b)<1e-6*std::max(1.0, std::fabs(b));}

static void TestSurfaces()
{
	// a box of 2 x 4 x 6 on mesh lines: along each axis the current is on four of its sides
	{
		Model m;
		m.Box(m.metal, 0, 0, 2, 0, 4, 0, 6);
		m.Snap();
		const double size[3] = {2, 4, 6};
		for (int n=0; n<3; ++n)
		{
			const Model::Area a = m.GetArea(n);
			check(Near(a.all, 2*size[n]*(size[(n+1)%3]+size[(n+2)%3])) && (a.thin==0), "surface of a box along " + std::to_string(n));
			check(Near(a.least, std::min(size[(n+1)%3], size[(n+2)%3])) && Near(a.most, std::max(size[(n+1)%3], size[(n+2)%3])), "thickness of a box");
		}
		unsigned int in[3] = {13, 13, 13}, on[3] = {12, 13, 13};
		check(m.snap->IsInside(0, in) && !m.snap->IsInside(0, on) && m.snap->IsInside(1, in), "inside of a box");
	}
	// a plate on one mesh plane has two sides, as a sheet and with a thickness, also above the middle of the cell
	for (double t : {0.0, 0.3, 0.8})
	{
		Model m;
		m.Box(m.metal, 0, -5, 5, -4, 4, 1, 1+t);
		m.Snap();
		const Model::Area a = m.GetArea(0);
		if (t<0.5)
			check(Near(a.all, 160) && Near(a.thin, a.all), "both sides of a plate");
		else
			check(Near(a.all, 2*10*(8+1)) && (a.thin==0), "a plate as thick as a cell");
		check(Near(a.least, (t<0.5) ? t : std::min(t, 8.0)), "thickness of a plate");
	}
	// two bodies side by side are one, a metal that is not snapped closes a side as well; what lies on a body is its surface
	{
		Model m;
		CSPropMetal* other = new CSPropMetal(m.csx.GetParameterSet());
		m.csx.AddProperty(other);
		m.Box(m.metal, 0, 0, 2, 0, 4, 0, 4);
		m.Box(m.metal, 0, 2, 4, 0, 4, 0, 4);
		m.Box(other, 0, 4, 6, 0, 4, 0, 4);
		m.Box(m.metal, 1, 0, 4, 0, 4, 4, 4.2);
		// a sheet with a model of its own, half of it on the body
		CSPropConductingSheet* sheet = new CSPropConductingSheet(m.csx.GetParameterSet());
		m.csx.AddProperty(sheet);
		m.Box(sheet, 1, 0, 0, 0, 4, -4, 4);
		m.Snap();
		const Model::Area a = m.GetArea(1);
		CSPrimitives* top = m.metal->GetPrimitive(2);
		check(Near(a.all, 4*(4+4+4)), "bodies that touch");
		check(Near(m.GetArea(1, top).all, 16) && Near(m.GetArea(1, top).most, 4.2), "a layer on a body");
		check(Near(m.GetArea(1, sheet->GetPrimitive(0)).all, 16), "a sheet on a body");
	}
	// a tilted housing is closed: as much of its surface faces up as down, inside and outside
	std::mt19937 rng(3);
	std::uniform_real_distribution<double> uni(-180, 180);
	for (double t : {0.3, 1.7})
	{
		Model m;
		m.Box(m.metal, 0, -5, 5, -5, 5, -5, 5);
		m.Box(m.diel, 10, -5+t, 5-t, -5+t, 5-t, -5+t, 5-t);
		const double angle[3] = {uni(rng), uni(rng), uni(rng)};
		m.Snap(angle);
		double real = 0, wall = 0, all = 0;
		for (int n=0; n<3; ++n)
		{
			real += m.GetArea(n).real/2;     // a face counts for both of its axes
			const double area = m.GetArea(n).all;
			wall += m.GetArea(n).Of(t);
			all += area;
			// two thirds of the surface of both cubes, more for the steps
			const double cubes = 4*(100+std::pow(10-2*t, 2));
			check((area>cubes) && (area<1.8*cubes), "surface of a tilted housing " + std::to_string(area/cubes));
		}
		// without its steps, and the thickness across the wall
		const double cubes = 6*(100+std::pow(10-2*t, 2));
		check(std::fabs(real/cubes-1)<0.05, "real surface of a tilted housing " + std::to_string(real/cubes));
		check((t>1) || (wall>0.85*all), "thickness of a tilted wall " + std::to_string(wall/all));      // but for its edges
	}
	// a pipe on a closed cylindrical mesh, a quarter of it across the first alpha line
	for (bool quarter : {false, true})
	{
		Model m(36, 0, 0.1);
		CSPrimBox* box = new CSPrimBox(m.csx.GetParameterSet(), m.metal);
		const double c[6] = {5, 7, quarter ? 0.1-PI/4 : 0.1, quarter ? 0.1+PI/4 : 0.1+2*PI, -4, 4};
		for (int n=0; n<6; ++n)
			box->SetCoord(n, c[n]);
		box->SetCoordinateSystem(CYLINDRICAL);
		m.Snap();
		const double angle = quarter ? PI/2 : 2*PI;
		const Model::Area a = m.GetArea(2);
		check(Near(a.all, 8*angle*(5+7) + (quarter ? 2*8*2 : 0)), "surface of a pipe " + std::to_string(a.all));
		check(Near(a.real, a.all), "a round surface has no steps on a round mesh");
		check(std::fabs(a.least-2)<0.1, "thickness of a pipe");      // its surface is a polygon
		if (quarter)
			check(std::fabs(a.most-6.5*angle)<1e-4, "thickness across the first alpha line " + std::to_string(a.most));
	}
}

// the property decides, the operator's setting is for a property that does not say
static void TestSetting()
{
	double axis[6] = {5.3, 5.3, 5.3, 5.3, -4, 6};   // no edge has its midpoint in this via
	for (int prop=-1; prop<2; ++prop)
		for (int op=0; op<2; ++op)
		{
			Model m;
			Cylinder(m, m.metal, 0, axis, 0.2);
			if (prop>=0)
				m.metal->SetSeamless(prop==1);
			bool seamless = (prop>=0) ? (prop==1) : (op==1);
			check(PecEdges(m, op==1)==(seamless ? Line(5, 5, -4, 6) : EdgeSet()),
				  "property setting " + std::to_string(prop) + ", operator setting " + std::to_string(op));
		}
}

// the edges of a soft source Ez in a box from x0 to x1, 5 x 4 of them on every mesh plane, next to metal
static void TestSource()
{
	auto count = [](Model& m, double x0, double x1, int prio, bool seamless) {
		CSPropExcitation* source = new CSPropExcitation(m.csx.GetParameterSet());
		m.csx.AddProperty(source);
		source->SetExcitType(0);
		source->SetExcitation(1, 2);
		if (x0<x1)
			m.Box(source, prio, x0, x1, -2, 2, -2, 2);
		else
		{
			CSPrimCurve* curve = new CSPrimCurve(m.csx.GetParameterSet(), source);
			double p[2][3] = {{x0, 0, -2}, {x0, 0, 2}};
			curve->AddPoint(p[0]);
			curve->AddPoint(p[1]);
			curve->SetPriority(prio);
		}
		Excitation exc;
		std::unique_ptr<Operator> op = Setup(m, exc, seamless);
		Operator_Ext_Excitation* ext = op ? op->GetExcitationExtension() : NULL;
		return ext ? (int)ext->GetVoltCount() : 0;
	};
	const char* names[] = {"solid", "plate", "sheet", "via"};
	double axis[6] = {4.4, 4.4, 0, 0, -6, 6};
	for (int kind=0; kind<4; ++kind)       // all of them end up on the mesh plane 4, that is not in the metal
	{
		auto metal = [&](Model& m, int prio) {
			if (kind==3)
				Cylinder(m, m.metal, prio, axis, 0.2);
			else
				m.Box(m.metal, prio, 4.4, (kind==0) ? 8 : ((kind==1) ? 4.45 : 4.4), -6, 6, -6, 6);
		};
		int taken = (kind==3) ? 4 : 20;
		struct {int metal, source; bool seamless; int num;} cases[] = {
			{0, 0, true, 180-taken}, {10, 0, true, 180-taken}, {0, 10, true, 180}, {10, 0, false, 180}};
		for (const auto& c : cases)
		{
			Model m;
			metal(m, c.metal);
			check(count(m, -4, 4.3, c.source, c.seamless)==c.num, std::string("source next to a ") + names[kind] + ", priorities "
				  + std::to_string(c.metal) + ", " + std::to_string(c.source) + (c.seamless ? ", seamless" : ""));
		}
		// other metal does not count, also with a higher priority
		Model m;
		metal(m, 0);
		m.Box(m.metal, 10, 9, 11, -6, 6, -6, 6);
		check(count(m, -4, 4.3, 5, true)==180, std::string("source next to a ") + names[kind] + " and other metal");
		// a source along a curve
		Model curve[2];
		for (int k=0; k<2; ++k)
		{
			metal(curve[k], 1);
			check(count(curve[k], 4, 4, 2*k, true)==4*k, std::string("source on a curve next to a ") + names[kind]);
		}
	}
	// every curve of a source counts, each edge once, but none of a disabled source
	const std::vector<std::vector<std::array<double,3> > > curves = {
		{{{-3, 0, -2}}, {{-3, 0, 2}}},
		{{{8, 0, 6}}, {{-5, 0, 6}}, {{8, 7.4, 6}}},      // both legs run along the same edge at the corner
		{{{3, 0, 10}}, {{3, 0, 14}}},                    // ends outside of the mesh
		{{{0, -5, -2}}, {{0, -5, 2}}}};                  // of the disabled source
	Model some;
	CSPropExcitation* sources[2];
	for (CSPropExcitation*& source : sources)
	{
		some.csx.AddProperty(source = new CSPropExcitation(some.csx.GetParameterSet()));
		source->SetExcitType(0);
		for (int n=0; n<3; ++n)
			source->SetExcitation(1, n);
	}
	sources[1]->SetEnabled(false);
	for (size_t k=0; k<curves.size(); ++k)
	{
		CSPrimCurve* curve = new CSPrimCurve(some.csx.GetParameterSet(), sources[k<3 ? 0 : 1]);
		for (std::array<double,3> p : curves[k])
			curve->AddPoint(p.data());
	}
	Excitation exc;
	std::unique_ptr<Operator> op = Setup(some, exc, false);
	check(op && op->GetExcitationExtension() && (op->GetExcitationExtension()->GetVoltCount()==4+32+2), "sources along curves");
	// drawn on the metal (the planes 5 and 6) it stays, only the plane 4 is taken
	Model on, border;
	on.Box(on.metal, 10, 4.4, 8, -6, 6, -6, 6);
	check(count(on, -4, 6, 0, true)==200, "source on the metal");
	// so does one on the border of the mesh, which is PEC anyway
	border.Box(border.metal, 10, 11.8, 11.8, -6, 6, -6, 6);
	check(count(border, 8, 12, 0, true)==100, "source on the border");
}

// a primitive counts as used, and is not warned about, if and only if it gives a PEC edge
static void TestUnused()
{
	auto unused = [](Model& m, const std::string& what) {
		check(PecEdges(m).empty() && !m.metal->GetPrimitive(0)->GetPrimitiveUsed(), "unused: " + what);
	};
	double away[6] = {15, 15, 0, 0, -4, 6}, in[6] = {5, 5, 5, 5, -4, 6}, node[6] = {4.75, 5.25, 4.75, 5.25, 4.75, 5.25};
	{Model m; m.Box(m.metal, 0, 15, 17, 0, 2, 0, 2); unused(m, "box outside");}
	{Model m; m.Box(m.metal, 0, 15, 15, 0, 2, 0, 2); unused(m, "sheet outside");}
	{Model m; Cylinder(m, m.metal, 0, away, 0.2); unused(m, "via outside");}
	{Model m; Post(m, m.metal, 0, 5.3, 5.3, 0.1, -4, 6); unused(m, "polygon between the edges");}
	{Model m; Cylinder(m, m.metal, 0, node, 0.2); unused(m, "short via at a node");}
	for (int k=0; k<4; ++k)
	{
		Model m;
		if (k==0)
			m.Box(m.metal, 0, 2, 8, 2, 8, 0, 3);
		else if (k==1)
			m.Box(m.metal, 0, 2, 8, 2, 8, 1, 1);
		else if (k==2)
			Cylinder(m, m.metal, 0, in, 0.2);
		else
			Post(m, m.metal, 0, 5, 5, 0.2, -4, 6);
		m.Box(m.diel, 10, 1, 9, 1, 9, -5, 7);
		unused(m, "in a dielectric that wins " + std::to_string(k));
	}
	// a short tilted via near a node may hold the middle of an edge without reaching a second node
	std::mt19937 rng(3);
	std::uniform_real_distribution<double> uni(-0.7, 0.7);
	for (int k=0; k<200; ++k)
	{
		double p[6];
		for (int n=0; n<6; ++n)
			p[n] = 5+uni(rng);
		Model m;
		Cylinder(m, m.metal, 0, p, 0.45);
		bool edges = !PecEdges(m).empty();
		check(edges==m.metal->GetPrimitive(0)->GetPrimitiveUsed(), "unused: short tilted via " + std::to_string(k));
	}
	// metal on the surface of other metal, all of its edges are already there
	Model m;
	m.Box(m.metal, 0, -5, 5, -5, 5, -5, 5);
	Post(m, m.metal, 5, 5, 0, 0.2, -3, 3);
	PecEdges(m);
	check(m.metal->GetPrimitive(0)->GetPrimitiveUsed() && m.metal->GetPrimitive(1)->GetPrimitiveUsed(), "used: metal on metal");
}

// no PEC edge but those of the snapped surface: no stray one from an edge midpoint in the metal
static void TestNoStrayEdges()
{
	std::mt19937 rng(4);
	std::uniform_real_distribution<double> uni(-180, 180), size(1, 6), pos(-3, 3);
	for (int k=0; k<30; ++k)
	{
		Model m;
		double angle[3] = {uni(rng), uni(rng), uni(rng)};
		for (int i=0; i<12; ++i)
		{
			double c[6];
			for (int n=0; n<3; ++n)
			{
				double x = pos(rng), w = size(rng)/2;
				c[2*n] = x-w;
				c[2*n+1] = x+w;
			}
			// every body twice, with the same priority, and some that cut
			for (int j=0; j<((i%4==3) ? 1 : 2); ++j)
				m.Box((i%4==3) ? m.diel : m.metal, i%4==3, c[0], c[1], c[2], c[3], c[4], c[5]);
		}
		m.Snap(angle);
		EdgeSet snapped;
		for (unsigned int x=1; x<N; ++x)
			for (unsigned int y=1; y<N; ++y)
				for (unsigned int z=1; z<N; ++z)
					for (int n=0; n<3; ++n)
					{
						unsigned int p[3] = {x, y, z};
						if (m.snap->IsConductorEdge(n, p))
							snapped.insert(std::make_pair(Node{{x, y, z}}, n));
					}
		EdgeSet pec = PecEdges(m);
		size_t extra = 0;
		for (const auto& e : pec)
			extra += snapped.count(e)==0;
		check(extra==0, "stray edges, model " + std::to_string(k) + ": " + std::to_string(extra));
		check(pec.size()-extra==snapped.size(), "missing edges, model " + std::to_string(k));
	}

	// a box in a sphere, all but the tip of one corner: it gives no face, but its edge from 5 to 6
	Model sphere, both;
	for (Model* m : {&sphere, &both})
		m->Sphere(m->metal, 1, 5.3);
	both.Box(both.metal, 0, -2, 0, -2, 0, -2, 0);
	CSTransform* tf = both.metal->GetPrimitive(1)->GetTransform();
	double shift[3] = {5.6, 0, 0};
	tf->RotateZ(-0.78539816);   // (1,1,1) along x
	tf->RotateY(0.61547971);
	tf->Translate(shift);
	EdgeSet edges = PecEdges(sphere);
	edges.insert(std::make_pair(Node{{17, 12, 12}}, 0));
	check(PecEdges(both)==edges, "corner of a box in a sphere");
}

// the PEC edges off the outer border, of a closed cylindrical mesh each once: those on the axis at alpha line 0,
// the others on the lines 1 to the last one
static EdgeSet PolarEdges(Model& m)
{
	EdgeSet edges;
	Excitation exc;
	std::unique_ptr<Operator> op = Setup(m, exc, true);
	const unsigned int num = m.Cells(1);
	const bool axis = m.lines[0][0]==0;
	for (unsigned int r=axis ? 0 : 1; op && (r<m.Cells(0)); ++r)
		for (unsigned int a=1; a<=num; ++a)
			for (unsigned int z=1; z<N; ++z)
				for (int n=0; n<3; ++n)
				{
					// the z edges on the axis are one, those along alpha have no length
					if ((r==0) && ((n==1) || ((n==2) && (a>1))))
						continue;
					unsigned int k = (r==0) && (n==2) ? 0 : ((n==1) ? a%num : a);
					if ((op->GetVV(n, r, k, z)==0) && (op->GetVI(n, r, k, z)==0))
						edges.insert(std::make_pair(Node{{r, k, z}}, n));
				}
	return edges;
}

// a line of edges: not empty, every node has two of them but the ends, which are as near to p0 and p1 as nodes can be
static bool IsPath(const Model& m, const EdgeSet& edges, const double p0[3], const double p1[3])
{
	std::map<Node,int> nodes;
	for (const auto& e : edges)
		for (int up=0; up<2; ++up)
		{
			Node q = e.first;
			q[e.second] += up;
			q[1] = (q[0]==0) ? 0 : q[1]%m.Cells(1);
			++nodes[q];
		}
	int near[2] = {0, 0}, ends = 0;
	for (const auto& q : nodes)
	{
		if (q.second>2)
			return false;
		if (q.second==2)
			continue;
		++ends;
		double r = m.lines[0][q.first[0]], a = m.lines[1][q.first[1]];
		double x[3] = {r*cos(a), r*sin(a), m.lines[2][q.first[2]]};
		for (int k=0; k<2; ++k)
		{
			const double* p = k ? p1 : p0;
			double cell = std::max(1.0, r*(m.lines[1][1]-m.lines[1][0]));
			near[k] += std::hypot(std::hypot(x[0]-p[0], x[1]-p[1]), x[2]-p[2])<=0.55*std::sqrt(2+cell*cell);     // half a cell, and the arc
		}
	}
	return (ends==2) && near[0] && near[1];
}

static CSPrimBox* PolarBox(Model& m, CSProperties* prop, int prio, double r0, double r1, double a0, double a1, double z0, double z1)
{
	CSPrimBox* box = new CSPrimBox(m.csx.GetParameterSet(), prop);
	double c[6] = {r0, r1, a0, a1, z0, z1};
	for (int n=0; n<6; ++n)
		box->SetCoord(n, c[n]);
	box->SetPriority(prio);
	return box;
}

static void TestCylindrical()
{
	std::mt19937 rng(5);
	std::uniform_real_distribution<double> uni(0, 1);
	auto turn = [&](double angle[3]) {
		for (int n=0; n<3; ++n)
			angle[n] = 6*uni(rng);
	};
	// housings, closed ones on every mesh and place: on the axis, across it, over the seam
	for (int k=0; k<96; ++k)
	{
		const bool closed = k%2, axis = (k/2)%2;
		const int kind = (k/4)%3;
		const double w = (k%5==0) ? 0.05 : 0.6, r0 = axis ? 0 : 1.7;
		std::string what = "cylindrical mesh, housing " + std::to_string(k);
		double angle[3], b = 3+uni(rng), r = (closed && axis && (k%3==0)) ? 0 : (axis ? 8*uni(rng) : 6.5);
		if (!closed)
			r = 6.5;
		turn(angle);
		for (bool open : {false, true})
		{
			Model m(closed ? 9+4*(k%11) : 18, r0, k%7, closed ? 0 : 3.8);
			double a = k%7 + (closed ? 6*uni(rng) : 1.9), pos[3] = {r*cos(a), r*sin(a), uni(rng)-0.5};
			if (kind==0)
			{
				m.Box(m.metal, 0, -b-w, b+w, -b-w, b+w, -b-w, b+w);
				m.Box(m.diel, 1, -b, b, -b, b, -b, b);
			}
			else if (kind==1)
			{
				m.Sphere(m.metal, 0, b+w);
				m.Sphere(m.diel, 1, b);
			}
			else
				for (int n=0; n<6; ++n)
				{
					double c[6] = {-b, b, -b, b, -b, b};
					c[n^1] = c[n];
					if (!open || (n<5))
						m.Box(m.metal, 0, c[0], c[1], c[2], c[3], c[4], c[5]);
				}
			if (open && (kind<2))
				m.Box(m.diel, 2, -2.5, 2.5, -2.5, 2.5, 0, b+2);
			m.Place(angle, pos);
			m.Snap();
			check(m.Leaks(pos)==open, what + (open ? " with a hole" : ""));
		}
	}

	// a thin coaxial shell is one ring of edges, whatever its radius: the triangles are flat, but no radial edges
	for (int k=0; k<60; ++k)
	{
		const bool closed = k%2;
		const double r0 = (k%4<2) ? 0 : 1.7, r = (k%3) ? 3+8*uni(rng) : r0+4.5+0.01*(k%7-3);
		Model m(10+k, r0, 0.3, closed ? 0 : 2.5);
		double axis[6] = {0, 0, 0, 0, -14, 14}, in[6] = {0, 0, 0, 0, -15, 15};
		Cylinder(m, m.metal, 0, axis, r+0.05);
		Cylinder(m, m.diel, 1, in, r-0.05);
		m.Snap();
		std::set<unsigned int> radii;
		bool radial = false;
		for (unsigned int i=0; i<m.lines[0].size(); ++i)
			for (unsigned int j=0; j<m.Cells(1); ++j)
			{
				unsigned int p[3] = {i, j, 7};
				radial |= m.snap->IsConductorEdge(0, p);
				if (m.snap->IsConductorEdge(1, p) && m.snap->IsConductorEdge(2, p))
					radii.insert(i);
			}
		bool cells = radii.size()==2;    // it holds the centres of a whole ring of cells
		check((radii.size()==1) ? !radial : cells, "cylindrical mesh, coaxial shell " + std::to_string(k));
	}

	// turned by whole cells the metal gets the same edges, turned
	for (int k=0; k<20; ++k)
	{
		const unsigned int num = 11+2*k, step = 1+k*7%num;
		double angle[3], r = (k%2) ? 7*uni(rng) : 6, a = 6*uni(rng);
		turn(angle);
		std::set<Node> edges[2];
		for (int i=0; i<2; ++i)
		{
			Model m(num, (k%2) ? 0 : 1.7, 0.4);
			double da = 2*PI*step/num*i, tilt[3] = {angle[0], angle[1], angle[2]+da}, pos[3] = {r*cos(a+da), r*sin(a+da), 0.3};
			m.Box(m.metal, 0, -3, 3, -2.5, 2.5, -2, 2);
			m.Box(m.diel, 1, -2.8, 2.7, -2.5, 2.3, -1.8, 1.7);
			m.Place(tilt, pos);
			m.Snap();
			for (unsigned int x=0; x<=m.Cells(0); ++x)
				for (unsigned int y=0; y<num; ++y)
					for (unsigned int z=0; z<N; ++z)
						for (unsigned int n=0; n<3; ++n)
						{
							unsigned int p[3] = {x, (y+i*step)%num, z};
							if (m.snap->IsConductorEdge(n, p))
								edges[i].insert(Node{{(x*num+y)*3+n, z, 0}});
						}
		}
		check(!edges[0].empty() && (edges[0]==edges[1]), "cylindrical mesh, turned by cells " + std::to_string(k));
	}

	// metal on either end of a sector is metal at the axis, too
	for (int last=0; last<2; ++last)
	{
		Model m(8, 0, 0.3, 2);
		const double a = last ? m.lines[1].back() : m.lines[1].front();
		PolarBox(m, m.metal, 0, 0, 8, a, a, -6, 6);
		m.Snap();
		const unsigned int pos[3] = {0, 0, N/2};
		check(m.snap->IsConductorEdge(2, pos), std::string("the axis at the ") + (last ? "last" : "first") + " line of a sector");
	}

	// a thin body is one path of edges, across the axis and the seam as well
	for (int k=0; k<60; ++k)
	{
		const bool hole = k%3==2;
		Model m(12+k, hole ? 1.7 : 0, 0.4);
		double p[2][3], a = 6*uni(rng);
		for (int i=0; i<2; ++i)
		{
			double r = hole ? 9.5+uni(rng) : 11*uni(rng);
			if (k%6<2)          // on the axis, and on the seam
			{
				r = (k%6==0) ? 0 : 5;
				a = 0.4;
			}
			p[i][0] = r*cos(a);
			p[i][1] = r*sin(a);
			p[i][2] = i ? 1+9*uni(rng) : -9*uni(rng);
			a += hole ? 0.9 : 6*uni(rng);
		}
		double c[6] = {p[0][0], p[1][0], p[0][1], p[1][1], p[0][2], p[1][2]};
		Cylinder(m, m.metal, 0, c, (k%2) ? 0.05 : 0);
		check(IsPath(m, PolarEdges(m), p[0], p[1]), "cylindrical mesh, wire " + std::to_string(k));
	}

	// boxes in cylindrical coordinates: a spoke, an arc and a post, next to a mesh line
	for (int n=0; n<3; ++n)
	{
		Model m(24, 0, 0);
		const double da = 2*PI/24;
		double c[6] = {5.2, 5.2, 7.2*da, 7.2*da, 2.1, 2.1};
		const double from[3] = {0, 3*da, -6}, to[3] = {9, 20*da, 6};
		for (int i=0; i<3; ++i)
		{
			const double half[3] = {0.05, 0.01, 0.05};
			c[2*i] = (i==n) ? from[i] : c[2*i]-half[i];
			c[2*i+1] = (i==n) ? to[i] : c[2*i+1]+half[i];
		}
		PolarBox(m, m.metal, 0, c[0], c[1], c[2], c[3], c[4], c[5]);
		EdgeSet edges;
		const unsigned int lo[3] = {0, 3, 6}, num[3] = {9, 17, 12};
		for (unsigned int i=0; i<num[n]; ++i)
		{
			Node q = {{5, 7, 14}};
			q[n] = lo[n]+i;
			edges.insert(std::make_pair(q, n));
		}
		check(PolarEdges(m)==edges, "cylindrical mesh, thin box along " + std::to_string(n));
	}

	// the metal takes the edges of a source next to it: 3 x 4 on an alpha line, on the seam in both copies
	for (int line : {0, 5})
	{
		size_t num[2];
		for (int prio=0; prio<2; ++prio)
		{
			Model m(24, 0, 0);
			const double da = 2*PI/24;
			CSPropExcitation* source = new CSPropExcitation(m.csx.GetParameterSet());
			m.csx.AddProperty(source);
			source->SetExcitType(0);
			source->SetExcitation(1, 2);
			PolarBox(m, m.metal, 0, 3, 8, (line+0.2)*da, (line+0.3)*da, -6, 6);
			PolarBox(m, source, prio, 4, 6, (line-3)*da, (line+0.1)*da, -2, 2);
			Excitation exc;
			std::unique_ptr<Operator> op = Setup(m, exc, true);
			num[prio] = (op && op->GetExcitationExtension()) ? op->GetExcitationExtension()->GetVoltCount() : 0;
		}
		check(num[1]-num[0]==((line==0) ? 24 : 12), "cylindrical mesh, source next to metal on alpha line " + std::to_string(line));
	}
}

static CSPropConductingSheet* Sheet(Model& m, double conductivity, bool seamless=true)
{
	CSPropConductingSheet* prop = new CSPropConductingSheet(m.csx.GetParameterSet());
	m.csx.AddProperty(prop);
	prop->SetConductivity(conductivity);
	prop->SetThickness(1e-5);
	prop->SetSeamless(seamless);
	return prop;
}

// all coefficients of the electric field; every film has to give some of them, a trace may be covered
static std::vector<FDTD_FLOAT> Coefficients(Model& m, const std::string& what)
{
	std::vector<FDTD_FLOAT> c;
	Excitation exc;
	const std::unique_ptr<Operator> op = Setup(m, exc, true);
	unsigned int p[3];
	for (p[0]=0; op && (p[0]<m.lines[0].size()); ++p[0])
		for (p[1]=0; p[1]+m.closed<m.lines[1].size(); ++p[1])
			for (p[2]=0; p[2]<m.lines[2].size(); ++p[2])
				for (int n=0; n<3; ++n)
				{
					c.push_back(op->GetVV(n, p[0], p[1], p[2]));
					c.push_back(op->GetVI(n, p[0], p[1], p[2]));
				}
	for (CSPrimitives* prim : m.csx.GetAllPrimitives())
		check(prim->GetPrimitiveUsed() || (prim->GetPriority()<3), what + ": a film is unused");
	return c;
}

// two flat conductors in one place: the one with the higher priority gets the mesh faces and edges. The coefficients are the
// same, bit by bit, as with shapes that do not overlap
static void TestSheetPriority()
{
	const double A = 2*PI/36;        // an angle of the cylindrical mesh; its lines are at 0.1+i*A
	typedef std::vector<std::array<double,6> > Shapes;
	struct Case
	{
		const char* what;
		bool polarMesh, polar;       // the mesh and the shapes
		Shapes trace, film, other;   // with the priorities 2, 3 and 4
		Shapes traceParts, filmParts, otherParts;      // the same without an overlap
	};
	const std::vector<Case> cases = {
		{"a film as wide as the trace", false, false, {{{-3, 3, 0, 0, -6, 6}}}, {{{-3, 3, 0, 0, -1.8, 2.3}}}, {},
			{{{-3, 3, 0, 0, -6, -2}}, {{-3, 3, 0, 0, 2, 6}}}, {{{-3, 3, 0, 0, -2, 2}}}, {}},
		{"a pad in a cell", false, false, {{{0, 1, 0, 0, -6, 6}}}, {{{0.3, 0.7, 0, 0, 0.2, 0.8}}}, {},
			{{{0, 1, 0, 0, -6, 0}}, {{0, 1, 0, 0, 1, 6}}}, {{{0, 1, 0, 0, 0, 1}}}, {}},
		{"only a line itself", false, false, {{{0, 1, 0, 0, -6, 6}}}, {{{0.2, 0.8, 0, 0, -2, 2}}}, {},
			{{{0, 1, 0, 0, -6, -2}}, {{0, 1, 0, 0, 2, 6}}}, {{{0, 1, 0, 0, -2, 2}}}, {}},
		{"two on a strip", false, false, {{{-3.15, -2.85, 0, 0, -6, 6}}}, {{{-3.15, -2.85, 0, 0, -3.6, 0.4}}}, {{{-3.15, -2.85, 0, 0, -1.2, 3.4}}},
			{{{-3.15, -2.85, 0, 0, -6, -4}}, {{-3.15, -2.85, 0, 0, 3, 6}}}, {{{-3.15, -2.85, 0, 0, -4, -1}}}, {{{-3.15, -2.85, 0, 0, -1, 3}}}},
		{"on a strip along x", false, false, {{{-6, 6, 0, 0, 1.85, 2.15}}}, {{{-1.7, 3.2, 0, 0, 1.85, 2.15}}}, {},
			{{{-6, -2, 0, 0, 1.85, 2.15}}, {{3, 6, 0, 0, 1.85, 2.15}}}, {{{-2, 3, 0, 0, 1.85, 2.15}}}, {}},
		{"on a strip along y", false, false, {{{0, 0, -6, 6, 1.85, 2.15}}}, {{{0, 0, -1.7, 3.2, 1.85, 2.15}}}, {},
			{{{0, 0, -6, -2, 1.85, 2.15}}, {{0, 0, 3, 6, 1.85, 2.15}}}, {{{0, 0, -2, 3, 1.85, 2.15}}}, {}},
		{"a strip over the middle of cells", false, false, {{{0.1, 0.7, 0, 0, -6, 6}}}, {}, {},
			{{{-0.3, 0.3, 0, 0, -6, 6}}}, {}, {}},
		// on a cylindrical mesh
		{"on a strip along alpha", true, true, {{{5, 5, 0.1+3*A, 0.1+33*A, -0.15, 0.15}}}, {{{5, 5, 0.1+10*A, 0.1+20*A, -0.15, 0.15}}}, {},
			{{{5, 5, 0.1+3*A, 0.1+10*A, -0.15, 0.15}}, {{5, 5, 0.1+20*A, 0.1+33*A, -0.15, 0.15}}}, {{{5, 5, 0.1+10*A, 0.1+20*A, -0.15, 0.15}}}, {}},
		{"on a strip along r", true, true, {{{2, 10, 0.1+6*A, 0.1+6*A, -0.15, 0.15}}}, {{{4, 8, 0.1+6*A, 0.1+6*A, -0.15, 0.15}}}, {},
			{{{2, 4, 0.1+6*A, 0.1+6*A, -0.15, 0.15}}, {{8, 10, 0.1+6*A, 0.1+6*A, -0.15, 0.15}}}, {{{4, 8, 0.1+6*A, 0.1+6*A, -0.15, 0.15}}}, {}},
		{"straight strips past the axis", true, false, {{{5, 5, -6, 6, -0.15, 0.15}}}, {}, {{{5, 5, -6, 6, -0.15, 0.15}}},
			{}, {}, {{{5, 5, -6, 6, -0.15, 0.15}}}}};
	for (const Case& c : cases)
		for (int kind=0; kind<4; ++kind)       // a trace of metal or copper, a film that is snapped by itself or not
		{
			const std::string what = std::string("two sheets, ") + c.what + ((kind & 1) ? ", copper" : ", metal") + ((kind & 2) ? ", a seamless film" : "");
			std::vector<FDTD_FLOAT> result[2];
			for (int k=0; k<2; ++k)
			{
				Model m = c.polarMesh ? Model(36, 2, 0.1) : Model();
				CSProperties* props[3] = {m.metal, Sheet(m, 1e3, k || (kind & 2)), Sheet(m, 4e3, k || (kind & 2))};
				if (kind & 1)
					props[0] = Sheet(m, 5.8e7);
				const Shapes* shapes = k ? &c.traceParts : &c.trace;
				for (int i=0; i<3; ++i)
					for (const std::array<double,6>& s : shapes[i])
					{
						m.Box(props[i], 2+i, s[0], s[1], s[2], s[3], s[4], s[5]);
						props[i]->GetPrimitive(props[i]->GetQtyPrimitives()-1)->SetCoordinateSystem(c.polar ? CYLINDRICAL : CARTESIAN);
					}
				result[k] = Coefficients(m, what);
			}
			check(result[0]==result[1], what);
		}

	// what is not a conducting sheet does not take a face or an edge: metal off the mesh lines, a dielectric, a film below
	for (double w : {0.15, 3.0})
	{
		std::vector<FDTD_FLOAT> result[4];
		for (int k=0; k<((w<1) ? 3 : 4); ++k)
		{
			Model m;
			m.Box(Sheet(m, 5.8e7), 2, -w, w, 0, 0, -6, 6);
			m.metal->SetSeamless(false);
			CSProperties* above[4] = {NULL, m.metal, m.diel, Sheet(m, 1e3)};
			if (k)
				m.Box(above[k], (k==3) ? 1 : 3, (k==1) ? 0.02 : -0.2, 0.98, 0, 0, 0.02, 0.98);
			Excitation exc;
			const std::unique_ptr<Operator> op = Setup(m, exc, true);
			for (unsigned int i=0; op && (i<3*N*N); ++i)
				result[k].push_back(op->GetVI(i%3, i/3/N, 12, i/3%N));
			check(result[k]==result[0], "a trace and other sheets " + std::to_string(w) + ", " + std::to_string(k));
		}
	}

	// a thin wire makes no hole in a plate that it wins over, a thin dielectric is no wire
	for (bool copper : {false, true})
	{
		Model m;
		CSProperties* prop = copper ? (CSProperties*)Sheet(m, 0) : m.metal;
		m.Box(prop, 1, 0, 1, 0, 0, -4, 4);
		const EdgeSet plate = PecEdges(m);
		const double axis[2][6] = {{0.5, 0.5, -1, 3, 0.5, 0.5}, {2.5, 2.5, -1, 3, 0.5, 0.5}};
		Cylinder(m, prop, 2, axis[0], 0.1);
		Cylinder(m, m.diel, 0, axis[1], 0.1);
		const EdgeSet both = PecEdges(m);
		check((both.size()==plate.size()+4) && std::includes(both.begin(), both.end(), plate.begin(), plate.end()), "a wire on a plate");
	}
	// a film across a wire does not take its edge there, also if it is off the mesh lines
	for (bool copper : {false, true})
	{
		std::vector<FDTD_FLOAT> result[2];
		for (int k=0; k<2; ++k)
		{
			Model m;
			m.Box(copper ? (CSProperties*)Sheet(m, 5.8e7) : m.metal, 2, 2.95, 3.05, -4, 4, -0.05, 0.05);
			m.Box(Sheet(m, 1e3), 3, 0, 6, k ? 1 : 1.5, k ? 1 : 1.5, -3, 3);
			result[k] = Coefficients(m, "a wire through a film");
		}
		check(result[0]==result[1], "a wire through a film");
	}
	// a conductor that is meshed elsewhere has no faces and no surfaces here, only a conducting sheet on it has
	for (bool film : {false, true})
	{
		Model m, bare;
		m.Box(m.metal, 1, -4, 4, 0, 0, -4, 4);
		m.Box(m.metal, 1, -4, 4, 5, 8, -4, 4);
		CSProperties* sheet = Sheet(m, 1e3);
		m.Box(sheet, film ? 2 : 0, -1, 2, 0, 0, -1, 2);
		m.Box(sheet, 0, -4, 4, -8, -5, -4, 4);
		m.Box(m.metal, 1, -4, 4, -4.7, -4.7, -4, 4);
		m.csx.Update();
		m.snap.reset(new SurfaceSnap(&m.csx, m.lines, 2));
		m.snap->Run({sheet->GetPrimitive(1)}, true, m.metal->GetAllPrimitives());
		bare.Box(bare.metal, 0, -4, 4, -8, -5, -4, 4);
		if (film)
			bare.Box(bare.metal, 0, -1, 2, 0, 0, -1, 2);
		bare.Snap();
		check((m.Edges()==bare.Edges()) && Near(m.GetArea(0).all, bare.GetArea(0).all)
			  && Near(m.GetArea(0, sheet->GetPrimitive(1)).all, bare.GetArea(0, bare.metal->GetPrimitive(0)).all), "a conductor that is meshed elsewhere " + std::to_string(film));
	}
	// a wire goes on in the metal of another one, on the next mesh line
	Model wires;
	wires.Box(wires.metal, 1, 0.43, 0.47, -0.02, 0.02, -4, 4);
	wires.Box(wires.metal, 2, 0.42, 0.9, -0.05, 0.05, 0, 4);
	EdgeSet lines = Line(0, 0, -4, 4);
	for (const auto& e : Line(1, 0, 0, 4))
		lines.insert(e);
	check(PecEdges(wires)==lines, "a wire in another one");

	// a sheet around a body that wins over it stays, wherever the triangles of both begin
	Model around(36, 2, 0.1), bare(36, 2, 0.1);
	for (Model* m : {&around, &bare})
		PolarBox(*m, m->metal, 1, 5, 5, 0.1+3*A, 0.1+20*A, -6, 6);
	PolarBox(around, around.diel, 2, 2, 5, 0.1+1.3*A, 0.1+30.1*A, -8, 8);
	check(PolarEdges(around)==PolarEdges(bare), "a sheet around a body");
	// a round body is the same a hair beside the z axis: no other surface is taken for one around the axis
	for (bool polar : {false, true})
		for (const std::string what : {"cylinder", "cone", "plate"})
		{
			EdgeSet edges[2];
			for (int k=0; k<2; ++k)
			{
				Model m = polar ? Model(36, 2, 0.1) : Model();
				const double axis[6] = {0, 0, 0, 0, -6.2, 8.2};
				if (what=="cone")
				{
					CSPrimRotPoly* body = new CSPrimRotPoly(m.csx.GetParameterSet(), m.metal);
					for (double x : {-6.2, 0.0, 8.2, 8.5003, -6.2, 8.4999})   // z and r
						body->AddCoord(x);
					body->SetNormDir(1);
					body->SetRotAxisDir(2);
					body->SetCoordinateSystem(CARTESIAN);
				}
				else if (what=="plate")       // a triangle, with its corners on a circle
				{
					CSPrimPolygon* plate = new CSPrimPolygon(m.csx.GetParameterSet(), m.metal);
					const double c[3][2] = {{9, 0.6}, {-std::hypot(9, 0.6), 0}, {9, -0.6}};
					for (const double* p : c)
					{
						plate->AddCoord(p[0]);
						plate->AddCoord(p[1]);
					}
					plate->SetNormDir(2);
					plate->SetElevation(3);
					plate->SetCoordinateSystem(CARTESIAN);
				}
				else
					Cylinder(m, m.metal, 1, axis, 5.51);
				const double shift[3] = {k*1e-6, 0, 0};
				m.metal->GetPrimitive(0)->GetTransform()->Translate(shift);
				edges[k] = polar ? PolarEdges(m) : PecEdges(m);
			}
			check(!edges[0].empty() && (edges[0]==edges[1]), "a " + what + " beside the axis" + (polar ? ", cylindrical mesh" : ""));
		}
	// a flat arc in a tilted plane
	std::vector<FDTD_FLOAT> tilted[2];
	for (int k=0; k<2; ++k)
	{
		Model m;
		for (int i=k; i<2; ++i)
		{
			CSPrimBox* arc = PolarBox(m, i ? Sheet(m, 1e3) : m.metal, 2+i, 4.85, 5.15, 0.3, 2.3, 0, 0);
			arc->SetCoordinateSystem(CYLINDRICAL);
			arc->GetTransform()->RotateX(0.5);
		}
		tilted[k] = Coefficients(m, "tilted arcs");
	}
	check(tilted[0]==tilted[1], "tilted arcs");
	// a line has no surface
	std::ostringstream text;
	std::streambuf* const old = std::cerr.rdbuf(text.rdbuf());
	Model line;
	CSPrimCurve* curve = new CSPrimCurve(line.csx.GetParameterSet(), line.metal);
	for (double z : {-3, 3})
	{
		double p[3] = {0, 0, z};
		curve->AddPoint(p);
	}
	const bool same = PecEdges(line)==Line(0, 0, -3, 3);
	std::cerr.rdbuf(old);
	check(same && (text.str().find("no surface to snap")==std::string::npos), "a line is no sheet");
}

int main()
{
	TestCylindrical();
	TestThinLines();
	TestSurfaces();
	TestSetting();
	TestSource();
	TestUnused();
	TestNoStrayEdges();
	TestSheetPriority();

	// a plate from x0 to x1, cut out of the metal by a box of a higher priority or not: both sides go to
	// the nearest planes
	struct {double x0, x1; int lo, hi;} plates[] = {{5.1, 5.3, 5, 5}, {5.7, 5.9, 6, 6}, {5.4, 5.6, 5, 6}, {5.3, 8.7, 5, 9}};
	for (const auto& p : plates)
		for (int cut=0; cut<2; ++cut)
		{
			Model m;
			m.Box(m.metal, 0, p.x0, cut ? 11 : p.x1, -5, 5, -5, 5);
			if (cut)
				m.Box(m.diel, 10, p.x1, 11, -5, 5, -5, 5);
			m.Snap();
			bool ok = true;
			for (int x=-12; x<=12; ++x)
				ok &= (m.OnPlane(x)==((x>=p.lo) && (x<=p.hi)));
			check(ok, "plate from " + std::to_string(p.x0) + " to " + std::to_string(p.x1) + (cut ? ", cut by a dielectric" : ""));
		}

	// a sheet that touches a dielectric which wins stays, also tilted; inside it is gone
	std::mt19937 rng(1);
	std::uniform_real_distribution<double> uni(-180, 180);
	for (int k=0; k<20; ++k)
	{
		double angle[3] = {k ? uni(rng) : 0, k ? uni(rng) : 0, k ? uni(rng) : 0};
		size_t edges[4];
		double z[4] = {0, 0, 3, 1.5};
		for (int i=0; i<4; ++i)
		{
			Model m, alone;
			m.Box(m.metal, 0, -5, 5, -5, 5, z[i], z[i]);
			alone.Box(alone.metal, 0, -5, 5, -5, 5, z[i], z[i]);
			m.Box(m.diel, 10, -7, 7, -7, 7, 0, 3);
			m.Snap(angle);
			alone.Snap(angle);
			edges[i] = m.Edges();
			if (i<3)
				check((edges[i]>0) && (edges[i]==alone.Edges()), "sheet on a dielectric");
			else
				check(edges[i]==0, "sheet in a dielectric");
		}
	}

	// a flat part of a solid is metal like a sheet
	{
		Model multi, two;
		CSPrimMultiBox* boxes = new CSPrimMultiBox(multi.csx.GetParameterSet(), multi.metal);
		const double c[2][6] = {{-5, 5, -5, 5, 0.2, 0.2}, {5, 7, -2, 2, -3, 3}};
		for (int i=0; i<2; ++i)
		{
			boxes->AddBox(-1);
			for (int n=0; n<6; ++n)
				boxes->SetCoord(6*i+n, c[i][n]);
			two.Box(two.metal, 0, c[i][0], c[i][1], c[i][2], c[i][3], c[i][4], c[i][5]);
		}
		multi.Snap();
		two.Snap();
		check((multi.Edges()>220) && (multi.Edges()==two.Edges()), "flat part of a solid");
	}

	// metal on the border of the mesh
	for (int n=0; n<6; ++n)
		for (double w : {0.0, 0.2})
		{
			Model m;
			double c[6] = {-5, 5, -5, 5, -5, 5};
			c[n] = (n%2) ? 12+w/2 : -12-w/2;
			c[n^1] = (n%2) ? 12-w/2 : -12+w/2;
			m.Box(m.metal, 0, c[0], c[1], c[2], c[3], c[4], c[5]);
			m.Snap();
			check(m.Edges()==220, "metal on the border " + std::to_string(n));
			Model out;
			for (int i=0; i<2; ++i)
				c[2*(n/2)+i] += (n%2) ? 1 : -1;
			out.Box(out.metal, 0, c[0], c[1], c[2], c[3], c[4], c[5]);
			out.Snap();
			check(out.Edges()==0, "metal outside of the mesh");
		}

	// housings
	for (int k=0; k<20; ++k)
		for (double w : {0.0, 1e-7, 0.1, 0.4, 0.8})
		{
			double angle[3] = {k ? uni(rng) : 0, k ? uni(rng) : 0, k ? uni(rng) : 0};
			double b = 5+w;
			Model cut, plates6, shell;
			if (w>0)
			{
				cut.Box(cut.metal, 0, -b, b, -b, b, -b, b);
				cut.Box(cut.diel, 10, -5, 5, -5, 5, -5, 5);
				cut.Snap(angle);
				check(!cut.Leaks(), "housing cut out by a box, wall " + std::to_string(w));
				shell.Sphere(shell.metal, 0, 6+w);
				shell.Sphere(shell.diel, 10, 6);
				shell.Snap(angle);
				check(!shell.Leaks(), "spherical housing, wall " + std::to_string(w));
			}
			for (int n=0; n<6; ++n)
			{
				double c[6] = {-b, b, -b, b, -b, b};
				c[n^1] = (n%2) ? 5 : -5;
				plates6.Box(plates6.metal, 0, c[0], c[1], c[2], c[3], c[4], c[5]);
			}
			plates6.Snap(angle);
			check(!plates6.Leaks(), "housing of six plates, wall " + std::to_string(w));

			// the mouth of a housing, flush with the box that cuts it, stays open
			Model open;
			open.Box(open.metal, 0, -5.3, 5.3, -5.3, 5.3, -5.3, 5);
			open.Box(open.diel, 10, -5, 5, -5, 5, -5, 5);
			open.Snap(angle);
			Model tube;
			tube.Box(tube.metal, 0, -5.3, 5.3, -5.3, 5.3, -5.3, 5);
			tube.Box(tube.diel, 10, -5, 5, -5, 5, -5, 5.5);
			tube.Snap(angle);
			check(open.Edges()==tube.Edges(), "open housing");
		}

	if (failures)
		std::cout << failures << " check(s) failed" << std::endl;
	else
		std::cout << "all checks passed" << std::endl;
	return failures ? 1 : 0;
}
