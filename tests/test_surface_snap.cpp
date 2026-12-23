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

  Build with -DOPENEMS_BUILD_TESTS=ON and run it through ctest. Exits non-zero and prints
  "FAIL: ..." per failed check.
*/

#include "FDTD/excitation.h"
#include "FDTD/extensions/operator_ext_excitation.h"
#include "FDTD/operator.h"
#include "FDTD/surface_snap.h"

#include "ContinuousStructure.h"
#include "CSPrimBox.h"
#include "CSPrimCurve.h"
#include "CSPrimCylinder.h"
#include "CSPrimLinPoly.h"
#include "CSPrimSphere.h"
#include "CSPrimWire.h"
#include "CSPropExcitation.h"
#include "CSPropMaterial.h"
#include "CSPropMetal.h"
#include "CSTransform.h"

#include <array>
#include <iostream>
#include <memory>
#include <random>
#include <set>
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

	Model()
	{
		csx.AddProperty(metal = new CSPropMetal(csx.GetParameterSet()));
		csx.AddProperty(diel = new CSPropMaterial(csx.GetParameterSet()));
	}
	void Box(CSProperties* prop, int prio, double x0, double x1, double y0, double y1, double z0, double z1)
	{
		CSPrimBox* box = new CSPrimBox(csx.GetParameterSet(), prop);
		double c[6] = {x0, x1, y0, y1, z0, z1};
		for (int n=0; n<6; ++n)
			box->SetCoord(n, c[n]);
		box->SetPriority(prio);
	}
	void Sphere(CSProperties* prop, int prio, double r)
	{
		CSPrimSphere* sphere = new CSPrimSphere(csx.GetParameterSet(), prop);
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
		std::vector<double> lines[3];
		for (int n=0; n<3; ++n)
			for (unsigned int i=0; i<=N; ++i)
				lines[n].push_back(-12.0+i);
		snap.reset(new SurfaceSnap(&csx, lines, 2));
		snap->Run({metal});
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
	// the inside is reached from the outside, through mesh faces that are not all conductor edges
	bool Leaks() const
	{
		std::vector<char> seen(N*N*N, 0);
		std::vector<unsigned int> todo(1, 0);
		seen[0] = 1;
		while (!todo.empty())
		{
			unsigned int id = todo.back();
			todo.pop_back();
			unsigned int c[3] = {id/N/N, id/N%N, id%N};
			for (int a=0; a<3; ++a)
				for (int up=0; up<2; ++up)
				{
					if (up ? (c[a]+1==N) : (c[a]==0))
						continue;
					unsigned int e[3] = {c[0], c[1], c[2]}, f[3] = {c[0], c[1], c[2]};
					e[a] += up ? 1 : -1;
					f[a] += up;
					int u = (a+1)%3, v = (a+2)%3;
					unsigned int fu[3] = {f[0], f[1], f[2]}, fv[3] = {f[0], f[1], f[2]};
					++fu[u];
					++fv[v];
					if (snap->IsConductorEdge(u, f) && snap->IsConductorEdge(v, f) && snap->IsConductorEdge(v, fu) && snap->IsConductorEdge(u, fv))
						continue;
					unsigned int next = (e[0]*N+e[1])*N+e[2];
					if (!seen[next])
					{
						seen[next] = 1;
						todo.push_back(next);
					}
				}
		}
		return seen[(N/2*N+N/2)*N+N/2];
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
		for (unsigned int i=0; i<=N; ++i)
			grid->AddDiscLine(n, -12.0+i);
	m.csx.Update();
	exc.SetupDiracPulse(1e9);
	std::unique_ptr<Operator> op(Operator::New());
	op->SetExcitationSignal(&exc);
	op->SetEngineType(Engine_Types::BASIC);
	op->SetSeamlessMetal(seamless);
	op->AddExtension(new Operator_Ext_Excitation(op.get()));
	if (!op->SetGeometryCSX(&m.csx) || (op->CalcECOperator()!=0))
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
	cyl->SetRadius(r);
	cyl->SetPriority(prio);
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
	// every curve of a source counts
	Model two;
	CSPropExcitation* source = new CSPropExcitation(two.csx.GetParameterSet());
	two.csx.AddProperty(source);
	source->SetExcitType(0);
	source->SetExcitation(1, 2);
	for (double x : {-3.0, 3.0})
	{
		CSPrimCurve* curve = new CSPrimCurve(two.csx.GetParameterSet(), source);
		double p[2][3] = {{x, 0, -2}, {x, 0, 2}};
		curve->AddPoint(p[0]);
		curve->AddPoint(p[1]);
	}
	Excitation exc;
	std::unique_ptr<Operator> op = Setup(two, exc, false);
	check(op && op->GetExcitationExtension() && (op->GetExcitationExtension()->GetVoltCount()==8), "a source of two curves");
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

int main()
{
	TestThinLines();
	TestSetting();
	TestSource();
	TestUnused();
	TestNoStrayEdges();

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
		for (double w : {0.0, 0.1, 0.4, 0.8})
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
