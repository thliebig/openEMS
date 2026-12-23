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

#include "surface_snap.h"
#include "tools/exact_predicates.h"
#include "tools/useful.h"

#include "ContinuousStructure.h"
#include "CSPrimBox.h"
#include "CSPrimCylinder.h"
#include "CSPrimWire.h"
#include "CSProperties.h"
#include "CSTransform.h"

#include <algorithm>
#include <bitset>
#include <cmath>
#include <iostream>
#include <limits>
#include <unordered_map>

using namespace ExactPredicates;

void SurfaceSnap::BitArray3D::Init(const size_t dims[3])
{
	for (int n=0; n<3; ++n)
		m_Dims[n] = dims[n];
	size_t total = dims[0]*dims[1]*dims[2];
	m_NumWords = (total+63)/64;
	m_Words.reset(new std::atomic<uint64_t>[m_NumWords]);
	for (size_t i=0; i<m_NumWords; ++i)
		m_Words[i].store(0, std::memory_order_relaxed);
}

size_t SurfaceSnap::BitArray3D::Count() const
{
	size_t n = 0;
	for (size_t i=0; i<m_NumWords; ++i)
		n += std::bitset<64>(m_Words[i].load(std::memory_order_relaxed)).count();
	return n;
}

SurfaceSnap::SurfaceSnap(ContinuousStructure* csx, const std::vector<double> lines[3], unsigned int numThreads)
{
	m_CSX = csx;
	m_NumThreads = std::max(1u, numThreads);
	for (int n=0; n<3; ++n)
	{
		m_Lines[n] = lines[n];
		m_N[n] = lines[n].size();
		m_Centres[n].resize(m_N[n]-1);
		for (size_t i=0; i+1<m_N[n]; ++i)
			m_Centres[n][i] = (lines[n][i]+lines[n][i+1])/2;
	}
	m_NumThinFaces = m_NumSheetFaces = m_NumTriangles = 0;
	m_Tol = 0;
}

SurfaceSnap::~SurfaceSnap()
{
}

void SurfaceSnap::Run(const std::vector<CSProperties*>& props)
{
	if (!CollectPrimitives(props))
		return;
	size_t pdims[3] = {1, 1, m_Prims.size()};
	m_Found.Init(pdims);
	size_t cdims[3] = {m_N[0]-1, m_N[1]-1, m_N[2]-1};
	m_Cells.Init(cdims);
	for (int axis=0; axis<3; ++axis)
	{
		size_t fdims[3] = {cdims[0], cdims[1], cdims[2]};
		fdims[axis] = m_N[axis];
		m_Faces[axis].Init(fdims);
	}
	SnapSolids();
	m_NumThinFaces = m_Faces[0].Count() + m_Faces[1].Count() + m_Faces[2].Count();
	for (const Prim& P : m_Prims)
		if (P.snapped && (P.dim==2) && P.hasTri)
			ForSheetFaces(P, [&](int axis, size_t line, const Crossing& c) {
				if (SetFace(axis, line, c.fc, c.w, c.w))
					m_Found.Set(m_TriPrim[c.tri]);
			});
	m_NumSheetFaces = m_Faces[0].Count() + m_Faces[1].Count() + m_Faces[2].Count() - m_NumThinFaces;
	for (size_t p=0; p<m_Prims.size(); ++p)
	{
		if (m_Found.Get(p))
			m_Prims[p].prim->SetPrimitiveUsed(true);
		if (!m_Prims[p].snapped)
			continue;
		if (m_Prims[p].curve || m_Found.Get(p))
			m_Snapped.insert(m_Prims[p].prim);
		else
			m_EdgePrims = true;
	}
}

// --- 1. The triangles of the primitives ---

bool SurfaceSnap::CollectPrimitives(const std::vector<CSProperties*>& props)
{
	std::vector<CSPrimitives*> prims = m_CSX->GetAllPrimitives(true, (CSProperties::PropertyType)(CSProperties::MATERIAL | CSProperties::METAL));
	double hmin = std::numeric_limits<double>::max();
	for (int n=0; n<3; ++n)
		for (size_t i=0; i+1<m_N[n]; ++i)
			hmin = std::min(hmin, m_Lines[n][i+1]-m_Lines[n][i]);
	std::set<CSProperties*> want(props.begin(), props.end()), failed;
	std::vector<double> V;          // one primitive at a time, a fine one may have millions of triangles
	std::vector<unsigned int> T;
	for (CSPrimitives* p : prims)
	{
		Prim P;
		P.prim = p;
		P.prop = p->GetProperty();
		P.dim = p->GetDimension();     // also evaluated here, before the threads read it
		P.snapped = want.count(P.prop)>0;
		P.curve = P.snapped && AddSegments(p);
		P.hasTri = false;
		P.t0 = P.t1 = m_T.size()/3;
		if (!P.curve && ((P.dim==3) || (P.snapped && (P.dim==2))))
		{
			V.clear();
			T.clear();
			if (p->GetTriangles(V, T, hmin/10))
			{
				AddCrossable(V, T);
				m_NumTriangles += T.size()/3;
				P.hasTri = true;
				P.t1 = m_T.size()/3;
			}
			else
			{
				if (P.snapped)
					failed.insert(P.prop);
				std::cerr << "SurfaceSnap: Warning: primitive " << p->GetID() << " (" << p->GetTypeName() << ") of \"" << P.prop->GetName()
					 << "\" has no surface to snap; " << (P.snapped ? "its property is meshed as before" : "seamless metal does not see where it begins") << std::endl;
			}
		}
		m_Prims.push_back(P);
	}
	for (Prim& P : m_Prims)
		if (failed.count(P.prop))
			P.snapped = false;
	m_Segments.erase(std::remove_if(m_Segments.begin(), m_Segments.end(), [&](const Segment& seg) {
		return !m_Prims[seg.prim].snapped;
	}), m_Segments.end());

	double big = 0;
	for (int n=0; n<3; ++n)
		big = std::max({big, std::fabs(m_Lines[n].front()), std::fabs(m_Lines[n].back())});
	for (double x : m_V)
		big = std::max(big, std::fabs(x));
	m_Tol = 1e-12*big;

	// per triangle: its primitive, normal and the exact signs of the normal
	size_t nt = m_T.size()/3;
	m_TriPrim.resize(nt);
	m_TriN.resize(3*nt);
	m_TriNS.resize(3*nt);
	for (size_t p=0; p<m_Prims.size(); ++p)
		for (size_t t=m_Prims[p].t0; t<m_Prims[p].t1; ++t)
			m_TriPrim[t] = (unsigned int)p;
	for (size_t t=0; t<nt; ++t)
	{
		const double* A = &m_V[3*m_T[3*t]];
		const double* B = &m_V[3*m_T[3*t+1]];
		const double* C = &m_V[3*m_T[3*t+2]];
		double ab[3] = {B[0]-A[0], B[1]-A[1], B[2]-A[2]};
		double ac[3] = {C[0]-A[0], C[1]-A[1], C[2]-A[2]};
		m_TriN[3*t]   = ab[1]*ac[2]-ab[2]*ac[1];
		m_TriN[3*t+1] = ab[2]*ac[0]-ab[0]*ac[2];
		m_TriN[3*t+2] = ab[0]*ac[1]-ab[1]*ac[0];
		m_TriNS[3*t]   = (int8_t)Orient2D(A[1], A[2], B[1], B[2], C[1], C[2]);
		m_TriNS[3*t+1] = (int8_t)Orient2D(A[2], A[0], B[2], B[0], C[2], C[0]);
		m_TriNS[3*t+2] = (int8_t)Orient2D(A[0], A[1], B[0], B[1], C[0], C[1]);
	}
	return failed.size()<want.size();
}

void SurfaceSnap::AddCrossable(const std::vector<double>& V, const std::vector<unsigned int>& T)
{
	const unsigned int none = std::numeric_limits<unsigned int>::max();
	std::vector<unsigned int> id(V.size()/3, none);
	for (size_t t=0; t<T.size(); t+=3)
	{
		// a line along an axis needs a cell centre within the extent along both others
		int num = 0;
		for (int n=0; n<3; ++n)
		{
			double x[3] = {V[3*(size_t)T[t]+n], V[3*(size_t)T[t+1]+n], V[3*(size_t)T[t+2]+n]};
			auto c = std::lower_bound(m_Centres[n].begin(), m_Centres[n].end(), std::min({x[0], x[1], x[2]}));
			num += (c!=m_Centres[n].end()) && (*c<=std::max({x[0], x[1], x[2]}));
		}
		if (num<2)
			continue;
		for (int k=0; k<3; ++k)
		{
			unsigned int v = T[t+k];
			if (id[v]==none)
			{
				id[v] = (unsigned int)(m_V.size()/3);
				m_V.insert(m_V.end(), V.begin()+3*(size_t)v, V.begin()+3*(size_t)v+3);
			}
			m_T.push_back(id[v]);
		}
	}
}

// --- 2. Where the lines through the cell centres cross the triangles ---

namespace
{
// For a crossing exactly at a point on its line: < 0 if, under the shift eps*(1, d, d^2), the
// crossing comes before the point. ns: the exact signs of the normal of the triangle, ns[axis] != 0.
// The shift of the crossing minus that of the point has the terms (order 1, d, d^2):
// x-line (-1, ..), y-line (-nx/ny, -1, ..), z-line (-nx/nz, -ny/nz, -1).
int TieSign(const int8_t* ns, int axis)
{
	int sx = ns[0], sy = ns[1], sz = ns[2];
	if (axis==0)
		return -1;
	if (axis==1)
		return (sx!=0) ? -sx*sy : -1;
	return (sx!=0) ? -sx*sz : ((sy!=0) ? -sy*sz : -1);
}
}

void SurfaceSnap::Rasterize(int axis, const std::vector<unsigned int>& tris, std::vector<std::pair<size_t,Crossing> >& found) const
{
	int u = (axis+1)%3, v = (axis+2)%3;
	const std::vector<double>& U = m_Centres[u];
	const std::vector<double>& V = m_Centres[v];
	size_t nV = V.size();
	bool primary_u = u<v;    // the dominant transverse shift: x before y before z
	found.clear();
	for (unsigned int t : tris)
	{
		int na = m_TriNS[3*t+axis];
		if (na==0)
			continue;
		unsigned int id[3] = {m_T[3*t], m_T[3*t+1], m_T[3*t+2]};
		if (na<0)
			std::swap(id[1], id[2]);    // counter-clockwise in (u, v)
		double pu[3], pv[3], pw[3];
		for (int k=0; k<3; ++k)
		{
			pu[k] = m_V[3*id[k]+u];
			pv[k] = m_V[3*id[k]+v];
			pw[k] = m_V[3*id[k]+axis];
		}
		size_t iu0 = std::lower_bound(U.begin(), U.end(), std::min({pu[0], pu[1], pu[2]})) - U.begin();
		size_t iu1 = std::upper_bound(U.begin(), U.end(), std::max({pu[0], pu[1], pu[2]})) - U.begin();
		size_t iv0 = std::lower_bound(V.begin(), V.end(), std::min({pv[0], pv[1], pv[2]})) - V.begin();
		size_t iv1 = std::upper_bound(V.begin(), V.end(), std::max({pv[0], pv[1], pv[2]})) - V.begin();
		bool flat = (pw[0]==pw[1]) && (pw[1]==pw[2]);
		for (size_t iu=iu0; iu<iu1; ++iu)
			for (size_t iv=iv0; iv<iv1; ++iv)
			{
				double qu = U[iu], qv = V[iv];
				bool inside = true;
				double e[3];
				for (int k=0; k<3 && inside; ++k)
				{
					int i = (k+1)%3, j = (k+2)%3;          // the edge opposite vertex k
					int o = Orient2D(pu[i], pv[i], pu[j], pv[j], qu, qv);
					double du = pu[j]-pu[i], dv = pv[j]-pv[i];
					bool owned = primary_u ? ((dv<0) || ((dv==0) && (du>0))) : ((du>0) || ((du==0) && (dv<0)));
					inside = (o>0) || ((o==0) && owned);
					e[k] = du*(qv-pv[i]) - dv*(qu-pu[i]);
				}
				if (!inside)
					continue;
				Crossing c;
				double s = e[0]+e[1]+e[2];
				c.w = flat ? pw[0] : ((s!=0) ? (e[0]*pw[0]+e[1]*pw[1]+e[2]*pw[2])/s : pw[0]);
				c.tri = t;
				c.fc = 0;
				found.push_back(std::make_pair(iu*nV+iv, c));
			}
	}
}

bool SurfaceSnap::Before(int axis, const Crossing& c, double pu, double pv, double q) const
{
	int u = (axis+1)%3, v = (axis+2)%3;
	const unsigned int* t = &m_T[3*c.tri];
	double P[3];
	P[axis] = q;
	P[u] = pu;
	P[v] = pv;
	// n.(P-A) = -Orient3D(A,B,C,P) = n_a (q - w)
	int s = -Orient3D(&m_V[3*t[0]], &m_V[3*t[1]], &m_V[3*t[2]], P)*m_TriNS[3*c.tri+axis];
	if (s>0)
		return true;
	if (s<0)
		return false;
	return TieSign(&m_TriNS[3*c.tri], axis)<0;
}

unsigned int SurfaceSnap::FirstAfter(int axis, const Crossing& c, double pu, double pv) const
{
	const std::vector<double>& Q = m_Centres[axis];
	size_t n = Q.size();
	size_t j0 = std::lower_bound(Q.begin(), Q.end(), c.w) - Q.begin();
	bool b_lo = (j0>0) ? Before(axis, c, pu, pv, Q[j0-1]) : false;
	bool b_hi = (j0<n) ? Before(axis, c, pu, pv, Q[j0]) : true;
	size_t first = b_lo ? j0-1 : (b_hi ? j0 : j0+1);
	// the float position may be off for a sliver: check, else search exactly
	bool ok = ((first==0) || !Before(axis, c, pu, pv, Q[first-1])) && ((first>=n) || Before(axis, c, pu, pv, Q[first]));
	if (!ok)
	{
		size_t lo = 0, hi = n;
		while (lo<hi)
		{
			size_t mid = (lo+hi)/2;
			if (Before(axis, c, pu, pv, Q[mid]))
				hi = mid;
			else
				lo = mid+1;
		}
		first = lo;
	}
	return (unsigned int)first;
}

double SurfaceSnap::TolAlong(int axis, unsigned int tri) const
{
	const double* n = &m_TriN[3*(size_t)tri];
	return m_Tol*std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2])/std::fabs(n[axis]);
}

// --- 3. Solids: cells and faces ---

namespace
{
// the winding number of the solids a line has crossed, by primitive
typedef std::vector<std::pair<unsigned int,int> > Winding;
const unsigned int NO_PRIM = std::numeric_limits<unsigned int>::max();

void AddWinding(Winding& wind, unsigned int prim, int dw)
{
	for (auto& w : wind)
		if (w.first==prim)
		{
			w.second += dw;
			return;
		}
	wind.push_back(std::make_pair(prim, dw));
}

// the first solid by priority around, or NO_PRIM
unsigned int FirstAround(const Winding& wind)
{
	unsigned int best = NO_PRIM;
	for (const auto& w : wind)
		if (w.second>0)
			best = std::min(best, w.first);
	return best;
}
}

void SurfaceSnap::SnapSolids()
{
	std::vector<unsigned int> solid;
	for (const Prim& P : m_Prims)
		if ((P.dim==3) && P.hasTri)
			for (size_t t=P.t0; t<P.t1; ++t)
				solid.push_back((unsigned int)t);
	for (int axis=0; axis<3; ++axis)
	{
		std::vector<size_t>& offset = m_Offset[axis];
		std::vector<Crossing>& cross = m_Cross[axis];
		std::vector<std::pair<size_t,Crossing> > found;
		Rasterize(axis, solid, found);
		// by line (counting sort)
		size_t nlines = m_Centres[(axis+1)%3].size()*m_Centres[(axis+2)%3].size();
		offset.assign(nlines+1, 0);
		for (const auto& f : found)
			++offset[f.first+1];
		for (size_t l=0; l<nlines; ++l)
			offset[l+1] += offset[l];
		cross.resize(found.size());
		std::vector<size_t> pos(offset.begin(), offset.end()-1);
		for (const auto& f : found)
			cross[pos[f.first]++] = f.second;
		ParallelForEach(offset.size()-1, m_NumThreads, [&](unsigned int, size_t line) {
			ScanLine(axis, line, cross.data()+offset[line], offset[line+1]-offset[line]);
		});
	}
}

// One line through the centres (o) of a row of cells. The crossings with the surfaces of the solids say
// where it is in metal (#):
//
//   cell:        0       1       2       3       4       5
//            |---o---|---o---|---o---|---o---|---o---|---o---|
//   metal:             ###################         ##
//   result:      -     metal   metal   metal     -   |   -
//                                                    face
//
// Metal that covers centres makes these cells metal. Metal between two centres makes the face between them metal.
void SurfaceSnap::ScanLine(int axis, size_t line, Crossing* cross, size_t nc)
{
	// a line that crosses no surface is outside every solid
	if (nc==0)
		return;
	int u = (axis+1)%3, v = (axis+2)%3;
	size_t nV = m_Centres[v].size();
	size_t iu = line/nV, iv = line%nV;

	for (size_t i=0; i<nc; ++i)
		cross[i].fc = FirstAfter(axis, cross[i], m_Centres[u][iu], m_Centres[v][iv]);
	std::sort(cross, cross+nc, [](const Crossing& x, const Crossing& y) {
		return (x.fc<y.fc) || ((x.fc==y.fc) && (x.w<y.w));
	});
	// groups of crossings at the same place
	std::vector<size_t> gs;
	for (size_t i=0; i<nc; ++i)
		if ((i==0) || (cross[i].fc!=cross[i-1].fc) || (cross[i].w!=cross[i-1].w))
			gs.push_back(i);
	size_t G = gs.size();
	gs.push_back(nc);
	// between the groups: the winding number of every solid from the orientation of its crossings;
	// of the solids around, the first by priority wins (as GetPropertyByCoordPriority())
	std::vector<unsigned int> cond(G, NO_PRIM);   // the conductor between group g and g+1 (the last one: after all)
	Winding wind;
	for (size_t g=0; g<G; ++g)
	{
		for (size_t i=gs[g]; i<gs[g+1]; ++i)      // entering: the normal points against the line
			AddWinding(wind, m_TriPrim[cross[i].tri], -m_TriNS[3*(size_t)cross[i].tri+axis]);
		unsigned int best = FirstAround(wind);
		if ((best!=NO_PRIM) && m_Prims[best].snapped)
			cond[g] = best;
	}

	// the runs of conductor
	for (size_t s=0; s<G; ++s)
	{
		if (cond[s]==NO_PRIM)
			continue;
		size_t e = s;
		while ((e<G) && (cond[e]!=NO_PRIM))
			++e;
		if (e==G)
			break;      // not closed
		const Crossing& cs = cross[gs[s]];
		const Crossing& ce = cross[gs[e]];
		bool found = !IsSliver(axis, cross, gs, s, e);
		if (found && (cs.fc==ce.fc))
			found = SetFace(axis, line, cs.fc, cs.w, ce.w);       // no centre in it: both sides at the same mesh plane
		else if (found && (axis==2))      // every centre is on one line along z, that one decides
			for (size_t j=cs.fc; j<ce.fc; ++j)
			{
				size_t idx[3] = {iu, iv, j};
				m_Cells.Set(m_Cells.Index(idx));
			}
		for (; s<e; ++s)
			if (found && !m_Found.Get(cond[s]))
				m_Found.Set(cond[s]);
	}
}

bool SurfaceSnap::IsSliver(int axis, const Crossing* cross, const std::vector<size_t>& gs, size_t s, size_t e) const
{
	if (cross[gs[e]].w-cross[gs[s]].w>TolAlong(axis, cross[gs[s]].tri))
		return false;
	// a primitive may be that thin itself
	for (size_t i=gs[s]; i<gs[s+1]; ++i)
		for (size_t j=gs[e]; j<gs[e+1]; ++j)
			if (m_TriPrim[cross[i].tri]==m_TriPrim[cross[j].tri])
				return false;
	return true;
}

size_t SurfaceSnap::FaceIndex(int axis, size_t line, unsigned int fc) const
{
	size_t nV = m_Centres[(axis+2)%3].size();
	size_t idx[3];
	idx[axis] = fc;
	idx[(axis+1)%3] = line/nV;
	idx[(axis+2)%3] = line%nV;
	return m_Faces[axis].Index(idx);
}

bool SurfaceSnap::SetFace(int axis, size_t line, unsigned int fc, double ws, double we)
{
	// the first and the last half cell end at the border of the mesh
	if ((we<m_Lines[axis].front()) || (ws>m_Lines[axis].back()))
		return false;
	m_Faces[axis].Set(FaceIndex(axis, line, fc));
	return true;
}

// --- 4. Sheets: faces ---

void SurfaceSnap::ForSheetFaces(const Prim& sheet, const std::function<void(int axis, size_t line, const Crossing& c)>& func) const
{
	std::vector<unsigned int> tris;
	for (size_t t=sheet.t0; t<sheet.t1; ++t)
		tris.push_back((unsigned int)t);
	for (int axis=0; axis<3; ++axis)
	{
		const std::vector<double>& U = m_Centres[(axis+1)%3];
		const std::vector<double>& V = m_Centres[(axis+2)%3];
		std::vector<std::pair<size_t,Crossing> > found, wins;
		Rasterize(axis, tris, found);
		// the crossings that win, by the line and the pair of centres they are between
		for (auto& f : found)
			if (SheetWins(axis, f.first, f.second))
			{
				f.second.fc = FirstAfter(axis, f.second, U[f.first/V.size()], V[f.first%V.size()]);
				wins.push_back(f);
			}
		auto key = [](const std::pair<size_t,Crossing>& f) {return std::make_pair(f.first, f.second.fc);};
		std::sort(wins.begin(), wins.end(), [&](const std::pair<size_t,Crossing>& x, const std::pair<size_t,Crossing>& y) {return key(x)<key(y);});
		for (size_t i=0, j=0; i<wins.size(); i=j)
		{
			while ((j<wins.size()) && (key(wins[j])==key(wins[i])))
				++j;
			if ((j-i)%2)
				func(axis, wins[i].first, wins[i].second);
		}
	}
}

bool SurfaceSnap::SheetWins(int axis, size_t line, const Crossing& c) const
{
	unsigned int sheet = m_TriPrim[c.tri];
	double tol = TolAlong(axis, c.tri);
	Winding before, after;
	for (size_t i=m_Offset[axis][line]; i<m_Offset[axis][line+1]; ++i)
	{
		const Crossing& sc = m_Cross[axis][i];
		unsigned int p = m_TriPrim[sc.tri];
		if ((p>sheet) || (sc.w>c.w+tol))
			continue;
		int dw = -m_TriNS[3*(size_t)sc.tri+axis];
		AddWinding(after, p, dw);
		if (sc.w<c.w-tol)
			AddWinding(before, p, dw);
	}
	return (FirstAround(before)==NO_PRIM) || (FirstAround(after)==NO_PRIM);
}

// --- 5. What the operator asks ---

bool SurfaceSnap::CellInside(const size_t i[3]) const
{
	for (int n=0; n<3; ++n)
		if (i[n]>=m_Cells.m_Dims[n])
			return false;
	return m_Cells.Get(m_Cells.Index(i));
}

bool SurfaceSnap::ExtraFace(int axis, const size_t i[3]) const
{
	for (int n=0; n<3; ++n)
		if (i[n]>=m_Faces[axis].m_Dims[n])
			return false;
	return m_Faces[axis].Get(m_Faces[axis].Index(i));
}

bool SurfaceSnap::SurfaceFace(int axis, const size_t i[3]) const
{
	size_t below[3] = {i[0], i[1], i[2]};
	--below[axis];
	return (CellInside(below)!=CellInside(i)) || ExtraFace(axis, i);
}

bool SurfaceSnap::IsConductorEdge(int n, const unsigned int pos[3]) const
{
	if ((n<0) || (n>2) || (pos[n]+1>=m_N[n]))
		return false;
	int n1 = (n+1)%3, n2 = (n+2)%3;
	// the four cells around the edge; an index of -1 wraps to a huge value: outside
	bool c[2][2];
	for (int s1=0; s1<2; ++s1)
		for (int s2=0; s2<2; ++s2)
		{
			size_t i[3];
			i[n] = pos[n];
			i[n1] = (size_t)pos[n1]+s1-1;
			i[n2] = (size_t)pos[n2]+s2-1;
			c[s1][s2] = CellInside(i);
		}
	if (c[0][0] && c[0][1] && c[1][0] && c[1][1])
		return true;
	for (int s=0; s<2; ++s)
	{
		// the face normal to n1 at the node pos[n1], and the one normal to n2 at pos[n2]
		if ((c[0][s]!=c[1][s]) || (c[s][0]!=c[s][1]))
			return true;
		size_t i[3];
		i[n] = pos[n];
		i[n1] = pos[n1];
		i[n2] = (size_t)pos[n2]+s-1;
		if (ExtraFace(n1, i))
			return true;
		i[n1] = (size_t)pos[n1]+s-1;
		i[n2] = pos[n2];
		if (ExtraFace(n2, i))
			return true;
	}
	return false;
}

unsigned int SurfaceSnap::FirstConductor(int axis, size_t line, unsigned int fc, bool face) const
{
	// as ScanLine(), which left the crossings sorted
	unsigned int first = NO_PRIM;
	Winding wind;
	for (size_t i=m_Offset[axis][line]; i<m_Offset[axis][line+1]; ++i)
	{
		const Crossing& c = m_Cross[axis][i];
		if (c.fc>fc)
			break;
		AddWinding(wind, m_TriPrim[c.tri], -m_TriNS[3*(size_t)c.tri+axis]);
		bool last = (i+1==m_Offset[axis][line+1]) || (m_Cross[axis][i+1].fc!=c.fc) || (m_Cross[axis][i+1].w!=c.w);
		if (!face || !last || (c.fc!=fc))
			continue;
		unsigned int best = FirstAround(wind);
		if ((best!=NO_PRIM) && m_Prims[best].snapped)
			first = std::min(first, best);
	}
	if (!face)
	{
		first = FirstAround(wind);
		if ((first!=NO_PRIM) && !m_Prims[first].snapped)
			first = NO_PRIM;
	}
	return first;
}

std::vector<int> SurfaceSnap::GetPriorities(const std::vector<Edge>& edges) const
{
	std::vector<unsigned int> first(edges.size(), NO_PRIM);
	std::unordered_map<size_t, std::vector<size_t> > faces[3];     // the faces of metal without a cell centre in it
	for (size_t k=0; k<edges.size(); ++k)
	{
		const Edge& e = edges[k];
		int n1 = (e.n+1)%3, n2 = (e.n+2)%3;
		for (int s1=0; s1<2; ++s1)
			for (int s2=0; s2<2; ++s2)
			{
				size_t i[3];
				i[e.n] = e.pos[e.n];
				i[n1] = (size_t)e.pos[n1]+s1-1;
				i[n2] = (size_t)e.pos[n2]+s2-1;
				if (CellInside(i))
					first[k] = std::min(first[k], FirstConductor(2, i[0]*m_Centres[1].size()+i[1], (unsigned int)i[2], false));
			}
		for (int s=0; s<4; ++s)
		{
			int axis = (s<2) ? n1 : n2, b = (s<2) ? n2 : n1;
			size_t i[3];
			i[e.n] = e.pos[e.n];
			i[axis] = e.pos[axis];
			i[b] = (size_t)e.pos[b]+s%2-1;
			if (!ExtraFace(axis, i))
				continue;
			size_t line = i[(axis+1)%3]*m_Centres[(axis+2)%3].size() + i[(axis+2)%3];
			first[k] = std::min(first[k], FirstConductor(axis, line, (unsigned int)i[axis], true));
			faces[axis][m_Faces[axis].Index(i)].push_back(k);
		}
	}
	if (!faces[0].empty() || !faces[1].empty() || !faces[2].empty())
		for (const Prim& P : m_Prims)
			if (P.snapped && (P.dim==2) && P.hasTri)
				ForSheetFaces(P, [&](int axis, size_t line, const Crossing& c) {
					if (faces[axis].empty() || (c.fc>=m_N[axis]))
						return;
					auto f = faces[axis].find(FaceIndex(axis, line, c.fc));
					if (f!=faces[axis].end())
						for (size_t k : f->second)
							first[k] = std::min(first[k], m_TriPrim[c.tri]);
				});
	std::vector<int> prio(edges.size(), std::numeric_limits<int>::max());
	for (size_t k=0; k<edges.size(); ++k)
		if (first[k]!=NO_PRIM)
			prio[k] = m_Prims[first[k]].prim->GetPriority();
	return prio;
}

void SurfaceSnap::ShowStat(std::ostream& ostr) const
{
	ostr << " Seamless metal: " << m_NumTriangles << " triangles, " << m_Cells.Count() << " cells inside, "
		 << m_NumThinFaces << " faces of metal between two cell centres, " << m_NumSheetFaces << " sheet faces, "
		 << m_Segments.size() << " thin lines" << std::endl;
}

// --- Boxes, cylinders and wires thinner than a cell: their centre line ---

namespace
{
double Length(const double v[3])
{
	return std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
}

// out: across a and b with the length len; if b is (nearly) parallel to a, across a only
void Across(const double a[3], const double b[3], double len, double out[3])
{
	double e[3] = {b[0], b[1], b[2]};
	for (int pass=0; pass<2; ++pass)
	{
		for (int n=0; n<3; ++n)
			out[n] = a[(n+1)%3]*e[(n+2)%3] - a[(n+2)%3]*e[(n+1)%3];
		if (Length(out)>1e-6*Length(a)*Length(e))
			break;
		int m = 0;     // the axis a is the least along
		for (int n=1; n<3; ++n)
			if (std::fabs(a[n])<std::fabs(a[m]))
				m = n;
		for (int n=0; n<3; ++n)
			e[n] = (n==m);
	}
	double f = len/Length(out);
	for (int n=0; n<3; ++n)
		out[n] *= f;
}
}

bool SurfaceSnap::IsThin(const double p0[3], const double p1[3], const double width[3]) const
{
	for (int n=0; n<3; ++n)
	{
		double lo = std::min(p0[n], p1[n])-width[n]/2, hi = std::max(p0[n], p1[n])+width[n]/2;
		for (size_t i=0; i+1<m_N[n]; ++i)
			if ((m_Lines[n][i]<=hi) && (m_Lines[n][i+1]>=lo) && (width[n]>=(1-1e-6)*(m_Lines[n][i+1]-m_Lines[n][i])))
				return false;
	}
	return true;
}

bool SurfaceSnap::AddSegments(CSPrimitives* prim)
{
	std::vector<Segment> segs;
	auto global = [&](const double* in, double* out) {
		if (prim->HasTransform())
			prim->GetTransform()->Transform(in, out);
		else
			std::copy(in, in+3, out);
	};
	double tiny = 1e-9*std::max({m_Lines[0].back()-m_Lines[0].front(), m_Lines[1].back()-m_Lines[1].front(), m_Lines[2].back()-m_Lines[2].front()});

	if (CSPrimBox* box = prim->ToBox())
	{
		CoordinateSystem cs = box->GetCoordinateSystem();
		if ((cs==UNDEFINED_CS) ? (box->GetCoordInputType()!=CARTESIAN) : (cs!=CARTESIAN))
			return false;
		double c[3], C[3], h[3][3];     // the centre and from there to the three sides
		for (int n=0; n<3; ++n)
			c[n] = (box->GetCoord(2*n)+box->GetCoord(2*n+1))/2;
		global(c, C);
		for (int k=0; k<3; ++k)
		{
			double q[3] = {c[0], c[1], c[2]};
			q[k] = box->GetCoord(2*k+1);
			global(q, h[k]);
			for (int n=0; n<3; ++n)
				h[k][n] -= C[n];
		}
		int l = 0;
		for (int k=1; k<3; ++k)
			if (Length(h[k])>Length(h[l]))
				l = k;
		if (Length(h[l])<=tiny)
			return false;
		const double* s0 = h[(l+1)%3];
		const double* s1 = h[(l+2)%3];
		Segment seg;
		double width[3], all[3];
		for (int n=0; n<3; ++n)
		{
			seg.p[0][n] = C[n]-h[l][n];
			seg.p[1][n] = C[n]+h[l][n];
			width[n] = 2*(std::fabs(s0[n])+std::fabs(s1[n]));
			all[n] = width[n]+2*std::fabs(h[l][n]);
		}
		// smaller than a cell along its length as well: a pad, not a line
		if (!IsThin(seg.p[0], seg.p[1], width) || IsThin(C, C, all))
			return false;
		bool flat = Length(s0)<=tiny;
		Across(h[l], flat ? s1 : s0, std::max(Length(flat ? s0 : s1), tiny), seg.side[0]);
		Across(h[l], seg.side[0], std::max(Length(flat ? s1 : s0), tiny), seg.side[1]);
		segs.push_back(seg);
	}
	else
	{
		CSPrimCylinder* cyl = prim->ToCylinder();
		CSPrimWire* wire = prim->ToWire();
		if (!cyl && !wire)
			return false;
		double r = cyl ? cyl->GetRadius() : wire->GetWireRadius();
		size_t num = cyl ? 2 : wire->GetNumberOfPoints();
		std::vector<double> pts(3*num);
		for (size_t i=0; i<num; ++i)
			if (wire)
				wire->GetPoint(i, &pts[3*i], CARTESIAN, false);
			else
				std::copy_n((i ? cyl->GetAxisStopCoord() : cyl->GetAxisStartCoord())->GetCartesianCoords(), 3, &pts[3*i]);
		for (size_t i=0; i+1<num; ++i)
		{
			const double* p0 = &pts[3*i];
			const double* p1 = &pts[3*i+3];
			double d[3] = {p1[0]-p0[0], p1[1]-p0[1], p1[2]-p0[2]};
			if (Length(d)<=tiny)
				continue;
			Segment seg;
			double s[2][3], width[3];
			Across(d, d, std::max(r, tiny), s[0]);
			Across(d, s[0], std::max(r, tiny), s[1]);
			global(p0, seg.p[0]);
			global(p1, seg.p[1]);
			for (int k=0; k<2; ++k)
			{
				double q[3] = {p0[0]+s[k][0], p0[1]+s[k][1], p0[2]+s[k][2]};
				global(q, seg.side[k]);
				for (int n=0; n<3; ++n)
					seg.side[k][n] -= seg.p[0][n];
			}
			for (int n=0; n<3; ++n)
				width[n] = 2*std::hypot(seg.side[0][n], seg.side[1][n]);
			if (!IsThin(seg.p[0], seg.p[1], width))
				return false;
			segs.push_back(seg);
		}
	}
	for (Segment& seg : segs)
		seg.prim = (unsigned int)m_Prims.size();
	m_Segments.insert(m_Segments.end(), segs.begin(), segs.end());
	return !segs.empty();
}

bool SurfaceSnap::SegmentWins(const Segment& seg, const double pos[3]) const
{
	double len2 = 0, t = 0, d[3];
	for (int n=0; n<3; ++n)
	{
		d[n] = seg.p[1][n]-seg.p[0][n];
		len2 += d[n]*d[n];
		t += d[n]*(pos[n]-seg.p[0][n]);
	}
	t = std::min(std::max(t/len2, 1e-6), 1-1e-6);     // not on an end, it may touch the next body
	for (int k=0; k<4; ++k)
	{
		double q[3];     // just inside the surface
		for (int n=0; n<3; ++n)
			q[n] = seg.p[0][n] + t*d[n] + ((k&1) ? 0.99 : -0.99)*seg.side[k/2][n];
		unsigned int first = 0;
		while ((first<seg.prim) && !((m_Prims[first].dim==3) && m_Prims[first].prim->IsInside(q)))
			++first;
		if ((first==seg.prim) || (m_Prims[first].prop->GetType()==CSProperties::METAL))
			return true;
	}
	return false;
}
