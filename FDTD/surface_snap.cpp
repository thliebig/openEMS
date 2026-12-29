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
#include "tools/constants.h"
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
#include <mutex>
#include <unordered_map>

namespace
{
const unsigned int NO_PRIM = std::numeric_limits<unsigned int>::max() >> 1;      // comes after all others
const double INF = std::numeric_limits<double>::infinity();

// The lines along an axis lie in planes: those along x and z in the planes across y, those along y in the planes
// across z. On a cylindrical mesh the planes across alpha hold the rays and the lines along z, those across z the circles.
int PlaneAxis(int axis)
{
	return (axis==1) ? 2 : 1;
}
}

// Where a line passes the surface of a primitive
struct SurfaceSnap::Crossing
{
	size_t line;
	double w;                // the position along the line
	unsigned int prim : 31;
	unsigned int in : 1;     // into the body
	Tilt tilt;
};

// The solids around a point
struct SurfaceSnap::Winding
{
	std::vector<std::pair<unsigned int,int> > num;      // how often the point is inside, by primitive

	bool Has(unsigned int prim) const
	{
		return std::any_of(num.begin(), num.end(), [&](const std::pair<unsigned int,int>& x) {return x.first==prim;});
	}
	void Add(unsigned int prim, int n)
	{
		auto w = std::find_if(num.begin(), num.end(), [&](const std::pair<unsigned int,int>& x) {return x.first==prim;});
		if (w==num.end())
			num.push_back(std::make_pair(prim, n));
		else if ((w->second+=n)==0)
			num.erase(w);
	}
	// the one that wins, or NO_PRIM
	unsigned int First() const
	{
		unsigned int first = NO_PRIM;
		for (const auto& w : num)
			if (w.second>0)
				first = std::min(first, w.first);
		return first;
	}
};

SurfaceSnap::SurfaceSnap(ContinuousStructure* csx, const std::vector<double> lines[3], unsigned int numThreads, CoordinateSystem mesh, bool closedAlpha)
{
	m_CSX = csx;
	m_NumThreads = std::max(1u, numThreads);
	m_Cyl = mesh==CYLINDRICAL;
	m_Closed = m_Cyl && closedAlpha;
	m_Axis = m_Cyl && (lines[0].front()<=0);
	const double off[3] = {1e-6, 3e-8, 1e-9};      // graded: no plane with a simple slope goes through many centres
	for (int n=0; n<3; ++n)
	{
		m_Lines[n] = lines[n];
		double cell = INF;
		for (size_t i=0; i+1<lines[n].size(); ++i)
		{
			double d = lines[n][i+1]-lines[n][i];
			cell = std::min(cell, d);
			m_Centres[n].push_back(lines[n][i]+(0.5+off[n])*d);
		}
		m_Tol[n] = 1e-8*cell;
		// the cells get narrow at the axis, that is no reason for more triangles
		m_Cell = std::min(m_Cell, cell*((m_Cyl && (n==1)) ? m_Lines[0].back()/10 : 1));
	}
}

void SurfaceSnap::Run(const std::vector<CSPrimitives*>& prims, bool surfaces,
					  const std::vector<CSPrimitives*>& others)
{
	m_WantSurfaces = surfaces;
	CollectPrimitives(prims, others);
	for (int axis=0; axis<3; ++axis)
	{
		size_t num = 1;
		for (int n=0; n<3; ++n)
			num *= m_Centres[n].size()+(n==axis);
		m_Faces[axis] = std::vector<std::atomic<uint64_t> >(num/64+1);
	}
	std::vector<std::atomic<bool> > found(m_Prims.size());
	std::mutex mutex;
	Scan([&](int axis, const size_t i[3], const std::vector<Piece>& pieces) {
		ForFaces(axis, i, pieces, [&](size_t face, unsigned int prim) {
			m_Faces[axis][face>>6].fetch_or(uint64_t(1)<<(face&63), std::memory_order_relaxed);
			found[prim].store(true, std::memory_order_relaxed);
		});
		if (!m_WantSurfaces)
			return;
		std::vector<OpenFace> open;
		AddOpenFaces(axis, i, pieces, open);
		std::lock_guard<std::mutex> lock(mutex);
		m_Open[axis].insert(m_Open[axis].end(), open.begin(), open.end());
	});
	for (std::vector<OpenFace>& open : m_Open)
		std::sort(open.begin(), open.end(), [](const OpenFace& x, const OpenFace& y) {return x.face<y.face;});
	for (size_t p=0; p<m_Prims.size(); ++p)
	{
		if (found[p])
			m_Prims[p].prim->SetPrimitiveUsed(true);
		if (m_Prims[p].curve || found[p])
			m_Snapped.insert(m_Prims[p].prim);
		else if (m_Prims[p].snapped)
			m_EdgePrims = true;
	}
}

// --- The triangles of the primitives ---

void SurfaceSnap::CollectPrimitives(const std::vector<CSPrimitives*>& prims,
									const std::vector<CSPrimitives*>& others)
{
	const std::set<CSPrimitives*> want(prims.begin(), prims.end()), other(others.begin(), others.end());
	std::vector<double> V;          // one primitive at a time, a fine one may have millions of triangles
	std::vector<unsigned int> T;
	std::vector<CSPrimitives*> layers;      // so far
	const std::vector<CSPrimitives*> noSheets;      // for a body or a wire
	for (CSPrimitives* p : m_CSX->GetAllPrimitives(true, (CSProperties::PropertyType)(CSProperties::MATERIAL | CSProperties::METAL)))
	{
		const int dim = p->GetDimension();     // also evaluated here, before the threads read it
		Prim P = {p, p->GetProperty(), dim==3, (want.count(p)+other.count(p))>0, false,
				  (p->GetProperty()->GetType() & CSProperties::METAL)!=0, false, other.count(p)>0};
		P.layer = (dim==2) && (P.prop->GetType() & CSProperties::CONDUCTINGSHEET);
		P.curve = P.snapped && AddSegments(p, (dim==2) ? layers : noSheets);
		if (P.layer)
			layers.push_back(p);
		if (P.layer || (!P.curve && (P.solid || (P.snapped && (dim==2)))))
		{
			V.clear();
			T.clear();
			if (p->GetTriangles(V, T, m_Cell/10))
				AddCrossable((unsigned int)m_Prims.size(), V, T);
			else
				std::cerr << "SurfaceSnap: Warning: primitive " << p->GetID() << " (" << p->GetTypeName() << ") of \"" << P.prop->GetName()
					 << "\" has no surface to snap; " << (P.snapped ? "it is meshed by its edges" : "seamless metal does not see where it begins") << std::endl;
		}
		m_Prims.push_back(P);
	}
	if (m_Cyl)
		ShiftCentres(m_Cell/10);
}

void SurfaceSnap::AddCrossable(unsigned int prim, const std::vector<double>& V, const std::vector<unsigned int>& T)
{
	m_NumTriangles += T.size()/3;
	std::vector<unsigned int> id(V.size()/3, NO_PRIM);
	for (size_t t=0; t<T.size(); t+=3)
	{
		// a straight line along an axis needs a cell centre within the extent along both others
		int num = 0;
		for (int n=0; n<3; ++n)
		{
			auto x = std::minmax({V[3*(size_t)T[t]+n], V[3*(size_t)T[t+1]+n], V[3*(size_t)T[t+2]+n]});
			auto c = std::lower_bound(m_Centres[n].begin(), m_Centres[n].end(), x.first-m_Tol[n]);
			num += (c!=m_Centres[n].end()) && (*c<=x.second+m_Tol[n]);
		}
		if (!m_Cyl && (num<2))
			continue;
		for (int k=0; k<3; ++k)
		{
			unsigned int v = T[t+k];
			if (id[v]==NO_PRIM)
			{
				id[v] = (unsigned int)(m_V.size()/3);
				m_V.insert(m_V.end(), V.begin()+3*(size_t)v, V.begin()+3*(size_t)v+3);
			}
			m_T.push_back(id[v]);
		}
		m_TriPrim.push_back(prim);
	}
}

void SurfaceSnap::ShiftCentres(double tol)
{
	// A coaxial surface is a polygon here. A circle between its corners and the middle of its sides would cross it at
	// each of them: put the centres there outside of it.
	std::set<double> coaxial;
	for (size_t t=0; t<m_T.size(); t+=3)
	{
		double r[3];
		for (int k=0; k<3; ++k)
			r[k] = std::hypot(m_V[3*(size_t)m_T[t+k]], m_V[3*(size_t)m_T[t+k]+1]);
		auto e = std::minmax({r[0], r[1], r[2]});
		if (e.second-e.first<=m_Tol[0])
			coaxial.insert(e.second);
	}
	for (size_t i=0; i<m_Centres[0].size(); ++i)
	{
		double& r = m_Centres[0][i];
		const double most = 0.25*m_Lines[0][i]+0.75*m_Lines[0][i+1], off = 100*m_Tol[0];
		for (auto R=coaxial.lower_bound(r-off); (R!=coaxial.end()) && (*R-1.01*tol<r) && (*R<most); ++R)
			r = *R+off;
	}
}

// --- Where the lines through the cell centres cross the triangles ---

namespace
{
// Cut a triangle with the plane P[p]=c: the two ends of the cut, first the one on the edge that runs up through the plane.
// The two triangles at an edge get the same end on it, whatever the rounding: so of the crossings of a line with a closed
// surface as many go in as out.
bool Cut(const double P[3][3], int p, double c, double e[2][3])
{
	bool cut = false;
	for (int k=0; k<3; ++k)
	{
		const double *A = P[k], *B = P[(k+1)%3];
		const bool up = B[p]>c;
		if ((A[p]>c)==up)
			continue;
		if (!up)
			std::swap(A, B);
		const double t = (c-A[p])/(B[p]-A[p]);
		for (int n=0; n<3; ++n)
			e[up ? 0 : 1][n] = A[n]+t*(B[n]-A[n]);
		cut = true;
	}
	return cut;
}

// add(j, w, in) for the lines at Q[j] along q that cross the cut, w: where along the axis
template <typename Add>
void CrossLines(const double e[2][3], int axis, int q, const std::vector<double>& Q, Add add)
{
	const bool in = (e[0][q]>e[1][q]) != (axis==2);
	const double *lo = e[0], *hi = e[1];
	if (lo[q]>hi[q])
		std::swap(lo, hi);
	for (size_t j=std::lower_bound(Q.begin(), Q.end(), lo[q])-Q.begin(); (j<Q.size()) && (Q[j]<hi[q]); ++j)
		add(j, lo[axis]+(Q[j]-lo[q])/(hi[q]-lo[q])*(hi[axis]-lo[axis]), in);
}

// add(j, alpha, in) for the circles with the radius R[j] around the z axis that cross the cut
template <typename Add>
void CrossCircles(const double e[2][3], const std::vector<double>& R, Add add)
{
	const double d[2] = {e[1][0]-e[0][0], e[1][1]-e[0][1]}, len2 = d[0]*d[0]+d[1]*d[1];
	if (len2==0)
		return;
	const double foot = -(e[0][0]*d[0]+e[0][1]*d[1])/len2;     // where it is next to the axis, 0 to 1 is from end to end
	const double r[2] = {std::hypot(e[0][0], e[0][1]), std::hypot(e[1][0], e[1][1])};
	const double least = std::hypot(e[0][0]+foot*d[0], e[0][1]+foot*d[1]);
	const bool bend = (foot>0) && (foot<1);
	// the way to the axis and the way back out
	for (int out=0; out<2; ++out)
	{
		const double hi = r[out], lo = bend ? std::min(least, hi) : r[1-out];
		for (size_t j=std::lower_bound(R.begin(), R.end(), lo)-R.begin(); (j<R.size()) && (R[j]<hi); ++j)
		{
			double t = std::sqrt(std::max(0.0, (R[j]-least)*(R[j]+least)/len2));
			t = std::min(std::max(foot+(out ? t : -t), 0.0), 1.0);
			add(j, std::atan2(e[0][1]+t*d[1], e[0][0]+t*d[0]), out==0);
		}
	}
}
}

void SurfaceSnap::FindCrossings(int axis, size_t plane0, size_t plane1, std::vector<Crossing>& cross) const
{
	const int p = PlaneAxis(axis), q = 3-axis-p;
	const std::vector<double> &C = m_Centres[p], &Q = m_Centres[q];
	const bool half = m_Cyl && (p==1);      // the planes across alpha: each is turned to y=0, the lines are at x>0
	std::vector<double> cosine, sine;
	for (size_t i=plane0; half && (i<plane1); ++i)
	{
		cosine.push_back(std::cos(C[i]));
		sine.push_back(std::sin(C[i]));
	}
	const double begin = m_Cyl ? AlphaBegin() : 0;
	for (size_t t=0; t<m_TriPrim.size(); ++t)
	{
		double P[3][3];
		for (int k=0; k<3; ++k)
			std::copy_n(&m_V[3*(size_t)m_T[3*t+k]], 3, P[k]);
		size_t i0 = plane0, i1 = plane1;
		if (!half)
		{
			auto x = std::minmax({P[0][p], P[1][p], P[2][p]});
			i0 = std::lower_bound(C.begin()+plane0, C.begin()+plane1, x.first)-C.begin();
			i1 = std::lower_bound(C.begin()+i0, C.begin()+plane1, x.second)-C.begin();
		}
		double N[3] = {0, 0, 0};
		for (int n=0; m_WantSurfaces && (n<3); ++n)
			N[n] = (P[1][(n+1)%3]-P[0][(n+1)%3])*(P[2][(n+2)%3]-P[0][(n+2)%3]) - (P[1][(n+2)%3]-P[0][(n+2)%3])*(P[2][(n+1)%3]-P[0][(n+1)%3]);
		const bool round = m_Cyl && IsRound(P);
		// a surface around the z axis is where its corners are, the triangles are a bit inside, depending on where they begin
		const auto radius = std::minmax({std::hypot(P[0][0], P[0][1]), std::hypot(P[1][0], P[1][1]), std::hypot(P[2][0], P[2][1])});
		const bool coaxial = round && (axis==0) && (radius.second-radius.first<=m_Tol[0]);
		for (size_t i=i0; i<i1; ++i)
		{
			double e[2][3];
			if (half)
			{
				const double c = cosine[i-plane0], s = sine[i-plane0];
				double H[3][3];
				for (int k=0; k<3; ++k)
				{
					H[k][0] = c*P[k][0]+s*P[k][1];
					H[k][1] = c*P[k][1]-s*P[k][0];
					H[k][2] = P[k][2];
				}
				if (!Cut(H, 1, 0, e))
					continue;
			}
			else if (!Cut(P, p, C[i], e))
				continue;
			auto add = [&](size_t j, double w, bool in) {
				if (coaxial && (w>0))
					w = radius.second;
				if (!half || (axis==2) || (w>0))
					cross.push_back(Crossing{i*Q.size()+j, w, m_TriPrim[t], in,
											 m_WantSurfaces ? GetTilt(axis, N, round, half ? C[i] : w) : Tilt{1, 1}});
			};
			if (m_Cyl && (axis==1))
				CrossCircles(e, Q, [&](size_t j, double w, bool in) {add(j, w+2*PI*std::ceil((begin-w)/(2*PI)), in);});
			else
				CrossLines(e, axis, q, Q, add);
		}
	}
}

bool SurfaceSnap::IsRound(const double P[3][3]) const
{
	for (int k=0; k<3; ++k)
	{
		const double *A = P[k], *B = P[(k+1)%3];
		const double r = std::hypot(A[0], A[1]), mid = std::hypot(A[0]+B[0], A[1]+B[1])/2;
		// as close to a circle as the triangles of a round body are
		if ((std::fabs(A[2]-B[2])<=m_Tol[2]) && (std::fabs(r-std::hypot(B[0], B[1]))<=m_Tol[0]) && (mid<r) && (r-mid<=1.01*m_Cell/10))
			return true;
	}
	return false;
}

SurfaceSnap::Tilt SurfaceSnap::GetTilt(int axis, const double N[3], bool round, double alpha) const
{
	double c[3] = {std::fabs(N[0]), std::fabs(N[1]), std::fabs(N[2])};
	if (round)
	{
		c[0] = std::hypot(N[0], N[1]);
		c[1] = 0;
	}
	else if (m_Cyl)
	{
		c[0] = std::fabs(N[0]*std::cos(alpha)+N[1]*std::sin(alpha));
		c[1] = std::fabs(N[1]*std::cos(alpha)-N[0]*std::sin(alpha));
	}
	const double len = std::sqrt(c[0]*c[0]+c[1]*c[1]+c[2]*c[2]);
	return Tilt{(float)(c[axis]/len), (float)((c[0]+c[1]+c[2])/len)};
}

// --- Along the lines ---

double SurfaceSnap::AlphaBegin() const
{
	return m_Closed ? m_Centres[1].front() : m_Lines[1].front()-m_Tol[1];
}

void SurfaceSnap::Scan(const LineFunc& func) const
{
	std::vector<Winding> around;      // (cylindrical) what is around the first centre of each circle, by z and r
	if (m_Cyl)
		around.resize(m_Centres[2].size()*m_Centres[0].size());
	for (int axis : {2, 0, 1})        // the lines along z find that
	{
		const int p = PlaneAxis(axis), q = 3-axis-p;
		const size_t planes = m_Centres[p].size(), nq = m_Centres[q].size(), jobs = std::min(planes, 4*(size_t)m_NumThreads);
		ParallelForEach(jobs, m_NumThreads, [&](unsigned int, size_t job) {
			const size_t plane0 = planes*job/jobs, plane1 = planes*(job+1)/jobs;
			std::vector<Crossing> cross;
			FindCrossings(axis, plane0, plane1, cross);
			std::sort(cross.begin(), cross.end(), [](const Crossing& x, const Crossing& y) {
				return (x.line!=y.line) ? (x.line<y.line) : (x.w<y.w);
			});
			const Crossing *c = cross.data(), *last = c+cross.size();
			std::vector<Piece> pieces;
			for (size_t line=plane0*nq; line<plane1*nq; ++line)
			{
				const Crossing* first = c;
				while ((c<last) && (c->line==line))
					++c;
				size_t i[3] = {0, 0, 0};
				i[p] = line/nq;
				i[q] = line%nq;
				pieces.clear();
				if (m_Cyl && (axis==1))
					ScanLine(axis, first, c, around[line], NULL, pieces);
				else
					ScanLine(axis, first, c, Winding(), (m_Cyl && (axis==2) && (i[1]==0)) ? &around[i[0]] : NULL, pieces);
				if (!pieces.empty())
					func(axis, i, pieces);
			}
		});
	}
}

// One line through the centres (o) of a row of cells. The crossings with the surfaces of the primitives say where it
// is in metal (#):
//
//   metal:             ###################         ##
//            |---o---|---o---|---o---|---o---|---o---|---o---|
//   faces:           |       |       |       |       |
//
void SurfaceSnap::ScanLine(int axis, const Crossing* c, const Crossing* end, Winding wind, Winding* around, std::vector<Piece>& pieces) const
{
	const std::vector<double> &C = m_Centres[axis], &L = m_Lines[axis];
	const bool circle = m_Cyl && (axis==1);
	const double tol = m_Tol[axis], stop = circle ? AlphaBegin()+2*PI : INF;
	auto metal = [&](double from, double to, unsigned int prim, bool snapped, const Tilt& tilt0, const Tilt& tilt1) {
		if (m_Prims[prim].metal && ((circle && m_Closed) || ((to>=L.front()-tol) && (from<=L.back()+tol))))
			pieces.push_back(Piece{from, to, prim, snapped, {tilt0, tilt1}});
	};
	auto isSnapped = [&](unsigned int prim) {return m_Prims[prim].snapped && !m_Prims[prim].curve;};
	// What is around the begin: the winding of a circle is known at its first centre. The other lines end outside of
	// everything; they begin there as well, but those along r at the axis.
	for (const Crossing* b=c; (b<end) && (!circle || (b->w<C.front())); ++b)
		if (m_Prims[b->prim].solid)
			wind.Add(b->prim, b->in ? -1 : 1);
	double from = circle ? AlphaBegin() : -INF;
	Tilt tilt = {1, 1};
	unsigned int before = wind.First();
	size_t k = 0;
	while (true)
	{
		const double here = (c<end) ? c->w : stop;
		if (before!=NO_PRIM)
			metal(from, here, before, isSnapped(before) && !m_Prims[before].isOther, tilt, (c<end) ? c->tilt : tilt);
		if (c<end)
			tilt = c->tilt;
		for (; around && (k<C.size()) && (C[k]<here); ++k)
			around[k*m_Centres[0].size()] = wind;
		if (c==end)
			return;
		// all surfaces at this place; what they leave between them is rounding, not metal
		const Winding old = wind;
		const Crossing* c0 = c;
		for (; (c<end) && (c->w<=here+tol); ++c)
			if (m_Prims[c->prim].solid)
				wind.Add(c->prim, c->in ? 1 : -1);
		const unsigned int after = wind.First();
		// one that is only here has no thickness, as a sheet: it is there if it wins on one side. The first of several gets
		// the mesh face, also if only one below it is snapped: the face is not lost then, it changes its material
		const Crossing* sheet = NULL;
		bool below = false;      // or this one itself
		for (; c0<c; ++c0)
			if ((c0->prim<std::max(before, after)) && !old.Has(c0->prim) && !wind.Has(c0->prim))
			{
				if (!sheet || (c0->prim<sheet->prim))
					sheet = c0;
				below |= isSnapped(c0->prim);
			}
		if (sheet)
		{
			const Prim& P = m_Prims[sheet->prim];
			const bool takes = m_WantSurfaces && P.layer;
			metal(here, here, sheet->prim, takes ? below : (isSnapped(sheet->prim) && !P.isOther), sheet->tilt, sheet->tilt);
		}
		from = here;
		before = after;
	}
}

std::pair<size_t,size_t> SurfaceSnap::GetFaces(int axis, const Piece& piece) const
{
	const std::vector<double>& C = m_Centres[axis];
	size_t first = std::lower_bound(C.begin(), C.end(), piece.from)-C.begin();
	if (m_Axis && (axis==0))
		first = std::max(first, (size_t)1);      // the axis is no face
	return std::make_pair(first, std::lower_bound(C.begin(), C.end(), piece.to)-C.begin()+1);
}

template <typename Func>
void SurfaceSnap::ForFaces(int axis, const size_t i[3], const std::vector<Piece>& pieces, Func func) const
{
	size_t f[3] = {i[0], i[1], i[2]};
	for (const Piece& piece : pieces)
	{
		if (!piece.snapped)
			continue;
		const std::pair<size_t,size_t> faces = GetFaces(axis, piece);
		for (f[axis]=faces.first; f[axis]<faces.second; ++f[axis])
			func(FaceIndex(axis, f), piece.prim);
	}
}

void SurfaceSnap::AddOpenFaces(int axis, const size_t i[3], const std::vector<Piece>& pieces, std::vector<OpenFace>& open) const
{
	const std::vector<double>& C = m_Centres[axis];
	const bool circle = m_Closed && (axis==1);      // the face after the last centre is the one before the first
	const double scale = (m_Cyl && (axis==1)) ? m_Centres[0][i[0]] : 1;
	// metal without a gap: from, to
	std::vector<std::pair<double,double> > body;
	std::vector<size_t> num;                        // the body of each piece
	for (const Piece& piece : pieces)
	{
		if (body.empty() || (piece.from>body.back().second+m_Tol[axis]))
			body.push_back(std::make_pair(piece.from, piece.to));
		body.back().second = std::max(body.back().second, piece.to);
		num.push_back(body.size()-1);
	}
	std::vector<double> thickness;
	for (const std::pair<double,double>& b : body)
		thickness.push_back((b.second-b.first)*scale);
	if (circle && (body.size()>1) && (body.front().first<=C[0]) && (body.back().second>=C[0]+2*PI))
		thickness.front() = thickness.back() = thickness.front()+thickness.back();
	auto filled = [&](size_t k) {
		return std::any_of(body.begin(), body.end(), [&](const std::pair<double,double>& b) {return (b.first<=C[k]) && (C[k]<b.second);});
	};
	size_t f[3] = {i[0], i[1], i[2]};
	for (size_t p=0; p<pieces.size(); ++p)
	{
		const Prim& P = m_Prims[pieces[p].prim];
		if (!pieces[p].snapped && !P.layer)
			continue;
		const std::pair<size_t,size_t> faces = GetFaces(axis, pieces[p]);
		// only the first and the last face can be open
		for (size_t k=faces.first; k<faces.second; k=std::max(k+1, faces.second-1))
		{
			if (circle && (k==0))
				continue;
			const bool below = (k>0) && !filled(k-1), above = ((k<C.size()) || circle) && !filled(k%C.size());
			if (!below && !above)
				continue;
			f[axis] = k;
			const size_t face = FaceIndex(axis, f);
			if (P.layer && !IsMetalFace(axis, face))
				continue;
			if (open.empty() || (open.back().face!=face))
				open.push_back(OpenFace{face, {NO_PRIM, NO_PRIM}, {{1, 1}, {1, 1}}, 0});
			OpenFace& o = open.back();
			for (int side=0; side<2; ++side)
				if (side ? above : (below && (o.prim[0]==NO_PRIM)))
				{
					o.prim[side] = pieces[p].prim;
					o.tilt[side] = pieces[p].tilt[side];
				}
			o.thickness = std::max(o.thickness, thickness[num[p]]);
		}
	}
}

// --- What the operator asks ---

size_t SurfaceSnap::FaceIndex(int axis, const size_t i[3]) const
{
	size_t j = i[1];
	if (m_Closed && (axis==1))
		j %= m_Centres[1].size();       // the last line is the first one
	return (i[0]*(m_Centres[1].size()+(axis==1)) + j)*(m_Centres[2].size()+(axis==2)) + i[2];
}

template <typename Func>
bool SurfaceSnap::AnyFace(int n, const unsigned int pos[3], Func func) const
{
	const size_t num[3] = {m_Centres[0].size(), m_Centres[1].size(), m_Centres[2].size()};
	size_t p[3] = {pos[0], m_Closed ? pos[1]%num[1] : pos[1], pos[2]};
	if (p[n]>=num[n])
		return false;
	if (m_Axis && (p[0]==0) && (n>0))
	{
		// an edge along alpha has no length there, one along z has the faces of all alpha lines around it
		for (p[1]=0; (n==2) && (p[1]<=num[1]); ++p[1])
			if (func(1, FaceIndex(1, p), 0, 0))
				return true;
		return false;
	}
	for (int b : {(n+1)%3, (n+2)%3})      // the faces across a that lie on both sides of the edge along b
	{
		const int a = 3-n-b;
		size_t i[3] = {p[0], p[1], p[2]};
		if ((i[b]<num[b]) && func(a, FaceIndex(a, i), b, i[b]))
			return true;
		if ((i[b]==0) && !(m_Closed && (b==1)))
			continue;
		i[b] = (i[b]+num[b]-1)%num[b];
		if (func(a, FaceIndex(a, i), b, i[b]))
			return true;
	}
	return false;
}

bool SurfaceSnap::IsConductorEdge(int n, const unsigned int pos[3]) const
{
	return AnyFace(n, pos, [&](int axis, size_t face, int, size_t) {return IsMetalFace(axis, face);});
}

const SurfaceSnap::OpenFace* SurfaceSnap::FindOpenFace(int axis, size_t face) const
{
	auto o = std::lower_bound(m_Open[axis].begin(), m_Open[axis].end(), face, [](const OpenFace& x, size_t y) {return x.face<y;});
	return ((o!=m_Open[axis].end()) && (o->face==face)) ? &*o : NULL;
}

std::vector<SurfaceSnap::Surface> SurfaceSnap::GetSurfaces(int n, const unsigned int pos[3]) const
{
	std::vector<Surface> surfaces;
	AnyFace(n, pos, [&](int axis, size_t face, int along, size_t cell) {
		const OpenFace* open = IsMetalFace(axis, face) ? FindOpenFace(axis, face) : NULL;
		if (!open)
			return false;
		double width = (m_Lines[along][cell+1]-m_Lines[along][cell])/2;
		if (m_Cyl && (along==1))
			width *= (n==0) ? (m_Lines[0][pos[0]]+m_Lines[0][pos[0]+1])/2 : m_Lines[0][pos[0]];
		const bool thin = (open->prim[0]!=NO_PRIM) && (open->prim[1]!=NO_PRIM);
		for (int side=0; side<2; ++side)
			if (open->prim[side]!=NO_PRIM)
				surfaces.push_back(Surface{m_Prims[open->prim[side]].prim, open->thickness*open->tilt[side].cosine, thin, width, open->tilt[side].steps});
		return false;
	});
	return surfaces;
}

bool SurfaceSnap::IsInside(int axis, const unsigned int pos[3]) const
{
	size_t i[3] = {pos[0], m_Closed ? pos[1]%m_Centres[1].size() : pos[1], pos[2]};
	for (int n=0; n<3; ++n)
		if (i[n]>=m_Centres[n].size()+(n==axis))
			return false;
	const size_t face = FaceIndex(axis, i);
	return IsMetalFace(axis, face) && !FindOpenFace(axis, face);
}

std::vector<int> SurfaceSnap::GetPriorities(const std::vector<Edge>& edges) const
{
	std::vector<int> prio;
	if (edges.empty())
		return prio;
	std::unordered_map<size_t,unsigned int> first[3];      // the metal that wins, by the faces around the edges
	for (const Edge& e : edges)
		AnyFace(e.n, e.pos, [&](int axis, size_t face, int, size_t) {
			first[axis][face] = NO_PRIM;
			return false;
		});
	Scan([&](int axis, const size_t i[3], const std::vector<Piece>& pieces) {
		ForFaces(axis, i, pieces, [&](size_t face, unsigned int prim) {
			auto f = first[axis].find(face);      // a face is on one line only, that is in one thread
			if (f!=first[axis].end())
				f->second = std::min(f->second, prim);
		});
	});
	for (const Edge& e : edges)
	{
		unsigned int best = NO_PRIM;
		AnyFace(e.n, e.pos, [&](int axis, size_t face, int, size_t) {
			best = std::min(best, first[axis].at(face));
			return false;
		});
		prio.push_back((best==NO_PRIM) ? std::numeric_limits<int>::max() : m_Prims[best].prim->GetPriority());
	}
	return prio;
}

void SurfaceSnap::ShowStat(std::ostream& ostr) const
{
	size_t faces = 0;
	for (int n=0; n<3; ++n)
		for (const auto& bits : m_Faces[n])
			faces += std::bitset<64>(bits.load(std::memory_order_relaxed)).count();
	ostr << " Seamless metal: " << m_NumTriangles << " triangles, " << faces << " mesh faces, " << m_Segments.size() << " thin lines" << std::endl;
}

// --- Boxes, cylinders and wires thinner than a cell: their centre line ---

namespace
{
double Length(const double v[3])
{
	return std::sqrt(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
}

// across a and b, with the length len
void Across(const double a[3], const double b[3], double len, double out[3])
{
	const double v[3] = {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
	for (int n=0; n<3; ++n)
		out[n] = v[n]*len/Length(v);
}

// the directions of r, alpha and z at an angle; at 0 those of x, y and z
struct Axes
{
	double e[3][3];
	explicit Axes(double alpha) : e{{std::cos(alpha), std::sin(alpha), 0}, {-std::sin(alpha), std::cos(alpha), 0}, {0, 0, 1}} {}
};

// The centre line of a box, cylinder or wire in straight pieces, an odd number for a box. A side is at least tiny.
std::vector<SurfaceSnap::Segment> CentreLine(CSPrimitives* prim, double tiny)
{
	std::vector<SurfaceSnap::Segment> line;
	SurfaceSnap::Segment seg;
	// from the coordinates of the primitive into space: a point, and a vector from there
	auto point = [&](const double* in, double* out) {
		std::copy_n(in, 3, out);
		if (prim->HasTransform())
			prim->GetTransform()->Transform(out, out);
	};
	auto vector = [&](const double* p, const double* v, double* out) {
		const double q[3] = {p[0]+v[0], p[1]+v[1], p[2]+v[2]};
		double P[3];
		point(p, P);
		point(q, out);
		for (int n=0; n<3; ++n)
			out[n] -= P[n];
	};
	CSPrimCylinder* cyl = prim->ToCylinder();
	CSPrimWire* wire = prim->ToWire();
	if (CSPrimBox* box = prim->ToBox())
	{
		const CoordinateSystem cs = (box->GetCoordinateSystem()==UNDEFINED_CS) ? box->GetCoordInputType() : box->GetCoordinateSystem();
		const bool polar = cs==CYLINDRICAL;
		double c[3], h[3], p[3], half[3][3];        // the centre, half the sizes; the same in space
		for (int n=0; n<3; ++n)
		{
			c[n] = (box->GetCoord(2*n)+box->GetCoord(2*n+1))/2;
			h[n] = std::fabs(box->GetCoord(2*n+1)-c[n]);
		}
		auto halves = [&]() {
			const Axes axes(polar ? c[1] : 0);
			TransformCoordSystem(c, p, cs, CARTESIAN);
			for (int n=0; n<3; ++n)
			{
				const double len = std::max(h[n]*((polar && (n==1)) ? c[0] : 1), tiny);
				const double v[3] = {len*axes.e[n][0], len*axes.e[n][1], len*axes.e[n][2]};
				vector(p, v, half[n]);
			}
		};
		halves();
		int l = 0;
		for (int n=1; n<3; ++n)
			if (Length(half[n])>Length(half[l]))
				l = n;
		const int num = (polar && (l==1)) ? (int)std::ceil(h[1]/0.05) | 1 : 1;      // an arc: straight pieces
		const double begin = c[l]-h[l], step = 2*h[l]/num;
		for (int i=0; i<num; ++i)
		{
			for (int k=0; k<2; ++k)
			{
				c[l] = begin+(i+k)*step;
				TransformCoordSystem(c, p, cs, CARTESIAN);
				point(p, seg.p[k]);
			}
			c[l] = begin+(i+0.5)*step;
			halves();
			for (int k=0; k<2; ++k)
				std::copy_n(half[(l+1+k)%3], 3, seg.side[k]);
			seg.arc = polar && (l==1) && !prim->HasTransform();
			line.push_back(seg);
		}
	}
	else if (cyl || wire)
	{
		const double r = std::max(cyl ? cyl->GetRadius() : wire->GetWireRadius(), tiny);
		double p[2][3];
		for (size_t i=0; i<(cyl ? 2 : wire->GetNumberOfPoints()); ++i)
		{
			std::copy_n(p[1], 3, p[0]);
			if (wire)
				wire->GetPoint(i, p[1], CARTESIAN, false);
			else
				std::copy_n((i ? cyl->GetAxisStopCoord() : cyl->GetAxisStartCoord())->GetCartesianCoords(), 3, p[1]);
			const double d[3] = {p[1][0]-p[0][0], p[1][1]-p[0][1], p[1][2]-p[0][2]};
			if ((i==0) || (Length(d)<=tiny))
				continue;
			double v[3] = {0, 0, 0};
			v[std::min_element(d, d+3, [](double x, double y) {return std::fabs(x)<std::fabs(y);})-d] = 1;
			for (int k=0; k<2; ++k)
			{
				point(p[k], seg.p[k]);
				Across(d, v, r, v);
				vector(p[0], v, seg.side[k]);
			}
			line.push_back(seg);
		}
	}
	return line;
}
}

bool SurfaceSnap::IsThin(const double p[3], const double side[][3], int num, bool round) const
{
	double q[3];
	TransformCoordSystem(p, q, CARTESIAN, m_Cyl ? CYLINDRICAL : CARTESIAN);
	const Axes axes(m_Cyl ? q[1] : 0);
	for (int n=0; n<3; ++n)
	{
		double w = 0;       // half the width along axis n
		for (int k=0; k<num; ++k)
		{
			const double d = std::fabs(side[k][0]*axes.e[n][0]+side[k][1]*axes.e[n][1]+side[k][2]*axes.e[n][2]);
			w = round ? std::hypot(w, d) : w+d;
		}
		const std::vector<double>& L = m_Lines[n];
		if (m_Cyl && (n==1))
		{
			if (m_Axis && (q[0]<m_Lines[0][1]))
				continue;       // the first cells meet at the axis
			w /= q[0];
			q[1] -= 2*PI*std::floor((q[1]-L.front())/(2*PI));
		}
		size_t i = std::upper_bound(L.begin(), L.end(), q[n]-w) - L.begin();
		for (i=std::max(i, (size_t)1); (i<L.size()) && (L[i-1]<=q[n]+w); ++i)
			if (2*w>=(1-1e-6)*(L[i]-L[i-1]))
				return false;
	}
	return true;
}

bool SurfaceSnap::AddSegments(CSPrimitives* prim, const std::vector<CSPrimitives*>& sheets)
{
	const std::vector<Segment> line = CentreLine(prim, 1e-5*m_Cell);
	const bool box = prim->ToBox()!=NULL;
	double q[3], d[3];
	if (box)
	{
		// smaller than a cell along its length as well: a pad, not a line
		const Segment& mid = line[line.size()/2];
		double half[3][3];
		for (int n=0; n<3; ++n)
		{
			q[n] = (mid.p[0][n]+mid.p[1][n])/2;
			half[0][n] = mid.side[0][n];
			half[1][n] = mid.side[1][n];
			half[2][n] = (mid.p[1][n]-mid.p[0][n])/2*line.size();
		}
		if (IsThin(q, half, 3, false))
			return false;
	}
	double all = 0, thin = 0;               // the length, and where it is thin
	for (Segment seg : line)
	{
		const int N = 100;
		int num = 0;
		for (int n=0; n<3; ++n)
			d[n] = seg.p[1][n]-seg.p[0][n];
		for (int i=0; i<N; ++i)
		{
			for (int n=0; n<3; ++n)
				q[n] = seg.p[0][n]+(i+0.5)/N*d[n];
			num += IsThin(q, seg.side, 2, !box);
		}
		all += Length(d);
		thin += Length(d)*num/N;
		seg.prim = (unsigned int)m_Prims.size();
		if (num==0)
			continue;
		const double box[6] = {seg.p[0][0], seg.p[1][0], seg.p[0][1], seg.p[1][1], seg.p[0][2], seg.p[1][2]};
		seg.sheets = m_Cyl ? sheets : m_CSX->GetPrimitivesByBoundBox(box, sheets);
		m_Segments.push_back(seg);
	}
	// Mostly thin: only a line, also where the cells are narrow, e.g. near the axis. Else a body, and a line as well
	// for where it is thin.
	return thin>all/2;
}

SurfaceSnap::Surface SurfaceSnap::GetSurface(const Segment& seg, CSPrimitives* owner) const
{
	const double a = Length(seg.side[0]), b = Length(seg.side[1]);
	// the thickness of a slab with this area and circumference: a strip has its own, a wire its radius
	const bool box = GetPrimitive(seg)->ToBox()!=NULL;
	const double area = box ? 4*a*b : PI*a*b, around = box ? 4*(a+b) : 2*PI*std::sqrt((a*a+b*b)/2);
	// the way along the edges is longer
	const double d[3] = {seg.p[1][0]-seg.p[0][0], seg.p[1][1]-seg.p[0][1], seg.p[1][2]-seg.p[0][2]};
	const double alpha = m_Cyl ? std::atan2(seg.p[0][1]+seg.p[1][1], seg.p[0][0]+seg.p[1][0]) : 0;
	return Surface{owner, 2*area/around, true, around, GetTilt(2, d, false, alpha).steps};
}

CSPrimitives* SurfaceSnap::GetOwner(const Segment& seg, const double pos[3]) const
{
	double len2 = 0, t = 0, d[3];
	for (int n=0; n<3; ++n)
	{
		d[n] = seg.p[1][n]-seg.p[0][n];
		len2 += d[n]*d[n];
		t += d[n]*(pos[n]-seg.p[0][n]);
	}
	t = std::min(std::max(t/len2, 1e-6), 1-1e-6);     // not on an end, it may touch the next body
	const auto self = m_Prims.begin()+seg.prim;
	bool wins = false;
	for (double s : {-0.99, 0.99})                    // just inside the surface
		for (const double* side : seg.side)
		{
			double q[3];
			for (int n=0; n<3; ++n)
				q[n] = seg.p[0][n]+t*d[n]+s*side[n];
			if (m_Cyl)       // the primitives take the coordinates of the mesh
				TransformCoordSystem(q, q, CARTESIAN, CYLINDRICAL);
			const auto first = std::find_if(m_Prims.begin(), self, [&](const Prim& P) {return P.solid && P.prim->IsInside(q);});
			wins |= (first==self) || (first->prop->GetType()==CSProperties::METAL);
		}
	if (!wins)
		return NULL;
	// a strip belongs to the sheet that covers it there
	double line[3] = {seg.p[0][0]+t*d[0], seg.p[0][1]+t*d[1], seg.p[0][2]+t*d[2]};
	const double out = seg.arc ? std::hypot(seg.p[0][0], seg.p[0][1])/std::hypot(line[0], line[1]) : 1;
	line[0] *= out;
	line[1] *= out;
	TransformCoordSystem(line, line, CARTESIAN, m_Cyl ? CYLINDRICAL : CARTESIAN);
	const double tol = m_CSX->GetDrawingTolerance();
	const auto sheet = std::find_if(seg.sheets.begin(), seg.sheets.end(), [&](CSPrimitives* prim) {return prim->IsInside(line, tol);});
	return (sheet!=seg.sheets.end()) ? *sheet : self->prim;
}
