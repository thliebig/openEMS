/*
*	Copyright (C) 2026 Roel Budé (roel.bude@proton.me)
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

#include "operator_ext_surfaceimpedance.h"
#include "engine_ext_surfaceimpedance.h"
#include "conducting_sheet.h"
#include "FDTD/operator_cylinder.h"
#include "tools/constants.h"
#include "tools/useful.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <utility>

using std::cerr;
using std::cout;
using std::endl;

Operator_Ext_SurfaceImpedance::Operator_Ext_SurfaceImpedance(Operator* op, double f_max,
		std::shared_ptr<const ConductingSheetModels> models)
	: Operator_Ext_LorentzMaterial(op), m_Models(std::move(models))
{
	m_f_max = f_max;
	m_Cylindrical = (dynamic_cast<Operator_Cylinder*>(op)!=NULL);
	m_numSurface = m_numFinite = m_numPEC = m_numH = m_numNoThickness = 0;
}

Operator_Ext_SurfaceImpedance::Operator_Ext_SurfaceImpedance(Operator* op, Operator_Ext_SurfaceImpedance* op_ext)
	: Operator_Ext_LorentzMaterial(op, op_ext), m_Models(op_ext->m_Models)
{
	m_f_max = op_ext->m_f_max;
	m_Cylindrical = (dynamic_cast<Operator_Cylinder*>(op)!=NULL);
	m_numSurface = m_numFinite = m_numPEC = m_numH = m_numNoThickness = 0;
}

Operator_Extension* Operator_Ext_SurfaceImpedance::Clone(Operator* op)
{
	return new Operator_Ext_SurfaceImpedance(op, this);
}

bool Operator_Ext_SurfaceImpedance::IsConductor(const double* coord, const std::vector<CSPrimitives*>& prims) const
{
	CSPrimitives* prim = NULL;
	m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, prims, false, &prim);
	if (!prim)
		return false;
	const auto it = m_Models->byPrimitive.find(prim);
	return it!=m_Models->byPrimitive.end() && ConductingSheetModels::UsesSurfaceImpedance(it->second);
}

bool Operator_Ext_SurfaceImpedance::IsMetal(const double* coord, const std::vector<CSPrimitives*>& prims) const
{
	CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, prims, false);
	return (prop!=NULL) && (prop->GetType() & CSProperties::METAL);
}

double Operator_Ext_SurfaceImpedance::InsideLength(const double* coord, int dir, int s, double max, const std::vector<CSPrimitives*>& prims) const
{
	double p[3] = {coord[0], coord[1], coord[2]};
	p[dir] = coord[dir] + s*max;
	if (IsConductor(p, prims))
		return max;
	double lo = 0, hi = max;
	for (int i=0; i<30; ++i)
	{
		double mid = (lo+hi)/2;
		p[dir] = coord[dir] + s*mid;
		if (IsConductor(p, prims))
			lo = mid;
		else
			hi = mid;
	}
	return lo;
}

const std::vector<CSPrimitives*>& Operator_Ext_SurfaceImpedance::LinePrimitives(int n, const unsigned int* pos, const double* coord, int dir, ThreadScan& ts) const
{
	// the line is fixed by the edge direction, the edge position along it and the position along the third direction
	int f = 3 - n - dir;
	std::array<unsigned int,4> key = {(unsigned int)n, (unsigned int)dir, pos[n], pos[f]};
	// a line along y or z lies in the current x line, only one along x comes back in the next ones
	std::map<std::array<unsigned int,4>, std::vector<CSPrimitives*> >& cache = (dir==0) ? ts.linePrimsX : ts.linePrimsYZ;
	std::map<std::array<unsigned int,4>, std::vector<CSPrimitives*> >::iterator it = cache.find(key);
	if (it!=cache.end())
		return it->second;
	double tol = m_Op->GetGeometryCSX()->GetDrawingTolerance();
	double box[6];
	for (int m=0; m<3; ++m)
	{
		box[2*m] = coord[m] - tol;
		box[2*m+1] = coord[m] + tol;
	}
	box[2*dir] = m_Op->GetDiscLine(dir,0);
	box[2*dir+1] = m_Op->GetDiscLine(dir,m_Op->GetNumberOfLines(dir,true)-1);
	return cache[key] = m_Op->GetGeometryCSX()->GetPrimitivesByBoundBox(box, true, (CSProperties::PropertyType)(CSProperties::MATERIAL | CSProperties::METAL));
}

double Operator_Ext_SurfaceImpedance::Extent(int n, const unsigned int* pos, const double* coord, int dir, int s, ThreadScan& ts) const
{
	const std::vector<CSPrimitives*>& prims = LinePrimitives(n, pos, coord, dir, ts);
	int numLines = m_Op->GetNumberOfLines(dir,true);
	int idx = pos[dir];
	double p[3] = {coord[0], coord[1], coord[2]};
	while (true)
	{
		int next = idx + s;
		if ((next<0) || (next>=numLines))
			return std::fabs(m_Op->GetDiscLine(dir,idx) - coord[dir]);
		p[dir] = m_Op->GetDiscLine(dir,next);
		if (!IsConductor(p, prims))
		{
			double start[3] = {coord[0], coord[1], coord[2]};
			start[dir] = m_Op->GetDiscLine(dir,idx);
			double len = std::fabs(m_Op->GetDiscLine(dir,next) - start[dir]);
			return std::fabs(start[dir] - coord[dir]) + InsideLength(start, dir, s, len, prims);
		}
		idx = next;
	}
}

Operator_Ext_SurfaceImpedance::FitKey Operator_Ext_SurfaceImpedance::GetFitKey(CSPropConductingSheet* prop, double thickness) const
{
	double rq = std::max(prop->GetRoughness(), 0.0);
	// beyond this thickness the face impedance does not depend on it in the fitted band
	double delta_lo = sqrt(2/(2*PI*m_f_max/1000*MUE0*prop->GetConductivity()));
	FitKey key;
	key.prop = prop;
	key.t_index = -1;
	if (thickness/2 < 6*rq + 15*delta_lo)
		key.t_index = lround(log(thickness/1e-9)/log(1.005)); // 0.5% steps
	return key;
}

double Operator_Ext_SurfaceImpedance::FitThickness(const FitKey& key)
{
	if (key.t_index<0)
		return INFINITY;
	return 1e-9*pow(1.005, key.t_index);
}

void Operator_Ext_SurfaceImpedance::SetHCell(Contribution& c, const unsigned int* pos, const double* coord, int d, int e, bool open_forward, const double h[3][2]) const
{
	// the H along d, half a cell off the face along e on the open side; its loop holds this edge
	unsigned int numLines = m_Op->GetNumberOfLines(e,true);
	if (open_forward ? (pos[e]+1>=numLines) : (pos[e]==0))
		return;
	double dual = Arc(d, coord, h[d][0] + h[d][1]);
	if (dual<=0)
		return;
	c.h_dir = d;
	c.h_axis = e;
	c.h_pos[0] = pos[0]; c.h_pos[1] = pos[1]; c.h_pos[2] = pos[2];
	if (!open_forward)
		--c.h_pos[e];
}

bool Operator_Ext_SurfaceImpedance::AddContributions(const SurfaceEdge& edge, ThreadScan& ts, LineScan& ls, std::vector<Contribution>& contrib) const
{
	const auto& [n, pos, coord, sheet, prop, prims] = edge;
	int dirs[2] = {(n+1)%3, (n+2)%3};
	double len = m_Op->GetEdgeLength(n,pos)/m_Op->GetGridDelta(); // drawing units, as all lengths here
	if (len<=0)
		return false;
	double delta = m_Op->GetGridDelta();
	double tol = m_Op->GetGeometryCSX()->GetDrawingTolerance();

	// half cell sizes towards the neighbouring cell centres, in mesh units (radians along alpha): h[d][0] backwards, h[d][1] forwards,
	// zero on a (PMC) boundary plane
	double h[3][2];
	// probe offsets towards the quarter cells, on a boundary plane mirrored to the inside
	double off[3][2];
	for (int m=0; m<2; ++m)
	{
		int d = dirs[m];
		unsigned int numLines = m_Op->GetNumberOfLines(d,true);
		h[d][0] = (pos[d]>0) ? (m_Op->GetDiscLine(d,pos[d]) - m_Op->GetDiscLine(d,pos[d]-1))/2 : 0;
		h[d][1] = (pos[d]+1<numLines) ? (m_Op->GetDiscLine(d,pos[d]+1) - m_Op->GetDiscLine(d,pos[d]))/2 : 0;
		off[d][0] = (h[d][0]>0) ? -h[d][0] : h[d][1];
		off[d][1] = (h[d][1]>0) ? h[d][1] : -h[d][0];
	}

	// metal in the four quarter cells, metal[s0][s1] with s=0: backwards, s=1: forwards along dirs[0], dirs[1]
	bool metal[2][2];
	double p[3];
	for (int s0=0; s0<2; ++s0)
		for (int s1=0; s1<2; ++s1)
		{
			p[0]=coord[0]; p[1]=coord[1]; p[2]=coord[2];
			p[dirs[0]] += off[dirs[0]][s0];
			p[dirs[1]] += off[dirs[1]][s1];
			metal[s0][s1] = IsMetal(p, prims);
		}

	// a body that ends before the neighbouring cell centres along dirs[m] is thinner than the mesh
	bool thin[2], covered[2][2];
	double thick[2] = {-1, -1};
	for (int m=0; m<2; ++m)
	{
		int d = dirs[m];
		p[0]=coord[0]; p[1]=coord[1]; p[2]=coord[2];
		for (int s=0; s<2; ++s)
		{
			p[d] = coord[d] + off[d][s];
			covered[m][s] = IsConductor(p, prims);
		}
		thin[m] = !covered[m][0] && !covered[m][1];
	}

	bool missingThickness = false;
	// walk the four half segments of the dual face boundary, from the edge to the neighbouring cell centres
	for (int m=0; m<2; ++m)
	{
		int d = dirs[m];   // segment direction
		int e = dirs[1-m]; // the other direction, normal of a face lying along the segment
		for (int s=0; s<2; ++s)
		{
			// Match ConductingSheet at a sheet or subcell border, including on graded meshes.
			// Each occupied side contributes half the dual width.
			double width = h[d][s];
			if (thin[1-m] && (covered[m][0]!=covered[m][1]))
				width = covered[m][s] ? (h[d][0]+h[d][1])/2 : 0;
			else if (!covered[m][s])
				width = InsideLength(coord, d, 2*s-1, width, prims);
			double Lin = Arc(d, coord, width);
			if (Lin<=0)
				continue;
			if (thin[1-m])
			{
				// a sheet: both faces open, thickness of the body along e
				// the drawing tolerance makes a body appear larger by tol on either side
				if (thick[1-m]<0)
					thick[1-m] = std::max(0.0, Arc(e, coord, InsideLength(coord, e, -1, h[e][0], prims) + InsideLength(coord, e, +1, h[e][1], prims)) - 2*tol)*delta;
				double t = thick[1-m];
				if (sheet && t <= tol*delta)
					t = prop->GetThickness(); // a 2D primitive
				if (t<=0)
				{
					missingThickness = true;
					continue;
				}
				// both faces: one contribution per side
				for (int side=0; side<2; ++side)
				{
					Contribution c;
					c.fit = GetFitKey(prop, t);
					c.weight = Lin/len;
					SetHCell(c, pos, coord, d, e, side==1, h);
					contrib.push_back(c);
				}
				continue;
			}
			// the two quarter cells on either side of this segment
			bool q0 = (m==0) ? metal[s][0] : metal[0][s];
			bool q1 = (m==0) ? metal[s][1] : metal[1][s];
			if (q0==q1)
				continue; // inside the metal or in the open, no face here
			// a face with normal e, the metal is on the side of the metal quarter cell
			double t = std::max(Arc(e, coord, Extent(n, pos, coord, e, q0 ? -1 : +1, ts)) - tol, tol)*delta;
			Contribution c;
			c.fit = GetFitKey(prop, t);
			c.weight = Lin/len;
			SetHCell(c, pos, coord, d, e, q0, h);
			contrib.push_back(c);
		}
	}
	if (missingThickness && contrib.empty())
		++ls.numNoThickness;
	return !contrib.empty();
}

void Operator_Ext_SurfaceImpedance::ScanLine(unsigned int x, bool pec_only, EdgeStates& state, ThreadScan& ts, LineScan& ls)
{
	unsigned int numLines[3] = {m_Op->GetNumberOfLines(0,true),m_Op->GetNumberOfLines(1,true),m_Op->GetNumberOfLines(2,true)};
	unsigned int pos[3] = {x,0,0};
	double coord[3];
	CSPrimitives* prim = NULL;
	ts.linePrimsYZ.clear();
	for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
	{
		std::vector<CSPrimitives*> vPrims = m_Op->GetPrimitivesBoundBox(
			pos[0], pos[1], -1,
			(CSProperties::PropertyType)(CSProperties::MATERIAL | CSProperties::METAL)
		);

		for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
		{
			// disable the surface impedance inside a pml
			bool disable_pos = false;
			for (int m=0;m<3;++m)
			{
				int lo = m_Op->GetBCSize(2*m), hi = m_Op->GetBCSize(2*m+1);
				if (((lo>0) && (pos[m]<=(unsigned int)lo)) || ((hi>0) && (pos[m]>=numLines[m]-hi-1)))
					disable_pos = true;
			}

			std::array<std::vector<Contribution>,3> contrib;
			bool b_pos_on = false;
			for (int n=0; n<3; ++n)
			{
				// and on the boundary planes, unless it is a PMC
				bool disable_edge = disable_pos;
				for (int m=0;m<3;++m)
				{
					if (m==n)
						continue;
					if (((pos[m]==0) && (m_Op->m_BC[2*m]!=1)) || ((pos[m]==numLines[m]-1) && (m_Op->m_BC[2*m+1]!=1)))
						disable_edge = true;
				}
				state(n, pos[0], pos[1], pos[2]) = EdgeState::Outside;
				if (m_Op->GetYeeCoords(n,pos,coord,false)==false)
					continue;

				CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, vPrims, false, &prim);
				CSPropConductingSheet* cs_prop = dynamic_cast<CSPropConductingSheet*>(prop);
				if (!cs_prop || !prim)
					continue;
				const auto model = m_Models->byPrimitive.at(prim);
				if (!ConductingSheetModels::UsesSurfaceImpedance(model))
					continue;
				ls.used.insert(prim);

				state(n, pos[0], pos[1], pos[2]) = EdgeState::PEC;
				const bool sheet = model==ConductingSheetModels::Model::RoughSheet;
				if (!pec_only && !disable_edge && (cs_prop->GetConductivity()>0) &&
				    AddContributions({n, pos, coord, sheet, cs_prop, vPrims}, ts, ls, contrib[n]))
				{
					state(n, pos[0], pos[1], pos[2]) = EdgeState::Surface;
					b_pos_on = true;
					continue;
				}
				// inside the body, in a boundary condition or no conductivity: PEC
				m_Op->SetVV(n,pos[0],pos[1],pos[2], 0 );
				m_Op->SetVI(n,pos[0],pos[1],pos[2], 0 );
				++ls.numPEC[n];
			}
			if (b_pos_on)
			{
				for (int n=0; n<3; ++n)
					ls.pos[n].push_back(pos[n]);
				ls.contrib.push_back(contrib);
			}
		}
	}
}

void Operator_Ext_SurfaceImpedance::AllocateBranches(const std::vector<unsigned int>* v_pos)
{
	const size_t numLM = v_pos[0].size();
	m_Order = NumBranches;
	m_volt_ADE_On = new bool[m_Order];
	m_curr_ADE_On = new bool[m_Order];
	m_volt_Lor_ADE_On = new bool[m_Order];
	m_curr_Lor_ADE_On = new bool[m_Order];
	m_LM_pos = new unsigned int**[m_Order];
	v_int_ADE = new FDTD_FLOAT**[m_Order];
	v_ext_ADE = new FDTD_FLOAT**[m_Order];
	for (int o=0; o<m_Order; ++o)
	{
		m_LM_Count.push_back(numLM);
		m_volt_ADE_On[o] = true;
		m_curr_ADE_On[o] = false;
		m_volt_Lor_ADE_On[o] = false;
		m_curr_Lor_ADE_On[o] = false;
		m_LM_pos[o] = new unsigned int*[3];
		v_int_ADE[o] = new FDTD_FLOAT*[3];
		v_ext_ADE[o] = new FDTD_FLOAT*[3];
		for (int n=0; n<3; ++n)
		{
			m_LM_pos[o][n] = new unsigned int[numLM];
			for (size_t i=0; i<numLM; ++i)
				m_LM_pos[o][n][i] = v_pos[n].at(i);
			v_int_ADE[o][n] = new FDTD_FLOAT[numLM];
			v_ext_ADE[o][n] = new FDTD_FLOAT[numLM];
		}
	}
}

void Operator_Ext_SurfaceImpedance::DisableInteriorCurrents(const EdgeStates& state, const unsigned int* numLines, unsigned int numThreads)
{
	// Disable a current only when all four edges belong to the conductor
	// and at least one lies inside it.
	std::vector<unsigned int> numH(numThreads, 0);
	ParallelFor(numLines[0]-1, numThreads, [&](unsigned int t, size_t begin, size_t end) {
		unsigned int pos[3];
		for (pos[0]=begin; pos[0]<end; ++pos[0])
			for (pos[1]=0; pos[1]<numLines[1]-1; ++pos[1])
				for (pos[2]=0; pos[2]<numLines[2]-1; ++pos[2])
					for (int n=0; n<3; ++n)
					{
						int nP = (n+1)%3;
						int nPP = (n+2)%3;
						unsigned int pP[3] = {pos[0], pos[1], pos[2]};
						unsigned int pPP[3] = {pos[0], pos[1], pos[2]};
						++pP[nP];
						++pPP[nPP];
						const EdgeState s[4] = {state(nPP,pos[0],pos[1],pos[2]), state(nPP,pP[0],pP[1],pP[2]),
									   state(nP,pos[0],pos[1],pos[2]), state(nP,pPP[0],pPP[1],pPP[2])};
						if (std::find(s, s+4, EdgeState::Outside)!=s+4)
							continue;
						if (std::find(s, s+4, EdgeState::PEC)==s+4)
							continue;
						m_Op->SetII(n,pos[0],pos[1],pos[2], 0 );
						m_Op->SetIV(n,pos[0],pos[1],pos[2], 0 );
						++numH[t];
					}
	});
	for (unsigned int t=0; t<numThreads; ++t)
		m_numH += numH[t];
}

std::vector<Operator_Ext_SurfaceImpedance::FaceFit> Operator_Ext_SurfaceImpedance::FitFaces(const std::vector<FitKey>& keys, const Contributions& edges) const
{
	const auto poles = SurfaceImpedance::CornerFrequencies(m_f_max, NumBranches);
	std::vector<FaceFit> faces(keys.size());
	// Link thickness fits that meet at a shared edge of the conductor.
	std::vector<size_t> parent(keys.size());
	for (size_t f=0; f<keys.size(); ++f)
	{
		parent[f] = f;
		faces[f].thickness = FitThickness(keys[f]);
	}
	auto root = [&](size_t i) {
		while (parent[i]!=i)
			i = parent[i] = parent[parent[i]];
		return i;
	};
	for (const auto& pos : edges)
		for (const auto& edge : pos)
			for (size_t i=1; i<edge.size(); ++i)
				if (edge[i].fit_index!=edge[0].fit_index && edge[0].fit.prop->GetRoughness()>0)
					parent[root(edge[i].fit_index)] = root(edge[0].fit_index);

	std::vector<std::vector<size_t>> groups(keys.size());
	for (size_t f=0; f<keys.size(); ++f)
		groups[root(f)].push_back(f);
	ParallelForEach(groups.size(), m_Op->GetBuildThreads(), [&](unsigned int, size_t f) {
		const auto& group = groups[f];
		if (group.empty())
			return;
		CSPropConductingSheet* prop = keys[f].prop;
		const double sigma = prop->GetConductivity(), rq = std::max(prop->GetRoughness(), 0.0);
		std::vector<double> thickness;
		for (size_t i : group)
			thickness.push_back(faces[i].thickness);
		auto fits = SurfaceImpedance::FitConnectedFaces(sigma, thickness, rq, m_f_max, poles);
		for (size_t i=0; i<group.size(); ++i)
			faces[group[i]].grids = std::move(fits[i]);
	});
	for (size_t f=0; f<faces.size(); ++f)
		if (faces[f].grids[0].a.empty())
			cerr << "Operator_Ext_SurfaceImpedance::BuildExtension: Error: the surface impedance fit failed for \""
				 << keys[f].prop->GetName() << "\" (conductivity " << keys[f].prop->GetConductivity()
				 << " S/m, roughness " << keys[f].prop->GetRoughness() << " m), its edges fall back to PEC!" << endl;
	return faces;
}

void Operator_Ext_SurfaceImpedance::BuildCoefficients(const std::vector<unsigned int>* v_pos, Contributions& v_contrib,
                                                      EdgeStates& state, std::vector<FaceFit>& faces)
{
	const double dT = m_Op->GetTimestep();
	unsigned int pos[3];
	AllocateBranches(v_pos);

	std::vector<double> a(m_Order);
	for (size_t i=0; i<v_contrib.size(); ++i)
	{
		pos[0]=v_pos[0].at(i); pos[1]=v_pos[1].at(i); pos[2]=v_pos[2].at(i);
		for (int n=0; n<3; ++n)
		{
			for (int o=0; o<m_Order; ++o)
			{
				v_int_ADE[o][n][i] = 0;
				v_ext_ADE[o][n][i] = 0;
			}
			auto& contrib = v_contrib.at(i)[n];
			if (contrib.empty())
				continue;
			// Sum parallel branches only at matching poles, including at a corner
			// where the two faces may have different thicknesses.
			SurfaceImpedance::GridErrors errors;
			bool failed = false;
			for (const Contribution& c : contrib)
			{
				const auto& fits = faces.at(c.fit_index).grids;
				failed = failed || fits[0].a.empty();
				errors.Add(fits);
			}
			if (failed)
			{
				state(n, pos[0], pos[1], pos[2]) = EdgeState::PEC;
				m_Op->SetVV(n,pos[0],pos[1],pos[2], 0 );
				m_Op->SetVI(n,pos[0],pos[1],pos[2], 0 );
				++m_Op->m_Nr_PEC[n];
				++m_numPEC;
				continue;
			}
			++m_numSurface;

			int grid = errors.Best();
			const auto& w_k = faces.at(contrib.front().fit_index).grids[grid].w_k;
			double G = 0;
			bool finite = false;
			for (int o=0; o<m_Order; ++o)
				a[o] = 0;
			for (size_t c=0; c<contrib.size(); ++c)
			{
				int f = contrib[c].fit_index;
				const SurfaceImpedance::Fit& fit = faces.at(f).grids[grid];
				contrib[c].d_ref = fit.d_ref;
				faces[f].used[grid] = true;
				G += contrib[c].weight*fit.G;
				for (int o=0; o<m_Order; ++o)
					a[o] += contrib[c].weight*fit.a[o];
				finite = finite || (faces[f].thickness<INFINITY);
			}
			if (finite)
				++m_numFinite;

			// branch o: R = 1/a, L = 1/(a w_k), stabilized by an additional capacitance as in Operator_Ext_ConductingSheet
			double sumInvL = 0, maxInvL = 0;
			for (int o=0; o<m_Order; ++o)
			{
				sumInvL += a[o]*w_k[o];
				maxInvL = std::max(maxInvL, a[o]*w_k[o]);
			}
			FDTD_FLOAT C0, G0;
			m_Op->GetECPair(0, n, pos, C0, G0);
			const double ec[4] = {C0 + dT*dT/4.0*(16.0*maxInvL + sumInvL), G0 + G, 0, 0};
			m_Op->SetEC(n, pos, (1u<<Operator::EC_CAP) | (1u<<Operator::EC_CON), ec);
			// Preserve boundary conditions on H when recomputing the E coefficients.
			const FDTD_FLOAT ii = m_Op->GetII(n,pos[0],pos[1],pos[2]), iv = m_Op->GetIV(n,pos[0],pos[1],pos[2]);
			m_Op->Calc_ECOperatorPos(n,pos);
			if (m_Op->GetII(n,pos[0],pos[1],pos[2])!=ii)
				m_Op->SetII(n,pos[0],pos[1],pos[2], ii);
			if (m_Op->GetIV(n,pos[0],pos[1],pos[2])!=iv)
				m_Op->SetIV(n,pos[0],pos[1],pos[2], iv);

			for (int o=0; o<m_Order; ++o)
			{
				double wdt = w_k[o]*dT;
				v_int_ADE[o][n][i] = (2.0-wdt)/(2.0+wdt);
				v_ext_ADE[o][n][i] = a[o]*wdt/(1.0+wdt/2.0)*m_Op->GetVI(n,pos[0],pos[1],pos[2]);
			}
		}
	}
}

void Operator_Ext_SurfaceImpedance::ReportFits(const std::vector<FaceFit>& faces) const
{
	cout << "Operator_Ext_SurfaceImpedance: " << faces.size() << " surface impedance fit(s), " << m_Order << " branches, f_max " << m_f_max/1e9 << " GHz:" << endl;
	for (const auto& face : faces)
	{
		// Report the largest errors of the grids actually used on this face.
		double err_re = 0, err_im = 0;
		for (int grid=0; grid<SurfaceImpedance::NumGrids; ++grid)
			if (face.used[grid])
			{
				err_re = std::max(err_re, face.grids[grid].err_re);
				err_im = std::max(err_im, face.grids[grid].err_im);
			}
		const auto& fit = face.grids[0];
		cout << "  face thickness ";
		if (face.thickness<INFINITY)
			cout << face.thickness*1e6 << " um";
		else
			cout << "inf";
		if (fit.a.empty())
		{
			cout << ": fit failed, PEC" << endl;
			continue;
		}
		cout << ": max. error Re(Zs) " << err_re*100 << "%, Im(Zs) " << err_im*100 << "%";
		if (fit.d_ref>0)
			cout << ", referenced " << fit.d_ref*1e6 << " um outside the mean surface";
		cout << endl;
	}
}

bool Operator_Ext_SurfaceImpedance::BuildExtension()
{
	unsigned int numLines[3] = {m_Op->GetNumberOfLines(0,true),m_Op->GetNumberOfLines(1,true),m_Op->GetNumberOfLines(2,true)};

	// without a max. frequency there is no fit: PEC
	bool pec_only = (m_f_max<=0);
	m_CoupledH = CoupledH();
	m_numSurface = m_numFinite = m_numPEC = m_numH = m_numNoThickness = 0;

	m_Order = 0;
	EdgeStates state("state", numLines);

	// Merge in x order so the result is independent of thread scheduling.
	unsigned int numThreads = m_Op->GetBuildThreads();
	std::vector<ThreadScan> ts(numThreads);
	std::vector<LineScan> ls(numLines[0]);
	ParallelForEach(numLines[0], numThreads, [&](unsigned int t, size_t x) {
		ScanLine(x, pec_only, state, ts[t], ls[x]);
	});
	ts.clear();

	std::vector<unsigned int> v_pos[3];
	Contributions v_contrib;
	// the fits in the order the edges need them
	std::map<FitKey,int> fitIndex;
	std::vector<FitKey> fitKeys;
	for (unsigned int x=0; x<numLines[0]; ++x)
	{
		for (int n=0; n<3; ++n)
		{
			m_Op->m_Nr_PEC[n] += ls[x].numPEC[n];
			m_numPEC += ls[x].numPEC[n];
			v_pos[n].insert(v_pos[n].end(), ls[x].pos[n].begin(), ls[x].pos[n].end());
		}
		m_numNoThickness += ls[x].numNoThickness;
		for (CSPrimitives* prim : ls[x].used)
			prim->SetPrimitiveUsed(true);
		for (size_t i=0; i<ls[x].contrib.size(); ++i)
			for (int n=0; n<3; ++n)
				for (size_t c=0; c<ls[x].contrib[i][n].size(); ++c)
				{
					Contribution& part = ls[x].contrib[i][n][c];
					auto entry = fitIndex.try_emplace(part.fit, (int)fitKeys.size());
					part.fit_index = entry.first->second;
					if (entry.second)
						fitKeys.push_back(part.fit);
				}
		v_contrib.insert(v_contrib.end(), std::make_move_iterator(ls[x].contrib.begin()),
		                 std::make_move_iterator(ls[x].contrib.end()));
		ls[x] = LineScan();
	}
	ls.clear();

	if (pec_only)
	{
		if (m_numPEC>0)
			cerr << "Operator_Ext_SurfaceImpedance::BuildExtension: Warning: no max. frequency, "
				 << m_numPEC << " edges of conducting bodies fall back to PEC!" << endl;
		m_Order = 0;
		return false;
	}

	if (m_numNoThickness>0)
		cerr << "Operator_Ext_SurfaceImpedance::BuildExtension: Warning: " << m_numNoThickness << " edges of 2D ConductingSheet primitives without a Thickness, fallback to PEC!" << endl;

	if (v_contrib.empty())
		return false;

	auto faces = FitFaces(fitKeys, v_contrib);
	BuildCoefficients(v_pos, v_contrib, state, faces);
	// Exclude interior currents before selecting H groups. Otherwise the
	// coupled post-update can drive a current disabled in the main update.
	DisableInteriorCurrents(state, numLines, numThreads);
	CompensateReferencePlanes(v_pos, v_contrib, state);

	ReportFits(faces);
	if (m_numComp>0)
		cout << "  reference planes compensated at " << m_numComp << " H, " << m_numCoupled << " of them coupled in " << m_CoupledH.start.size()-1 << " groups" << endl;
	return true;
}

void Operator_Ext_SurfaceImpedance::ShowStat(std::ostream &ostr) const
{
	Operator_Extension::ShowStat(ostr);
	ostr << " Surface impedance branches\t: " << m_Order << endl;
	ostr << " Surface edges\t\t\t: " << m_numSurface << " (" << m_numFinite << " of finite thickness)" << endl;
	ostr << " PEC edges inside\t\t: " << m_numPEC << endl;
	ostr << " Disabled H edges inside\t: " << m_numH << endl;
	ostr << " H compensated for d_ref\t: " << m_numComp << " (" << m_numCoupled << " coupled, " << m_numCompLimited << " limited)" << endl;
}

bool Operator_Ext_SurfaceImpedanceH::BuildExtension()
{
	for (size_t n=0; n<m_Op->GetNumberOfExtentions(); ++n)
	{
		auto* surface = dynamic_cast<Operator_Ext_SurfaceImpedance*>(m_Op->GetExtension(n));
		if (!surface)
			continue;

		m_H = surface->TakeCoupledH();
		return !m_H.dir.empty();
	}
	return false;
}

Engine_Extension* Operator_Ext_SurfaceImpedanceH::CreateEngineExtention()
{
	return new Engine_Ext_SurfaceImpedanceH(this);
}

void Operator_Ext_SurfaceImpedanceH::ShowStat(std::ostream &ostr) const
{
	Operator_Extension::ShowStat(ostr);
	ostr << " Coupled H\t\t\t: " << m_H.dir.size() << " in " << m_H.start.size()-1 << " groups" << endl;
}
