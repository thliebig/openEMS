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
#include "FDTD/operator_cylinder.h"
#include "tools/constants.h"
#include "tools/useful.h"

#include "CSPropConductingSheet.h"
#include "CSPrimitives.h"

#include <array>
#include <cmath>

using std::cerr;
using std::cout;
using std::endl;

// number of R-L branches of the rational fit, see SurfaceImpedance::FitFace
#define SURFACEIMPEDANCE_BRANCHES 8

Operator_Ext_SurfaceImpedance::Operator_Ext_SurfaceImpedance(Operator* op, double f_max) : Operator_Ext_LorentzMaterial(op)
{
	m_f_max = f_max;
	m_NumBranches = SURFACEIMPEDANCE_BRANCHES;
	m_Cylindrical = (dynamic_cast<Operator_Cylinder*>(op)!=NULL);
	m_numSurface = m_numFinite = m_numPEC = m_numH = m_numNoThickness = 0;
}

Operator_Ext_SurfaceImpedance::Operator_Ext_SurfaceImpedance(Operator* op, Operator_Ext_SurfaceImpedance* op_ext) : Operator_Ext_LorentzMaterial(op, op_ext)
{
	m_f_max = op_ext->m_f_max;
	m_NumBranches = op_ext->m_NumBranches;
	m_Cylindrical = (dynamic_cast<Operator_Cylinder*>(op)!=NULL);
	m_numSurface = m_numFinite = m_numPEC = m_numH = m_numNoThickness = 0;
}

Operator_Extension* Operator_Ext_SurfaceImpedance::Clone(Operator* op)
{
	return new Operator_Ext_SurfaceImpedance(op, this);
}

std::set<CSPrimitives*> Operator_Ext_SurfaceImpedance::SheetPrimitives(ContinuousStructure* csx)
{
	std::set<CSPrimitives*> sheets;
	std::vector<CSProperties*> props = csx->GetPropertyByType(CSProperties::CONDUCTINGSHEET);
	for (CSProperties* prop : props)
		for (size_t i=0; i<prop->GetQtyPrimitives(); ++i)
			if (prop->GetPrimitive(i)->GetDimension()==2)
				sheets.insert(prop->GetPrimitive(i));
	return sheets;
}

bool Operator_Ext_SurfaceImpedance::UsesSurfaceImpedance(CSPropConductingSheet* prop, CSPrimitives* prim, const std::set<CSPrimitives*>& sheets)
{
	if ((prop==NULL) || (prim==NULL))
		return false;
	if (sheets.count(prim)==0)
		return true; // a body
	// a sheet only for its roughness
	return prop->GetRoughness()>0;
}

bool Operator_Ext_SurfaceImpedance::IsConductor(const double* coord, const std::vector<CSPrimitives*>& prims) const
{
	CSPrimitives* prim = NULL;
	CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, prims, false, &prim);
	return UsesSurfaceImpedance(dynamic_cast<CSPropConductingSheet*>(prop), prim, m_Sheets);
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

bool Operator_Ext_SurfaceImpedance::AddContributions(int n, const unsigned int* pos, const double* coord, CSPropConductingSheet* prop, const std::vector<CSPrimitives*>& prims, ThreadScan& ts, LineScan& ls, std::vector<Contribution>& contrib) const
{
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
	bool thin[2];
	double thick[2] = {-1, -1};
	for (int m=0; m<2; ++m)
	{
		int d = dirs[m];
		p[0]=coord[0]; p[1]=coord[1]; p[2]=coord[2];
		p[d] = coord[d] + off[d][0];
		thin[m] = !IsConductor(p, prims);
		p[d] = coord[d] + off[d][1];
		thin[m] = thin[m] && !IsConductor(p, prims);
	}

	bool missingThickness = false;
	// walk the four half segments of the dual face boundary, from the edge to the neighbouring cell centres
	for (int m=0; m<2; ++m)
	{
		int d = dirs[m];   // segment direction
		int e = dirs[1-m]; // the other direction, normal of a face lying along the segment
		for (int s=0; s<2; ++s)
		{
			double Lin = Arc(d, coord, InsideLength(coord, d, 2*s-1, h[d][s], prims));
			if (Lin<=0)
				continue;
			if (thin[1-m])
			{
				// a sheet: both faces open, thickness of the body along e
				// the drawing tolerance makes a body appear larger by tol on either side
				if (thick[1-m]<0)
					thick[1-m] = std::max(0.0, Arc(e, coord, InsideLength(coord, e, -1, h[e][0], prims) + InsideLength(coord, e, +1, h[e][1], prims)) - 2*tol)*delta;
				double t = thick[1-m];
				if (t <= tol*delta)
					t = prop->GetThickness(); // a 2D primitive
				if (t<=0)
				{
					missingThickness = true;
					continue;
				}
				Contribution c;
				c.fit = GetFitKey(prop, t);
				c.weight = 2*Lin/len;
				contrib.push_back(c);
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
			contrib.push_back(c);
		}
	}
	if (missingThickness && contrib.empty())
		++ls.numNoThickness;
	return !contrib.empty();
}

void Operator_Ext_SurfaceImpedance::ScanLine(unsigned int x, bool pec_only, ArrayLib::ArrayNIJK<int8_t>& state, ThreadScan& ts, LineScan& ls)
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
				state(n, pos[0], pos[1], pos[2]) = 0;
				if (m_Op->GetYeeCoords(n,pos,coord,false)==false)
					continue;

				CSProperties* prop = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, vPrims, false, &prim);
				CSPropConductingSheet* cs_prop = dynamic_cast<CSPropConductingSheet*>(prop);
				if (!UsesSurfaceImpedance(cs_prop, prim, m_Sheets))
					continue;
				ls.used.insert(prim);

				state(n, pos[0], pos[1], pos[2]) = 1;
				if (!pec_only && !disable_edge && (cs_prop->GetConductivity()>0) && AddContributions(n, pos, coord, cs_prop, vPrims, ts, ls, contrib[n]))
				{
					state(n, pos[0], pos[1], pos[2]) = 2;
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

bool Operator_Ext_SurfaceImpedance::BuildExtension()
{
	double dT = m_Op->GetTimestep();
	unsigned int pos[] = {0,0,0};
	unsigned int numLines[3] = {m_Op->GetNumberOfLines(0,true),m_Op->GetNumberOfLines(1,true),m_Op->GetNumberOfLines(2,true)};

	// without a max. frequency there is no fit: PEC
	bool pec_only = (m_f_max<=0);
	if (!pec_only)
		m_w_k = SurfaceImpedance::CornerFrequencies(m_f_max, m_NumBranches);
	m_Fits.clear();
	m_FitThickness.clear();
	m_FitIndex.clear();
	m_numSurface = m_numFinite = m_numPEC = m_numH = m_numNoThickness = 0;
	m_Sheets = SheetPrimitives(m_Op->GetGeometryCSX());

	m_Order = 0;
	// 0: not of this extension, 1: inside a body (PEC), 2: surface edge
	ArrayLib::ArrayNIJK<int8_t> state("state", numLines);

	// the x lines one by one to the build threads as they get done, the results joined in x order:
	// the same as on one thread
	unsigned int numThreads = m_Op->GetBuildThreads();
	std::vector<ThreadScan> ts(numThreads);
	std::vector<LineScan> ls(numLines[0]);
	ParallelForEach(numLines[0], numThreads, [&](unsigned int t, size_t x) {
		ScanLine(x, pec_only, state, ts[t], ls[x]);
	});
	ts.clear();

	std::vector<unsigned int> v_pos[3];
	std::vector< std::array<std::vector<Contribution>,3> > v_contrib;
	// the fits in the order the edges need them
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
					const FitKey& key = ls[x].contrib[i][n][c].fit;
					if (m_FitIndex.insert(std::make_pair(key, (int)fitKeys.size())).second)
						fitKeys.push_back(key);
				}
		v_contrib.insert(v_contrib.end(), ls[x].contrib.begin(), ls[x].contrib.end());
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

	size_t numLM = v_pos[0].size();
	if (numLM==0)
		return false;

	m_Fits.resize(fitKeys.size());
	m_FitThickness.resize(fitKeys.size());
	ParallelForEach(fitKeys.size(), numThreads, [&](unsigned int, size_t f) {
		CSPropConductingSheet* prop = fitKeys[f].prop;
		m_FitThickness[f] = FitThickness(fitKeys[f]);
		m_Fits[f] = SurfaceImpedance::FitFace(prop->GetConductivity(), m_FitThickness[f], std::max(prop->GetRoughness(), 0.0), m_f_max, m_w_k);
	});
	for (size_t f=0; f<m_Fits.size(); ++f)
		if (m_Fits[f].a.empty())
			cerr << "Operator_Ext_SurfaceImpedance::BuildExtension: Error: the surface impedance fit failed for \""
				 << fitKeys[f].prop->GetName() << "\" (conductivity " << fitKeys[f].prop->GetConductivity()
				 << " S/m, roughness " << fitKeys[f].prop->GetRoughness() << " m), its edges fall back to PEC!" << endl;

	m_Order = m_NumBranches;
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

	std::vector<double> a(m_Order);
	for (size_t i=0; i<numLM; ++i)
	{
		pos[0]=v_pos[0].at(i); pos[1]=v_pos[1].at(i); pos[2]=v_pos[2].at(i);
		for (int n=0; n<3; ++n)
		{
			for (int o=0; o<m_Order; ++o)
			{
				v_int_ADE[o][n][i] = 0;
				v_ext_ADE[o][n][i] = 0;
			}
			const std::vector<Contribution>& contrib = v_contrib.at(i)[n];
			if (contrib.empty())
				continue;
			bool failed = false;
			for (size_t c=0; c<contrib.size(); ++c)
				failed = failed || m_Fits.at(m_FitIndex.at(contrib[c].fit)).a.empty();
			if (failed)
			{
				state(n, pos[0], pos[1], pos[2]) = 1;
				m_Op->SetVV(n,pos[0],pos[1],pos[2], 0 );
				m_Op->SetVI(n,pos[0],pos[1],pos[2], 0 );
				++m_Op->m_Nr_PEC[n];
				++m_numPEC;
				continue;
			}
			++m_numSurface;

			// edge admittance: sum of the face admittances times width/length, all fits share the corner frequencies
			double G = 0;
			bool finite = false;
			for (int o=0; o<m_Order; ++o)
				a[o] = 0;
			for (size_t c=0; c<contrib.size(); ++c)
			{
				int f = m_FitIndex.at(contrib[c].fit);
				const SurfaceImpedance::Fit& fit = m_Fits.at(f);
				G += contrib[c].weight*fit.G;
				for (int o=0; o<m_Order; ++o)
					a[o] += contrib[c].weight*fit.a[o];
				finite = finite || (m_FitThickness.at(f)<INFINITY);
			}
			if (finite)
				++m_numFinite;

			// branch o: R = 1/a, L = 1/(a w_k), stabilized by an additional capacitance as in Operator_Ext_ConductingSheet
			double sumInvL = 0, maxInvL = 0;
			for (int o=0; o<m_Order; ++o)
			{
				sumInvL += a[o]*m_w_k[o];
				maxInvL = std::max(maxInvL, a[o]*m_w_k[o]);
			}
			FDTD_FLOAT C0, G0;
			m_Op->GetECPair(0, n, pos, C0, G0);
			const double ec[4] = {C0 + dT*dT/4.0*(16.0*maxInvL + sumInvL), G0 + G, 0, 0};
			m_Op->SetEC(n, pos, (1u<<Operator::EC_CAP) | (1u<<Operator::EC_CON), ec);
			m_Op->Calc_ECOperatorPos(n,pos);

			for (int o=0; o<m_Order; ++o)
			{
				double wdt = m_w_k[o]*dT;
				v_int_ADE[o][n][i] = (2.0-wdt)/(2.0+wdt);
				v_ext_ADE[o][n][i] = a[o]*wdt/(1.0+wdt/2.0)*m_Op->GetVI(n,pos[0],pos[1],pos[2]);
			}
		}
	}

	// the tangential H inside the body, between surface and PEC edges, would add the inductance of
	// a half cell in parallel to the surface admittance: switch it off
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
						int8_t s[4] = {state(nPP,pos[0],pos[1],pos[2]), state(nPP,pP[0],pP[1],pP[2]),
									   state(nP,pos[0],pos[1],pos[2]), state(nP,pPP[0],pPP[1],pPP[2])};
						if ((s[0]==0) || (s[1]==0) || (s[2]==0) || (s[3]==0))
							continue;
						if ((s[0]==2) && (s[1]==2) && (s[2]==2) && (s[3]==2))
							continue;
						m_Op->SetII(n,pos[0],pos[1],pos[2], 0 );
						m_Op->SetIV(n,pos[0],pos[1],pos[2], 0 );
						++numH[t];
					}
	});
	for (unsigned int t=0; t<numThreads; ++t)
		m_numH += numH[t];

	cout << "Operator_Ext_SurfaceImpedance: " << m_Fits.size() << " surface impedance fit(s), " << m_Order << " branches, f_max " << m_f_max/1e9 << " GHz:" << endl;
	for (size_t f=0; f<m_Fits.size(); ++f)
	{
		const SurfaceImpedance::Fit& fit = m_Fits.at(f);
		cout << "  face thickness ";
		if (m_FitThickness.at(f)<INFINITY)
			cout << m_FitThickness.at(f)*1e6 << " um";
		else
			cout << "inf";
		if (fit.a.empty())
		{
			cout << ": fit failed, PEC" << endl;
			continue;
		}
		cout << ": max. error Re(Zs) " << fit.err_re*100 << "%, Im(Zs) " << fit.err_im*100 << "%";
		if (fit.d_ref>0)
			cout << ", referenced " << fit.d_ref*1e6 << " um outside the mean surface";
		cout << endl;
	}
	return true;
}

void Operator_Ext_SurfaceImpedance::ShowStat(std::ostream &ostr) const
{
	Operator_Extension::ShowStat(ostr);
	ostr << " Surface impedance branches\t: " << m_Order << endl;
	ostr << " Surface edges\t\t\t: " << m_numSurface << " (" << m_numFinite << " of finite thickness)" << endl;
	ostr << " PEC edges inside\t\t: " << m_numPEC << endl;
	ostr << " Disabled H edges inside\t: " << m_numH << endl;
}
