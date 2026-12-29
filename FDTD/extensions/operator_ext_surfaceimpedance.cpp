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
#include "operator_ext_excitation.h"
#include "tools/constants.h"
#include "tools/useful.h"

#include "CSPropConductingSheet.h"
#include "CSPropMetal.h"

#include <atomic>
#include <cmath>
#include <iterator>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>

using std::cerr;
using std::cout;
using std::endl;

Operator_Ext_SurfaceImpedance::Operator_Ext_SurfaceImpedance(Operator* op, double f_max) : Operator_Ext_LorentzMaterial(op)
{
	m_f_max = f_max;
	m_numSurface = m_numPEC = m_numH = 0;
}

Operator_Ext_SurfaceImpedance::Operator_Ext_SurfaceImpedance(Operator* op, Operator_Ext_SurfaceImpedance* op_ext) : Operator_Ext_LorentzMaterial(op, op_ext)
{
	m_f_max = op_ext->m_f_max;
	m_numSurface = m_numPEC = m_numH = 0;
}

Operator_Extension* Operator_Ext_SurfaceImpedance::Clone(Operator* op)
{
	return new Operator_Ext_SurfaceImpedance(op, this);
}

bool Operator_Ext_SurfaceImpedance::IsHandled(const Operator* op, CSPrimitives* prim)
{
	CSPropConductingSheet* prop = dynamic_cast<CSPropConductingSheet*>(prim->GetProperty());
	if (!prop || (prim->GetDimension()<2))
		return false;
	return (prim->GetDimension()==3) || (prop->GetRoughness()>0) || prop->GetSeamless(op->m_SeamlessMetal) || (prim->GetBoundBoxDimension()!=2);
}

Operator_Ext_SurfaceImpedance::FitKey Operator_Ext_SurfaceImpedance::GetFitKey(CSPropConductingSheet* prop, double thickness) const
{
	// beyond this thickness the impedance does not depend on it in the fitted band
	const double delta_lo = sqrt(2/(2*PI*m_f_max/1000*MUE0*prop->GetConductivity()));
	FitKey key = {prop, -1};
	if (thickness/2 < SurfaceImpedance::ProfileExtent*prop->GetRoughness() + 15*delta_lo)
		key.t_index = lround(log(std::max(thickness, 1e-9)/1e-9)/log(1.005));
	return key;
}

SurfaceImpedance::Fits Operator_Ext_SurfaceImpedance::FitFace(const FitKey& key) const
{
	const double thickness = (key.t_index<0) ? INFINITY : 1e-9*pow(1.005, key.t_index);
	return SurfaceImpedance::FitFace(key.prop->GetConductivity(), thickness, key.prop->GetRoughness(), m_f_max,
									 SurfaceImpedance::CornerFrequencies(m_f_max, NumBranches));
}

bool Operator_Ext_SurfaceImpedance::IsBorder(int n, const unsigned int pos[3]) const
{
	unsigned int first, last;
	for (int m=0; m<3; ++m)
	{
		if (m_Op->GetClosedMeshLines(m, first, last))
			continue;
		const unsigned int num = m_Op->GetNumberOfLines(m,true);
		const int lo = m_Op->GetBCSize(2*m), hi = m_Op->GetBCSize(2*m+1);
		if (((lo>0) && (pos[m]<=(unsigned int)lo)) || ((hi>0) && (pos[m]+hi+1>=num)))
			return true;
		// also the axis of a cylindrical mesh, it has an update of its own
		if ((m!=n) && ((pos[m]==0) || (pos[m]+1==num)))
			return true;
	}
	return false;
}

Operator_Ext_SurfaceImpedance::Wires Operator_Ext_SurfaceImpedance::FindWires(const SurfaceSnap& snap) const
{
	Wires wires;
	m_Op->ForSegments(snap, true, [&](size_t segment, int n, const unsigned int pos[3], CSPrimitives* owner) {
		// one wire per edge, the first one has the highest priority
		wires.emplace(3*m_Op->GetECIndex(pos)+n, snap.GetSurface(snap.GetSegments()[segment], owner));
	});
	return wires;
}

// a soft source on a conductor gives the voltage of the edge, the metal has none
bool Operator_Ext_SurfaceImpedance::IsFed(int n, const unsigned int pos[3], const std::vector<SurfaceSnap::Surface>& surfaces) const
{
	const auto source = m_Op->GetSourceEdges().find(3*m_Op->GetECIndex(pos)+n);
	if (source==m_Op->GetSourceEdges().end())
		return false;
	unsigned int edge[3] = {pos[0], pos[1], pos[2]};
	double coord[3];
	m_Op->GetYeeCoords(n, edge, coord, false);
	const CSProperties::PropertyType solid = (CSProperties::PropertyType)(CSProperties::MATERIAL | CSProperties::METAL);
	CSProperties* drawn = m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, solid);
	return (drawn && (drawn->GetType() & CSProperties::METAL)) || std::all_of(surfaces.begin(), surfaces.end(),
			[&](const SurfaceSnap::Surface& s) {return source->second>s.prim->GetPriority();});
}

bool Operator_Ext_SurfaceImpedance::GetContributions(const SurfaceSnap& snap, const Wires& wires, int n, const unsigned int pos[3], std::vector<Contribution>& contrib) const
{
	auto wire = wires.find(3*m_Op->GetECIndex(pos)+n);
	const bool faces = snap.IsConductorEdge(n, pos);
	if (!faces && (wire==wires.end()))
		return false;
	// the loss of the mesh faces, else that of a wire, never both
	std::vector<SurfaceSnap::Surface> surfaces;
	if (faces)
		surfaces = snap.GetSurfaces(n, pos);
	else
		surfaces.push_back(wire->second);

	const double delta = m_Op->GetGridDelta(), length = m_Op->GetEdgeLength(n, pos)/delta;
	if ((m_f_max<=0) || (length<=0) || IsBorder(n, pos) || IsFed(n, pos, surfaces))
		return true;
	for (const SurfaceSnap::Surface& s : surfaces)
	{
		CSPropConductingSheet* prop = dynamic_cast<CSPropConductingSheet*>(s.prim->GetProperty());
		// metal that does not fill a cell may be drawn with any thickness, e.g. to reach a mesh line
		const double thickness = (s.thin && (prop->GetThickness()>0)) ? prop->GetThickness() : s.thickness*delta;
		if ((thickness<=0) || (prop->GetConductivity()<=0) || (s.width<=0))
		{
			contrib.clear();
			return true;
		}
		// the steps of a tilted surface make the way of the current longer or its width smaller: the same loss as without them
		contrib.push_back(Contribution{GetFitKey(prop, thickness), s.width*s.steps/length});
	}
	return true;
}

bool Operator_Ext_SurfaceImpedance::HasLoss(int n, const unsigned int pos[3]) const
{
	size_t i;
	return FindNode(0, pos, i) && (v_int_ADE[0][n][i]!=0);
}

void Operator_Ext_SurfaceImpedance::AllocateBranches(const std::vector<Node>& nodes)
{
	m_Order = NumBranches;
	m_LM_Count.assign(m_Order, nodes.size());
	m_volt_ADE_On = new bool[m_Order];
	m_curr_ADE_On = new bool[m_Order];
	m_volt_Lor_ADE_On = new bool[m_Order];
	m_curr_Lor_ADE_On = new bool[m_Order];
	m_LM_pos = new unsigned int**[m_Order];
	v_int_ADE = new FDTD_FLOAT**[m_Order];
	v_ext_ADE = new FDTD_FLOAT**[m_Order];
	for (int o=0; o<m_Order; ++o)
	{
		m_volt_ADE_On[o] = true;
		m_curr_ADE_On[o] = false;
		m_volt_Lor_ADE_On[o] = false;
		m_curr_Lor_ADE_On[o] = false;
		m_LM_pos[o] = new unsigned int*[3];
		v_int_ADE[o] = new FDTD_FLOAT*[3];
		v_ext_ADE[o] = new FDTD_FLOAT*[3];
		for (int n=0; n<3; ++n)
		{
			m_LM_pos[o][n] = new unsigned int[nodes.size()];
			for (size_t i=0; i<nodes.size(); ++i)
				m_LM_pos[o][n][i] = nodes[i].pos[n];
			v_int_ADE[o][n] = new FDTD_FLOAT[nodes.size()]();
			v_ext_ADE[o][n] = new FDTD_FLOAT[nodes.size()]();
		}
	}
}

void Operator_Ext_SurfaceImpedance::SetBranches(size_t i, int n, const unsigned int pos[3], const std::vector<Contribution>& contrib)
{
	const double dT = m_Op->GetTimestep();
	// the branches of all surfaces are in parallel: they add up if they have the same corner frequencies
	SurfaceImpedance::GridErrors errors;
	for (const Contribution& c : contrib)
		errors.Add(m_Fits.at(c.fit));
	const int grid = errors.Best();
	const std::vector<double>& w_k = m_Fits.at(contrib.front().fit)[grid].w_k;
	double G = 0;
	std::vector<double> a(m_Order, 0.0);
	for (const Contribution& c : contrib)
	{
		const SurfaceImpedance::Fit& fit = m_Fits.at(c.fit)[grid];
		G += c.weight*fit.G;
		for (int o=0; o<m_Order; ++o)
			a[o] += c.weight*fit.a[o];
	}

	// branch o: R = 1/a, L = 1/(a w_k). Their explicit update with this capacitance is the trapezoidal rule, stable as it is
	double sumInvL = 0;
	for (int o=0; o<m_Order; ++o)
		sumInvL += a[o]*w_k[o];
	FDTD_FLOAT C0, G0;
	m_Op->GetECPair(0, n, pos, C0, G0);
	const double ec[4] = {C0 + dT*dT/4.0*sumInvL, G0 + G, 0, 0};
	m_Op->SetEC(n, pos, (1u<<Operator::EC_CAP) | (1u<<Operator::EC_CON), ec);
	// the coefficients of the current stay as they are, with the boundary conditions
	const FDTD_FLOAT ii = m_Op->GetII(n,pos[0],pos[1],pos[2]), iv = m_Op->GetIV(n,pos[0],pos[1],pos[2]);
	unsigned int p[3] = {pos[0], pos[1], pos[2]};
	m_Op->Calc_ECOperatorPos(n, p);
	if (m_Op->GetII(n,pos[0],pos[1],pos[2])!=ii)
		m_Op->SetII(n,pos[0],pos[1],pos[2], ii);
	if (m_Op->GetIV(n,pos[0],pos[1],pos[2])!=iv)
		m_Op->SetIV(n,pos[0],pos[1],pos[2], iv);

	for (int o=0; o<m_Order; ++o)
	{
		const double wdt = w_k[o]*dT;
		v_int_ADE[o][n][i] = (2.0-wdt)/(2.0+wdt);
		v_ext_ADE[o][n][i] = a[o]*wdt/(1.0+wdt/2.0)*m_Op->GetVI(n,pos[0],pos[1],pos[2]);
	}
}

bool Operator_Ext_SurfaceImpedance::BuildExtension()
{
	m_Order = 0;
	m_numSurface = m_numPEC = m_numH = 0;
	m_Fits.clear();

	std::vector<CSPrimitives*> conductors;
	for (CSProperties* prop : m_Op->GetGeometryCSX()->GetPropertyByType(CSProperties::CONDUCTINGSHEET))
	{
		const double rq = dynamic_cast<CSPropConductingSheet*>(prop)->GetRoughness();
		if (!((rq>=0) && (rq<MaxRoughness)))
		{
			std::ostringstream msg;
			msg << "the roughness of the conductor \"" << prop->GetName() << "\" is " << rq
				<< " m, it must be the rms height in m and below " << MaxRoughness << " m";
			throw std::runtime_error(msg.str());
		}
		for (CSPrimitives* prim : prop->GetAllPrimitives())
			if (IsHandled(m_Op, prim))
				conductors.push_back(prim);
	}
	std::vector<CSPrimitives*> seamless = m_Op->GetSeamlessMetal();      // a sheet on it is meshed here
	if (conductors.empty() && seamless.empty())
		return false;
	std::set<CSProperties*> lossless;
	for (CSPrimitives* prim : conductors)
	{
		CSPropConductingSheet* prop = dynamic_cast<CSPropConductingSheet*>(prim->GetProperty());
		if (((prop->GetConductivity()<=0) || ((prim->GetDimension()==2) && (prop->GetThickness()<=0))) && lossless.insert(prop).second)
			cerr << "Operator_Ext_SurfaceImpedance: Warning: Zero conductivity or thickness in conducting sheet \"" << prop->GetName() << "\"... fallback to PEC!" << endl;
	}
	if (m_f_max<=0)
		cerr << "Operator_Ext_SurfaceImpedance: Warning: no max. frequency of the excitation, conductors fall back to PEC!" << endl;
	const std::unique_ptr<SurfaceSnap> snap = m_Op->CreateSurfaceSnap();
	snap->Run(conductors, true, seamless);
	const Wires wires = FindWires(*snap);

	// the edges, line by line on several threads and put together in order
	const unsigned int numLines[3] = {m_Op->GetNumberOfLines(0,true), m_Op->GetNumberOfLines(1,true), m_Op->GetNumberOfLines(2,true)};
	const unsigned int numThreads = m_Op->GetBuildThreads();
	const CSProperties::PropertyType solid = (CSProperties::PropertyType)(CSProperties::MATERIAL | CSProperties::METAL);
	struct Line
	{
		std::vector<Node> nodes;
		unsigned int numPEC[3] = {0, 0, 0};
		std::set<CSPrimitives*> small;
		std::vector<SurfaceSnap::Edge> fed;     // PEC with a soft source
		std::unordered_set<size_t> taken;       // the conductor wins over the source
	};
	std::vector<Line> lines(numLines[0]);
	std::atomic<size_t> numH(0);
	ParallelForEach(numLines[0], numThreads, [&](unsigned int, size_t x) {
		Line& line = lines[x];
		unsigned int pos[3] = {(unsigned int)x, 0, 0};
		double coord[3];
		for (pos[1]=0; pos[1]<numLines[1]; ++pos[1])
		{
			std::vector<CSPrimitives*> vPrims;
			if (snap->HasEdgePrimitives())
				vPrims = m_Op->GetPrimitivesBoundBox(pos[0], pos[1], -1, solid);
			for (pos[2]=0; pos[2]<numLines[2]; ++pos[2])
			{
				Node node = {{pos[0], pos[1], pos[2]}, {}};
				bool surface = false;
				for (int n=0; n<3; ++n)
				{
					if (snap->IsInside(n, pos))
					{
						m_Op->SetII(n, pos[0], pos[1], pos[2], 0);
						m_Op->SetIV(n, pos[0], pos[1], pos[2], 0);
						++numH;
					}
					// a lumped element replaces the metal, and other metal stays PEC
					if (m_Op->IsLumpedEdge(n, pos) || ((m_Op->GetVV(n, pos[0], pos[1], pos[2])==0) && (m_Op->GetVI(n, pos[0], pos[1], pos[2])==0)))
						continue;
					bool conductor = GetContributions(*snap, wires, n, pos, node.contrib[n]);
					if (!conductor && !vPrims.empty() && m_Op->GetYeeCoords(n, pos, coord, false))
					{
						// too small for a mesh face: its edges, as for any metal
						CSPrimitives* prim = NULL;
						m_Op->GetGeometryCSX()->GetPropertyByCoordPriority(coord, vPrims, false, &prim);
						conductor = prim && IsHandled(m_Op, prim) && !snap->IsSnapped(prim);
						if (conductor)
							line.small.insert(prim);
					}
					const size_t key = 3*m_Op->GetECIndex(pos)+n;
					const bool source = m_Op->GetSourceEdges().count(key)>0;
					if (!node.contrib[n].empty())
					{
						surface = true;
						if (source)
							line.taken.insert(key);
					}
					else if (conductor)
					{
						m_Op->SetPEC(n, pos);
						++line.numPEC[n];
						if (source)
							line.fed.push_back(SurfaceSnap::Edge{n, {pos[0], pos[1], pos[2]}});
					}
				}
				if (surface)
					line.nodes.push_back(std::move(node));
			}
		}
	});
	m_numH = numH;
	std::vector<Node> nodes;
	std::set<CSPrimitives*> small;
	std::unordered_set<size_t> taken;
	// a material around the conductor was built with the coefficients that change here
	std::vector<Operator_Ext_Dispersive*> materials;
	for (size_t i=0; i<m_Op->GetNumberOfExtentions(); ++i)
		if (auto* ext = dynamic_cast<Operator_Ext_Dispersive*>(m_Op->GetExtension(i)))
			if (ext!=this)
				materials.push_back(ext);
	for (Line& line : lines)
	{
		taken.insert(line.taken.begin(), line.taken.end());
		for (const SurfaceSnap::Edge& e : line.fed)
			for (Operator_Ext_Dispersive* ext : materials)
				ext->ClearEdge(e.n, e.pos);
		std::move(line.nodes.begin(), line.nodes.end(), std::back_inserter(nodes));
		small.insert(line.small.begin(), line.small.end());
		for (int n=0; n<3; ++n)
		{
			m_Op->m_Nr_PEC[n] += line.numPEC[n];
			m_numPEC += line.numPEC[n];
		}
		line = Line();
	}
	for (CSPrimitives* prim : small)
	{
		prim->SetPrimitiveUsed(true);
		cerr << "Operator_Ext_SurfaceImpedance: Warning: the conductor \"" << prim->GetProperty()->GetName() << "\" (primitive ID: " << prim->GetID()
			 << ") is too small for the mesh, fallback to PEC!" << endl;
	}
	if (!taken.empty())
	{
		m_Op->GetExcitationExtension()->RemoveVoltages(taken);
		if (g_settings.GetVerboseLevel()>0)
			cout << "Operator_Ext_SurfaceImpedance: the conductors take " << taken.size() << " edges of a source next to them" << endl;
	}
	if (nodes.empty())
		return false;

	// one fit for each kind of surface
	for (const Node& node : nodes)
		for (const std::vector<Contribution>& contrib : node.contrib)
			for (const Contribution& c : contrib)
				m_Fits[c.fit];
	std::vector<std::pair<const FitKey, SurfaceImpedance::Fits>*> fits;
	for (auto& fit : m_Fits)
		fits.push_back(&fit);
	ParallelForEach(fits.size(), numThreads, [&](unsigned int, size_t i) {
		fits[i]->second = FitFace(fits[i]->first);
	});
	double error[2] = {0, 0};
	for (const auto* fit : fits)
	{
		SurfaceImpedance::GridErrors errors;
		errors.Add(fit->second);
		const SurfaceImpedance::Fit& best = fit->second[errors.Best()];
		if (best.a.empty())
			throw std::runtime_error("the fit of the surface impedance failed for the conductor \"" + fit->first.prop->GetName() + "\"");
		error[0] = std::max(error[0], best.err_re);
		error[1] = std::max(error[1], best.err_im);
	}
	if (g_settings.GetVerboseLevel()>0)
		cout << "Operator_Ext_SurfaceImpedance: " << fits.size() << " fits up to " << m_f_max/1e9 << " GHz, max. error Re(Zs) " << error[0]*100
			 << " %, Im(Zs) " << error[1]*100 << " %" << endl;

	AllocateBranches(nodes);
	for (size_t i=0; i<nodes.size(); ++i)
		for (int n=0; n<3; ++n)
			if (!nodes[i].contrib[n].empty())
			{
				for (Operator_Ext_Dispersive* ext : materials)
					ext->ClearEdge(n, nodes[i].pos);
				SetBranches(i, n, nodes[i].pos, nodes[i].contrib[n]);
				++m_numSurface;
			}
	m_Fits.clear();
	return true;
}

void Operator_Ext_SurfaceImpedance::ShowStat(std::ostream &ostr) const
{
	Operator_Extension::ShowStat(ostr);
	ostr << " Surface impedance branches\t: " << m_Order << endl;
	ostr << " Surface edges\t\t\t: " << m_numSurface << endl;
	ostr << " PEC edges inside\t\t: " << m_numPEC << endl;
	ostr << " Disabled H edges inside\t: " << m_numH << endl;
}
