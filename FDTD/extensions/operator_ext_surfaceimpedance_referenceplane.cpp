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
#include "tools/constants.h"
#include "tools/linear_algebra.h"

#include <algorithm>
#include <iostream>
#include <numeric>
#include <stdexcept>

// Temporary topology and inductances for one operator build.
struct Operator_Ext_SurfaceImpedance::ReferencePlane
{
	static constexpr int MaxIterations = 40;
	using Position = std::array<unsigned int,3>;
	using Edge = std::pair<int,Position>;

	struct Current
	{
		int dir;
		Position pos;
		size_t group = 0;
		size_t local = 0;
		FDTD_FLOAT inductance = 0;
	};

	struct Branch
	{
		size_t current;
		int sign;
	};

	struct Node
	{
		double inductance;
		std::vector<Branch> branches;
	};

	struct Group
	{
		std::vector<size_t> currents;
		std::vector<size_t> nodes;
		double scale = 1;

		void ReduceCompensation(int iteration)
		{
			scale = (iteration+1<MaxIterations) ? scale/2 : 0;
		}
	};

	explicit ReferencePlane(Operator* op) : m_Op(op) {}

	Operator* m_Op;
	std::vector<Current> currents;
	std::vector<Node> nodes;
	std::vector<Group> groups;

	// Visit the four E edges around a current, clipping at mesh boundaries.
	template<typename Visit>
	void ForEachLoopEdge(int dir, const Position& pos, Visit visit) const
	{
		for (int j=0; j<4; ++j)
		{
			int n = (dir+1+j/2)%3;
			int off = (dir+2-j/2)%3;
			Position q = pos;
			if (j%2)
				++q[off];
			if (q[off]<m_Op->GetNumberOfLines(off,true))
				visit(n, q);
		}
	}

	void CollectCompensationNodes(const std::vector<unsigned int>* v_pos, const Contributions& v_contrib,
	                              const EdgeStates& state)
	{
		// Only adjust lossless currents advanced by the main update.
		auto PlainH = [this](int dir, const unsigned int* p) {
			return (m_Op->GetII(dir,p[0],p[1],p[2])==1) && (m_Op->GetIV(dir,p[0],p[1],p[2])>0);
		};
		std::map<Edge,size_t> index;
		auto addBranch = [&](Node& node, int n, int dir, const Position& pos, bool forward) {
			auto entry = index.try_emplace({dir, pos}, currents.size());
			if (entry.second)
				currents.push_back({dir, pos});
			const size_t k = entry.first->second;
			for (const Branch& branch : node.branches)
				if (branch.current==k)
					return;
			const int sign = ((dir==(n+2)%3)==forward) ? 1 : -1;
			node.branches.push_back({k, sign});
		};

		for (size_t i=0; i<v_contrib.size(); ++i)
		{
			const Position pos = {v_pos[0].at(i), v_pos[1].at(i), v_pos[2].at(i)};
			for (int n=0; n<3; ++n)
			{
				if (state(n, pos[0], pos[1], pos[2])!=EdgeState::Surface)
					continue;
				double sw = 0, swd = 0;
				for (const Contribution& c : v_contrib[i][n])
				{
					sw += c.weight;
					swd += c.weight*std::max(c.d_ref, 0.0);
				}
				if ((sw<=0) || (swd<=0))
					continue;
				Node node = {MUE0*swd/(sw*sw), {}};
				for (const Contribution& c : v_contrib[i][n])
				{
					if (c.h_dir<0)
						continue;
					const unsigned int* p = c.h_pos;
					if (!PlainH(c.h_dir, p))
						continue;
					addBranch(node, n, c.h_dir, {p[0],p[1],p[2]}, p[c.h_axis]==pos[c.h_axis]);
				}
				// Include currents around a sheet border if this is their only surface edge.
				for (int j=0; j<4; ++j)
				{
					int dir = (j<2) ? (n+1)%3 : (n+2)%3;    // H_nP, H_nPP
					int off = (j<2) ? (n+2)%3 : (n+1)%3;    // its offset from the edge
					bool forward = (j%2==0);
					Position p = pos;
					if (!forward)
					{
						if (p[off]==0)
							continue;
						--p[off];
					}
					if (p[off]+1>=m_Op->GetNumberOfLines(off,true))
						continue;
					if (!PlainH(dir, p.data()))
						continue;
					bool alone = true;
					ForEachLoopEdge(dir, p, [&](int en, const Position& q) {
						if ((en!=n || q!=pos) && state(en,q[0],q[1],q[2])==EdgeState::Surface)
							alone = false;
					});
					if (alone)
						addBranch(node, n, dir, p, forward);
				}
				if (!node.branches.empty())
					nodes.push_back(std::move(node));
			}
		}
	}

	void BuildCouplingGroups()
	{
		// Union currents sharing an edge, then number groups in discovery order.
		std::vector<size_t> parent(currents.size());
		std::iota(parent.begin(), parent.end(), size_t{0});
		auto root = [&parent](size_t k) {
			while (parent[k]!=k)
				k = parent[k] = parent[parent[k]];
			return k;
		};
		for (const Node& node : nodes)
			for (size_t b=1; b<node.branches.size(); ++b)
				parent[root(node.branches[b].current)] = root(node.branches[0].current);
		std::map<size_t,size_t> rootGroup;
		for (size_t k=0; k<currents.size(); ++k)
		{
			auto entry = rootGroup.try_emplace(root(k), groups.size());
			if (entry.second)
				groups.emplace_back();
			Current& h = currents[k];
			h.group = entry.first->second;
			Group& group = groups[h.group];
			h.local = group.currents.size();
			group.currents.push_back(k);

			FDTD_FLOAT resistance;
			m_Op->GetECPair(1, h.dir, h.pos.data(), h.inductance, resistance);
		}
		for (size_t i=0; i<nodes.size(); ++i)
		{
			const Current& h = currents[nodes[i].branches.front().current];
			groups[h.group].nodes.push_back(i);
		}
	}

	std::vector<double> InductanceMatrix(const Group& g) const
	{
		const size_t m = g.currents.size();
		std::vector<double> M(m*m, 0.0);
		for (size_t a=0; a<m; ++a)
			M[a*m+a] = currents[g.currents[a]].inductance;
		for (size_t i : g.nodes)
			for (const Branch& a : nodes[i].branches)
				for (const Branch& b : nodes[i].branches)
				{
					const size_t row = currents[a.current].local;
					const size_t col = currents[b.current].local;
					M[row*m+col] -= g.scale*nodes[i].inductance*a.sign*b.sign;
				}
		return M;
	}

	// The timestep check needs a diagonal lower bound on M. For each edge,
	// Cauchy-Schwarz gives X s s^T <= t diag(L), where t = X sum(1/L).
	std::vector<double> InductanceBound(const Group& g) const
	{
		const size_t m = g.currents.size();
		std::vector<double> t(m, 0.0), lower(m);
		for (size_t i : g.nodes)
		{
			double sum = 0;
			for (const Branch& a : nodes[i].branches)
				sum += 1.0/currents[a.current].inductance;
			for (const Branch& a : nodes[i].branches)
				t[currents[a.current].local] += g.scale*nodes[i].inductance*sum;
		}
		for (size_t a=0; a<m; ++a)
			lower[a] = currents[g.currents[a]].inductance*(1 - t[a]);
		return lower;
	}

	void SetInductances(const Group& g, bool compensated)
	{
		const auto lower = compensated ? InductanceBound(g) : std::vector<double>();
		for (size_t a=0; a<g.currents.size(); ++a)
		{
			const Current& h = currents[g.currents[a]];
			const double ec[4] = {0, 0, compensated ? lower[a] : h.inductance, 0};
			m_Op->SetEC(h.dir, h.pos.data(), 1u<<Operator::EC_IND, ec);
		}
	}

	void LimitInductanceCompensation()
	{
		for (Group& g : groups)
			for (int iter=0; iter<MaxIterations; ++iter)
			{
				const auto lower = InductanceBound(g);
				bool positive = true;
				for (size_t a=0; a<lower.size(); ++a)
					positive = positive && (lower[a] > 0.01*currents[g.currents[a]].inductance);
				if (positive)
					break;
				g.ReduceCompensation(iter);
			}
	}

	double TimestepWeight(int n, const unsigned int* pos) const
	{
		// the sum w of Operator::CalcTimestep_Var3() at the E edge (n,pos): stable while dT <= 2/sqrt(w)
		auto L = [this](int d, const unsigned int* p) {return (double)m_Op->GetEC(Operator::EC_IND, d, p);};
		auto C = [this](int d, const unsigned int* p) {return (double)m_Op->GetEC(Operator::EC_CAP, d, p);};
		// the neighbours, clamped into the mesh at its borders, as Operator::GetShiftedPos()
		auto shift = [this, pos](int a, int step, unsigned int* q) {
			q[0] = pos[0]; q[1] = pos[1]; q[2] = pos[2];
			q[a] = (unsigned int)std::min(std::max((int)pos[a] + step, 0), (int)m_Op->GetNumberOfLines(a,true)-1);
		};
		int nP = (n+1)%3, nPP = (n+2)%3;
		unsigned int pP[3], pPP[3], pN[3], pPm[3], pPPm[3];
		shift(nP, 1, pP);
		shift(nPP, 1, pPP);
		shift(n, 1, pN);
		shift(nP, -1, pPm);
		shift(nPP, -1, pPPm);
		const double Lpp_0 = L(nPP,pos), Lp_0 = L(nP,pos), Lpp_Pm = L(nPP,pPm), Lp_PPm = L(nP,pPPm);
		const double C_0 = C(n,pos), C_P = C(n,pP), C_PP = C(n,pPP), C_Pm = C(n,pPm), C_PPm = C(n,pPPm);
		const double Cp_0 = C(nP,pos), Cpp_0 = C(nPP,pos), Cp_N = C(nP,pN), Cpp_N = C(nPP,pN);
		double w = 1/(Lpp_0*C_P) + 1/(Lpp_0*C_0) + 1/(Lp_0*C_PP) + 1/(Lp_0*C_0)
				 + 1/(Lpp_Pm*C_0) + 1/(Lpp_Pm*C_Pm) + 1/(Lp_PPm*C_0) + 1/(Lp_PPm*C_PPm);
		auto wt = [](double a, double b, double c, double d) {return a + b + c + d - 2*std::min(std::min(a,b), std::min(c,d));};
		w += wt(1/(Lpp_0*Cp_0), 1/(Lpp_Pm*Cp_0), 1/(Lp_0*Cpp_0), 1/(Lp_PPm*Cpp_0));
		w += wt(1/(Lpp_0*Cp_N), 1/(Lpp_Pm*Cp_N), 1/(Lp_0*Cpp_N), 1/(Lp_PPm*Cpp_N));
		return w;
	}

	void LimitTimestepCompensation()
	{
		struct Loop
		{
			std::set<size_t> groups;
			double maxWeight = 0;
		};
		std::map<Edge,Loop> loops;
		for (const Current& h : currents)
			ForEachLoopEdge(h.dir, h.pos, [&](int n, const Position& q) {
				loops[{n,q}].groups.insert(h.group);
			});

		// Record the original limits before installing the lower bounds.
		const double dT = m_Op->GetTimestep();
		for (auto& [edge, loop] : loops)
			loop.maxWeight = std::max(4/(dT*dT), TimestepWeight(edge.first, edge.second.data()));
		for (const Group& g : groups)
			SetInductances(g, true);

		for (int iter=0; iter<MaxIterations; ++iter)
		{
			// Check all edges before reducing each affected group once.
			std::set<size_t> affected;
			for (const auto& [edge, loop] : loops)
				if (TimestepWeight(edge.first, edge.second.data()) > loop.maxWeight)
					affected.insert(loop.groups.begin(), loop.groups.end());
			if (affected.empty())
				break;
			for (size_t i : affected)
			{
				groups[i].ReduceCompensation(iter);
				SetInductances(groups[i], true);
			}
		}
	}

	void ApplySingleCellCompensation(const Current& h)
	{
		// The lower bound is exact for a single current. Preserve the E coefficients.
		Position pos = h.pos;
		unsigned int* p = pos.data();
		const int dir = h.dir;
		const FDTD_FLOAT vv = m_Op->GetVV(dir,p[0],p[1],p[2]), vi = m_Op->GetVI(dir,p[0],p[1],p[2]);
		m_Op->Calc_ECOperatorPos(dir, p);
		if (m_Op->GetVV(dir,p[0],p[1],p[2])!=vv)
			m_Op->SetVV(dir,p[0],p[1],p[2], vv);
		if (m_Op->GetVI(dir,p[0],p[1],p[2])!=vi)
			m_Op->SetVI(dir,p[0],p[1],p[2], vi);
	}

	void BuildCoupledCorrection(const Group& g, CoupledH& out)
	{
		// Restore the original inductances for the main update. The engine
		// then adds (A-I) dI to its increments, with M A = dT diag(1/iv).
		SetInductances(g, false);
		const double dT = m_Op->GetTimestep();
		const size_t m = g.currents.size();
		std::vector<double> A(m*m, 0.0);
		for (size_t a=0; a<m; ++a)
		{
			const Current& h = currents[g.currents[a]];
			const auto& p = h.pos;
			A[a*m+a] = dT/m_Op->GetIV(h.dir, p[0], p[1], p[2]);
		}
		if (!LinearAlgebra::SolvePositiveDefinite(InductanceMatrix(g), A, m))
			throw std::runtime_error("Surface impedance inductance matrix is not positive definite");
		out.start.push_back(out.dir.size());
		out.cstart.push_back(out.C.size());
		for (size_t a=0; a<m; ++a)
		{
			const Current& h = currents[g.currents[a]];
			const auto& p = h.pos;
			out.dir.push_back(h.dir);
			for (int d=0; d<3; ++d)
				out.pos[d].push_back(p[d]);
			out.ii.push_back(m_Op->GetII(h.dir, p[0], p[1], p[2]));
			for (size_t b=0; b<m; ++b)
				out.C.push_back(A[a*m+b] - ((a==b) ? 1.0 : 0.0));
		}
	}
};

void Operator_Ext_SurfaceImpedance::CompensateReferencePlanes(const std::vector<unsigned int>* v_pos,
                                                              const Contributions& v_contrib, const EdgeStates& state)
{
	// The fit includes a layer of thickness d_ref outside the surface.
	// Remove its inductance X = mu0*d_ref*len/width from the adjacent H cell.
	// Faces sharing an edge share X, so their currents must be updated together
	// by Operator_Ext_SurfaceImpedanceH. The curl sets the coupling signs.
	ReferencePlane plane(m_Op);
	plane.CollectCompensationNodes(v_pos, v_contrib, state);
	plane.BuildCouplingGroups();
	plane.LimitInductanceCompensation();
	plane.LimitTimestepCompensation();

	m_CoupledH = CoupledH();
	m_numComp = plane.currents.size();
	m_numCompLimited = 0;
	for (const auto& group : plane.groups)
	{
		if (group.scale<1)
			m_numCompLimited += group.currents.size();
		if (group.currents.size()==1)
			plane.ApplySingleCellCompensation(plane.currents[group.currents.front()]);
		else
			plane.BuildCoupledCorrection(group, m_CoupledH);
	}
	m_numCoupled = m_CoupledH.dir.size();
	m_CoupledH.start.push_back(m_CoupledH.dir.size());
	m_CoupledH.cstart.push_back(m_CoupledH.C.size());
	if (m_numCompLimited>0)
		std::cerr << "Operator_Ext_SurfaceImpedance::BuildExtension: Warning: " << m_numCompLimited << " of " << m_numComp
			 << " H cells next to rough surfaces are too small for the reference plane of their surface impedance for the timestep: it is only partly compensated there, and the surface reactance comes out too large. A finer mesh at the surface helps." << std::endl;
}
