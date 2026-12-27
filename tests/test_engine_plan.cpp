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
  Tests for the plans of Engine_ThreadPool. The flat plan (Engine_Plan): in
  every half step each cell the engine updates is in exactly one box of
  exactly one thread, the voltages on [0, numLines), the currents on
  [0, numLines-1) per axis, and no thread gets more boxes than the plan has
  threads for. The blocked plans (Engine_BlockedPlan) by a stamp check: a
  time level per cell, each update checked to find the cell and its
  neighbours at the levels the Yee scheme needs, no cell touched by two
  threads in one phase, and every cell at k after the block. And the cells of
  the dispersive extensions in the flat sweep: every thread has its share of
  them, and does all updates of a cell.

  Build with -DOPENEMS_BUILD_TESTS=ON and run it through ctest:

    cmake -DOPENEMS_BUILD_TESTS=ON <the usual options> ..
    make && ctest --output-on-failure

  Exits non-zero and prints "FAIL: ..." per failed check.
*/

#include "FDTD/engine.h"
#include "FDTD/engine_plan.h"
#include "FDTD/excitation.h"
#include "FDTD/extensions/engine_extension.h"
#include "FDTD/extensions/operator_ext_debyematerial.h"
#include "FDTD/extensions/operator_ext_lorentzmaterial.h"
#include "FDTD/operator.h"

#include "ContinuousStructure.h"
#include "CSPrimBox.h"
#include "CSPropDebyeMaterial.h"
#include "CSPropLorentzMaterial.h"

#include <algorithm>
#include <array>
#include <iostream>
#include <memory>
#include <sstream>
#include <vector>

static int fails = 0;
#define CHECK(cond, msg) do { if (!(cond)) { std::cout << "FAIL: " << msg << "\n"; ++fails; } } while (0)

// count per cell how often the boxes of all threads cover it, and check each
// cell inside [0, numLines - last) once and none outside
static void CheckCover(const std::vector< std::vector<Engine_Box> >& boxes, const unsigned int numLines[3],
                       unsigned int last, const std::string& what)
{
	const unsigned int n0 = numLines[0], n1 = numLines[1], n2 = numLines[2];
	std::vector<int> count((size_t)n0*n1*n2, 0);
	bool inside = true;
	for (const std::vector<Engine_Box>& thread : boxes)
		for (const Engine_Box& b : thread)
		{
			for (int n=0; n<3; ++n)
				inside = inside && b.stop[n]<=numLines[n];
			if (!inside)
				break;
			for (unsigned int i=b.start[0]; i<b.stop[0]; ++i)
				for (unsigned int j=b.start[1]; j<b.stop[1]; ++j)
					for (unsigned int k=b.start[2]; k<b.stop[2]; ++k)
						++count[((size_t)i*n1 + j)*n2 + k];
		}
	CHECK(inside, what << ": a box reaches outside the domain");
	int bad = 0;
	for (unsigned int i=0; i<n0; ++i)
		for (unsigned int j=0; j<n1; ++j)
			for (unsigned int k=0; k<n2; ++k)
			{
				const bool updated = (i+last<n0) && (j+last<n1) && (k+last<n2);
				bad += count[((size_t)i*n1 + j)*n2 + k] != (updated ? 1 : 0);
			}
	CHECK(bad==0, what << ": " << bad << " cells not covered exactly once");
}

// the time levels of a block: a voltage at p (level t -> t+1) reads the currents at p and
// p-e_a (level t), a current at p (t -> t+1) the voltages at p and p+e_a (level t+1); along
// all three axes, which covers the curl of every component
static void CheckBlocked(const Engine_BlockedPlan& plan, const unsigned int numLines[3], const std::string& what)
{
	const unsigned int n0 = numLines[0], n1 = numLines[1], n2 = numLines[2];
	const size_t cells = (size_t)n0*n1*n2;
	std::vector<int> vlev(cells, 0), ilev(cells, 0);
	auto idx = [&](const unsigned int p[3]) {return ((size_t)p[0]*n1 + p[1])*n2 + p[2];};
	int bad = 0, race = 0;
	for (const auto& phase : plan.phases)
	{
		// who writes and who reads each cell in this phase, per field
		std::vector<int> writer[2] = {std::vector<int>(cells, -1), std::vector<int>(cells, -1)};
		std::vector<int> reader[2] = {std::vector<int>(cells, -1), std::vector<int>(cells, -1)};
		auto touch = [&](std::vector<int>& who, size_t i, int th) {
			if ((who[i]>=0) && (who[i]!=th)) return false;
			who[i] = th; return true;};
		for (size_t th=0; th<phase.size(); ++th)
			for (const Engine_Step& st : phase[th])
			{
				const unsigned int last = st.volt ? 0 : 1;
				for (int a=0; a<3; ++a)
					if (st.box.stop[a]+last>numLines[a])
						++bad;
				unsigned int p[3];
				for (p[0]=st.box.start[0]; p[0]<st.box.stop[0]; ++p[0])
					for (p[1]=st.box.start[1]; p[1]<st.box.stop[1]; ++p[1])
						for (p[2]=st.box.start[2]; p[2]<st.box.stop[2]; ++p[2])
						{
							const size_t i = idx(p);
							const int t = st.t;
							std::vector<int>& own = st.volt ? vlev : ilev;
							std::vector<int>& other = st.volt ? ilev : vlev;
							const int f = st.volt ? 0 : 1;
							if (own[i]!=t)
								++bad;
							if (!touch(writer[f], i, th) || ((reader[f][i]>=0) && (reader[f][i]!=(int)th)))
								++race;
							const int need = st.volt ? t : t+1;
							// the cell itself and its neighbours of the other field
							for (int a=-1; a<3; ++a)
							{
								unsigned int q[3] = {p[0], p[1], p[2]};
								if (a>=0)
								{
									if (st.volt) { if (q[a]==0) continue; --q[a]; }
									else         { ++q[a]; }
								}
								const bool exists = st.volt ? (q[0]+1<n0 && q[1]+1<n1 && q[2]+1<n2) : true;
								if (!exists)
									continue;   // a voltage on the last line of an axis has no current there
								const size_t j = idx(q);
								if (other[j]!=need)
									++bad;
								if ((writer[1-f][j]>=0) && (writer[1-f][j]!=(int)th))
									++race;
								reader[1-f][j] = (reader[1-f][j]<0 || reader[1-f][j]==(int)th) ? th : -2;
							}
							own[i] = t+1;
						}
			}
	}
	int unfinished = 0;
	for (unsigned int i=0; i<n0; ++i)
		for (unsigned int j=0; j<n1; ++j)
			for (unsigned int k=0; k<n2; ++k)
			{
				const unsigned int p[3] = {i, j, k};
				unfinished += vlev[idx(p)] != (int)plan.k;
				if ((i+1<n0) && (j+1<n1) && (k+1<n2))
					unfinished += ilev[idx(p)] != (int)plan.k;
			}
	CHECK(bad==0, what << ": " << bad << " updates out of order or out of the domain");
	CHECK(race==0, what << ": " << race << " cells touched by two threads in one phase");
	CHECK(unfinished==0, what << ": " << unfinished << " cells not at level k after the block");
}

// The hooks of a dispersive extension on fields of 1: each cell is updated by one thread alone, as by
// the box hooks, and the threads have equal shares, of at least 128 cells. The list of the second of
// three poles is the longest; the one of the first pole starts before it, the one of the third later,
// and both end before it.
static void CheckDispersive(bool debye)
{
	const unsigned int numLines[3] = {23, 11, 13};
	ContinuousStructure csx;
	csx.GetGrid()->SetDeltaUnit(1);
	for (int n=0; n<3; ++n)
		for (unsigned int i=0; i<numLines[n]; ++i)
			csx.GetGrid()->AddDiscLine(n, i);
	// the lines in x, and the poles as bits
	const int bodies[4][3] = {{1, 5, 1}, {7, 12, 2}, {14, 16, 7}, {18, 21, 2}};
	int voltages = 0, currents = 0;   // cells with a voltage or current in the bodies
	const int first = debye ? 0 : 494;   // the cells of the first body, if they are not in the longest list
	for (const auto& body : bodies)
	{
		CSPropDebyeMaterial* deb = new CSPropDebyeMaterial(csx.GetParameterSet());
		CSPropLorentzMaterial* lor = new CSPropLorentzMaterial(csx.GetParameterSet());
		deb->SetDispersionOrder(3);
		lor->SetDispersionOrder(3);
		for (int o=0; o<3; ++o)
			if (body[2] & (1<<o))
			{
				deb->SetEpsDelta(o, 1);
				deb->SetEpsRelaxTime(o, 1e-7);
				lor->SetEpsPlasmaFreq(o, 1e7);
				lor->SetMuePlasmaFreq(o, 1e7);
				lor->SetEpsLorPoleFreq(o, (o==1) ? 0 : 1e7);   // the second one is a Drude pole
				lor->SetMueLorPoleFreq(o, (o==1) ? 0 : 1e7);
			}
		CSProperties* prop = debye ? (CSProperties*)deb : lor;
		csx.AddProperty(prop);
		CSPrimBox* box = new CSPrimBox(csx.GetParameterSet(), prop);
		const double coord[6] = {(double)body[0], (double)body[1], 1, 9, 1, 11};
		for (int n=0; n<6; ++n)
			box->SetCoord(n, coord[n]);
		voltages += (body[1]-body[0]+1)*9*11 - 1;   // the last node has no edge in the body
		currents += debye ? 0 : (body[1]-body[0])*98 + 80;
	}
	Excitation exc;
	exc.SetupDiracPulse(1e6);
	std::unique_ptr<Operator> op(Operator::New());
	op->SetExcitationSignal(&exc);
	op->SetEngineType(Engine_Types::BASIC);
	op->SetGeometryCSX(&csx);
	op->AddExtension(debye ? (Operator_Extension*)new Operator_Ext_DebyeMaterial(op.get())
	                       : new Operator_Ext_LorentzMaterial(op.get()));
	op->CalcECOperator();

	typedef Engine_Extension Ext;
	void (Ext::*boxHooks[])(const Engine_Box&, unsigned int) = {&Ext::DoPreVoltageUpdatesBox,
		&Ext::DoPostVoltageUpdatesBox, &Ext::DoPreCurrentUpdatesBox, &Ext::Apply2VoltagesBox, &Ext::Apply2CurrentBox};
	void (Ext::*threadHooks[])(int) = {&Ext::DoPreVoltageUpdates, &Ext::DoPostVoltageUpdates,
		&Ext::DoPreCurrentUpdates, &Ext::Apply2Voltages, &Ext::Apply2Current};
	void (Ext::*hooks[])() = {&Ext::DoPreVoltageUpdates, &Ext::DoPostVoltageUpdates,
		&Ext::DoPreCurrentUpdates, &Ext::Apply2Voltages, &Ext::Apply2Current};
	const Engine_Box mesh = {{0, 0, 0}, {numLines[0], numLines[1], numLines[2]}};
	std::vector<float> all[2];   // the voltages and currents after the box hooks
	for (int threads : {-1, 0, 3, 40})   // -1: the box hooks, 0: the hooks without a thread number
	{
		std::unique_ptr<Engine> eng(Engine::New(op.get()));
		Ext* ext = eng->GetExtension(0);
		ext->PrepareBoxes(numLines);
		if (threads>0)
		{
			ext->SetNumberOfThreads(threads);
			ext->SetNumberOfThreads(0);   // ignored
		}
		const int num = std::max(threads, 1);
		auto call = [&](int hook, int t) {
			if (threads<0)
				(ext->*boxHooks[hook])(mesh, 0);
			else if (threads==0)
				(ext->*hooks[hook])();
			else
				(ext->*threadHooks[hook])(t);
		};
		// one number for the voltages or currents of each node, 21 if all are 1; and set them to 1
		auto fields = [&](bool curr) {
			std::vector<float> values(numLines[0]*numLines[1]*numLines[2], 0);
			for (unsigned int i=0; i<values.size(); ++i)
			{
				const unsigned int pos[3] = {i/numLines[2]/numLines[1], i/numLines[2]%numLines[1], i%numLines[2]};
				for (int n=0; n<3; ++n)
				{
					values[i] = 4*values[i] + (curr ? eng->GetCurr(n, pos) : eng->GetVolt(n, pos));
					curr ? eng->SetCurr(n, pos, 1) : eng->SetVolt(n, pos, 1);
				}
			}
			return values;
		};
		fields(false);
		fields(true);
		for (int hook=0; hook<6; ++hook)   // two timesteps
			for (int t=0; t<num; ++t)
				call(hook%3, t);
		for (int curr=0; curr<2; ++curr)
		{
			int changed = 0, right = 0, most = 0;
			for (int t=0; t<num; ++t)
			{
				call(3+curr, t);
				const std::vector<float> values = fields(curr);
				if (threads<0)
					all[curr] = values;
				int own = 0;
				for (size_t i=0; i<values.size(); ++i)
				{
					own += values[i]!=21;
					right += (values[i]!=21) && (values[i]==all[curr][i]);
				}
				changed += own;
				most = std::max(most, own - ((t==0) ? first : 0));
			}
			const int expected = curr ? currents : voltages;
			const int parts = std::min(num, (voltages-first)/128), share = (voltages-first+parts-1)/parts;
			CHECK((changed==expected) && (right==expected) && (curr || (most==share)),
			      (debye ? "Debye" : "Lorentz") << (curr ? " currents, " : " voltages, ") << threads << " threads: "
			      << changed << " cells changed, " << right << " right, expected " << expected
			      << "; share up to " << most << ", expected " << share);
		}
	}
}

int main()
{
	// odd sizes, a split axis with fewer lines than threads, and the minimum of 2 lines
	const unsigned int sizes[][3] = {{7, 5, 3}, {2, 9, 4}, {13, 2, 6}, {5, 6, 2}};
	for (const auto& numLines : sizes)
		for (int axis=0; axis<3; ++axis)
			for (unsigned int threads=1; threads<=9; ++threads)
			{
				std::ostringstream what;
				what << numLines[0] << "x" << numLines[1] << "x" << numLines[2]
				     << ", split " << "xyz"[axis] << ", " << threads << " threads";
				Engine_Plan plan = Engine_Plan::Flat(numLines, threads, axis);
				const unsigned int expect = std::min(threads, numLines[axis]);
				CHECK(plan.GetNumThreads()==expect && plan.curr.size()==expect,
				      what.str() << ": " << plan.GetNumThreads() << " threads in the plan, not " << expect);
				CheckCover(plan.volt, numLines, 0, what.str() + ", voltages");
				CheckCover(plan.curr, numLines, 1, what.str() + ", currents");
			}

	// parallelograms (one thread): widths that divide the axes and ones that do not, a short tail, a single tile,
	// a width of the whole mid axis (cut along the split axis only)
	const unsigned int bsizes[][3] = {{23, 4, 5}, {16, 5, 3}, {9, 3, 4}, {41, 3, 3}, {23, 17, 4}, {9, 30, 5}};
	const unsigned int pkw[][3] = {{1, 3, 3}, {2, 5, 5}, {3, 7, 9}, {2, 8, 6}, {4, 9, 9}, {2, 5, 1000}, {3, 7, 1000}};
	for (const auto& numLines : bsizes)
		for (int S=0; S<3; ++S)
			for (int M=0; M<3; ++M)
			{
				if (M==S)
					continue;
				for (const auto& p : pkw)
				{
					std::ostringstream what;
					what << numLines[0] << "x" << numLines[1] << "x" << numLines[2] << ", parallelograms along " << "xyz"[S] << " and "
					     << "xyz"[M] << ", k " << p[0] << ", widths " << p[1] << "x" << p[2];
					const Engine_BlockedPlan plan = Engine_BlockedPlan::Parallelograms(numLines, S, M, p[1], p[2], p[0]);
					CHECK(plan.k==p[0], what.str() << ": k " << plan.k);
					const unsigned int tS = std::max(1u, numLines[S]/std::max(p[1], 2*p[0]+1));
					const unsigned int tM = std::max(1u, numLines[M]/std::max(p[2], 2*p[0]+1));
					CHECK(plan.tiles[0]==tS && plan.tiles[1]==tM, what.str() << ": " << plan.tiles[0] << "x" << plan.tiles[1] << " tiles, not " << tS << "x" << tM);
					CHECK(plan.GetNumThreads()==1 && plan.phases.size()==1, what.str() << ": not one thread in one phase");
					CheckBlocked(plan, numLines, what.str());
				}
			}

	// tiles along two axes: widths that divide the axes and ones that do not, a single tile along one or both
	const unsigned int tsizes[][3] = {{23, 17, 4}, {16, 9, 3}, {9, 30, 5}, {5, 5, 6}};
	const unsigned int kww[][3] = {{2, 5, 5}, {3, 7, 9}, {2, 8, 6}, {4, 9, 9}, {2, 5, 30}};
	for (const auto& numLines : tsizes)
		for (int S=0; S<3; ++S)
			for (int M=0; M<3; ++M)
			{
				if (M==S)
					continue;
				for (const auto& p : kww)
					for (unsigned int threads : {1u, 2u, 3u, 8u})
					{
						std::ostringstream what;
						what << numLines[0] << "x" << numLines[1] << "x" << numLines[2] << ", tiles along " << "xyz"[S] << " and "
						     << "xyz"[M] << ", k " << p[0] << ", widths " << p[1] << "x" << p[2] << ", " << threads << " threads";
						const Engine_BlockedPlan plan = Engine_BlockedPlan::Tiles(numLines, threads, S, M, p[1], p[2], p[0]);
						CHECK(plan.k==p[0], what.str() << ": k " << plan.k);
						const unsigned int tS = std::max(1u, numLines[S]/std::max(p[1], 2*p[0]+1));
						const unsigned int tM = std::max(1u, numLines[M]/std::max(p[2], 2*p[0]+1));
						CHECK(plan.tiles[0]==tS && plan.tiles[1]==tM, what.str() << ": " << plan.tiles[0] << "x" << plan.tiles[1] << " tiles, not " << tS << "x" << tM);
						// the first voltages of the cores are whole tiles
						for (int a : {S, M})
						{
							unsigned int lo = numLines[a], hi = 0;
							for (const auto& steps : plan.phases[0])
								for (const Engine_Step& st : steps)
									if (st.volt && (st.t==0))
									{
										lo = std::min(lo, st.box.stop[a]-st.box.start[a]);
										hi = std::max(hi, st.box.stop[a]-st.box.start[a]);
									}
							CHECK(hi<=lo+1, what.str() << ": tiles of " << lo << " to " << hi << " lines along " << "xyz"[a]);
						}
						CHECK(plan.GetNumThreads()==threads, what.str() << ": " << plan.GetNumThreads() << " threads in the plan");
						CHECK(plan.phases.size()<=4, what.str() << ": " << plan.phases.size() << " phases");
						CheckBlocked(plan, numLines, what.str());
					}
			}

	// wavefronts: a multiple of the threads as tiles if there are enough lines, and at the ends of the mid axis
	// two lines at least in every box (the hooks of a boundary), also of the shorter blocks; a current box as the
	// hooks get it, with the last line (Engine_ThreadPool::BlockedStep())
	for (const auto& numLines : tsizes)
		for (int S=0; S<3; ++S)
			for (int M=0; M<3; ++M)
			{
				if (M==S)
					continue;
				for (const auto& p : kww)
					for (unsigned int threads : {1u, 2u, 3u, 8u})
						for (unsigned int k=p[0]; k>=2; --k)
						{
							std::ostringstream what;
							what << numLines[0] << "x" << numLines[1] << "x" << numLines[2] << ", wavefronts along " << "xyz"[M] << ", split "
							     << "xyz"[S] << ", k " << k << ", width " << p[1] << ", " << threads << " threads";
							const Engine_BlockedPlan plan = Engine_BlockedPlan::Wavefronts(numLines, threads, S, M, p[1], k);
							const unsigned int count = std::max(1u, numLines[S]/std::max(p[1], 2*k+1));
							CHECK(plan.tiles[0]==((count>threads) ? count/threads*threads : count), what.str() << ": " << plan.tiles[0] << " tiles");
							CHECK(plan.k==k && plan.GetNumThreads()==threads, what.str() << ": k " << plan.k << ", " << plan.GetNumThreads() << " threads");
							CHECK(plan.phases.size()<=2, what.str() << ": " << plan.phases.size() << " phases");
							bool thin = false;
							for (const auto& phase : plan.phases)
								for (const auto& steps : phase)
									for (const Engine_Step& st : steps)
									{
										const unsigned int start = st.box.start[M];
										const unsigned int stop = st.box.stop[M] + ((!st.volt && (st.box.stop[M]+1==numLines[M])) ? 1 : 0);
										if ((start==0) || (stop==numLines[M]))
											thin = thin || (stop-start<2);
									}
							CHECK(!thin, what.str() << ": a single line at an end of the mid axis");
							CheckBlocked(plan, numLines, what.str());
						}
			}

	CheckDispersive(false);
	CheckDispersive(true);

	if (fails==0)
		std::cout << "all Engine_Plan checks passed\n";
	return fails ? 1 : 0;
}
