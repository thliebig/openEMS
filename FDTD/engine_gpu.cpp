/*
*	Copyright (C) 2026 Sean Mollet (sean@malmoset.com)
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

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <stdexcept>

#include "engine_gpu.h"
#include "cell_model.h"
#include "gpu_cell_model.h"
#include "gpu_ext.h"
#include "gpu_backend.h"
#include "engine_subgrid.h"
#include "extensions/engine_extension.h"
#include "extensions/engine_ext_absorbing_bc.h"
#include "extensions/engine_ext_cylinder.h"
#include "extensions/operator_extension.h"

using std::cout;
using std::cerr;
using std::endl;

//! \brief construct an Engine_GPU instance
//! it's the responsibility of the caller to free the returned pointer
Engine_GPU* Engine_GPU::New(const Operator* op, GPU_Backend* backend, GPU_Backend* parent, const std::function<void()>& modelBuilt)
{
	Engine_GPU* e = new Engine_GPU(op, backend, parent);
	e->m_ModelBuilt = modelBuilt;
	try
	{
		e->Init();
	}
	catch (...)
	{
		delete e;
		throw;
	}
	return e;
}

Engine_GPU::Engine_GPU(const Operator* op, GPU_Backend* backend, GPU_Backend* parent) : Engine(op)
{
	m_ParentBackend = parent;
	m_type = GPU;
	// ours from here on, Reset() frees it even if Init() fails
	m_Backend = backend;
	m_SharedMemory = false;
	m_SnapshotsUsed = false;
	m_SnapshotGatherSet = false;
	m_SnapshotGatherSize[0] = m_SnapshotGatherSize[1] = 0;
	m_FieldDFTUsed = false;
	m_DumpPath = 0;
	m_StaleVolt.stale = m_StaleCurr.stale = false;
	m_StaleVolt.full_this_batch = m_StaleCurr.full_this_batch = false;
	m_StaleVolt.full_last_batch = m_StaleCurr.full_last_batch = false;
}

Engine_GPU::~Engine_GPU()
{
	Reset();
}

void Engine_GPU::Init()
{
	// a sub-grid shares the device work stream of its parent grid
	if (m_ParentBackend)
		m_Backend = m_ParentBackend->NewSubGridBackend();
	if (m_Backend==NULL)
		throw std::runtime_error("Engine_GPU::Init: no GPU backend");
	cout << "Create FDTD engine (GPU, backend: " << m_Backend->GetName() << ")" << endl;
	m_DumpPath = 0;
	if (const char* env = getenv("OPENEMS_GPU_DUMPS"))
	{
		const std::string path(env);
		m_DumpPath = (path=="snapshot") ? 1 : ((path=="host") ? 2 : 0);
		if (m_DumpPath)
			cout << "Engine_GPU: OPENEMS_GPU_DUMPS=" << path << ": field dumps " << (m_DumpPath==1 ? "without device sums" : "on the host") << endl;
	}
	// the cell model of the CPU engine along z (the ArrayNIJK layout); its fused extensions
	// (UPML, dispersive materials) are part of the main updates, their engine extensions go.
	// The memory peak as in Engine_CPU::Init(): the operator's coefficients go once the model
	// is built, the model is expanded and uploaded (and freed) before the host mirror comes
	CellModel model(Op);
	model.Analyse(true);
	model.Build(2, 0, 1);
	if (Op->GetDebugFlags() & Operator::debugOperator)
		model.Dump("cellmodel_dump");
	if (m_ModelBuilt)
	{
		m_ModelBuilt();
		m_ModelBuilt = nullptr;
	}
	{
		const GPU_CellModel expanded(model, numLines);
		m_NodeBytes = expanded.NodeBytes();
		if (!m_Backend->Init(Op, expanded))
			throw std::runtime_error("Engine_GPU::Init: GPU backend initialization failed");
	}
	// allocates the host mirror and creates the extensions
	Engine::Init();
	model.DropFused(m_Eng_exts);
	model.FreeFused();

	// with unified memory the host mirror is a view of the device fields
	m_SharedMemory = m_Backend->GetShared(false) && m_Backend->GetShared(true);
	if (m_SharedMemory)
	{
		volt_ptr->InitView("volt", {numLines[0], numLines[1], numLines[2]}, m_Backend->GetShared(false));
		curr_ptr->InitView("curr", {numLines[0], numLines[1], numLines[2]}, m_Backend->GetShared(true));
	}

	// every extension on the device (a device implementation of each, gpu_ext.h): the fields stay there
	std::string missing;
	for (Engine_Extension* eng_ext : m_Eng_exts)
	{
		GPU_Extension* gpu_ext = GPU_CreateExtension(eng_ext, m_Backend, numLines);
		if (gpu_ext)
			m_GPU_exts.push_back(gpu_ext);
		else
			missing += (missing.empty() ? "" : ", ") + eng_ext->GetExtensionName();
	}
	if (!missing.empty())
		throw std::runtime_error("Engine_GPU: no device implementation (gpu_ext.h) of the " + missing);
	m_BlockingPrepared = false;
}

void Engine_GPU::PrepareBlocking()
{
	m_BlockCandidates.clear();
	m_TrialList.clear();
	m_Block = -1;
	m_Trial = -1;
	m_FlatSplit = false;
	m_FusedTried = false;
	m_WavefrontK = 0;
	m_WavefrontPrepared = false;
	m_WavefrontFailed = false;
	m_SkipFused.clear();
	m_WavefrontPlanCandidate = Engine_WavefrontPlan();
	m_WavefrontPyramids.clear();
	m_WavefrontExtraVolt0Candidate.clear();
	m_WavefrontReadOnlyExtsCandidate.clear();
	m_WavefrontReadOnlyExts.clear();

	// OPENEMS_GPU_WAVEFRONT: unset (auto in trials), "0" (disable), "1" or "2" (force K without trials)
	int wfEnv = -1;
	if (const char* env = getenv("OPENEMS_GPU_WAVEFRONT"))
	{
		if (env[0]!='\0')
		{
			if (std::string(env)=="0")
				wfEnv = 0;
			else if (std::string(env)=="1")
				wfEnv = 1;
			else if (std::string(env)=="2")
				wfEnv = 2;
			else
				throw std::invalid_argument("Engine_GPU: OPENEMS_GPU_WAVEFRONT must be 0, 1 or 2");
		}
	}
	if ((wfEnv==1) || (wfEnv==2))
	{
		if (CheckWavefrontCandidate((unsigned int)wfEnv, true) && ActivateWavefront())
		{
			m_WavefrontK = (unsigned int)wfEnv;
			return;
		}
		wfEnv = 0;   // do not re-attempt failed explicit wavefront in trials
	}

	// as Engine_CPU: tiles given (no trials then, unless asked for), or the cache size to choose them from
	std::vector< std::pair<unsigned int, unsigned int> > given;   // (k, W)
	const bool explicitTile = Engine_TilesFromEnv("OPENEMS_GPU_TBLOCK", given);
	m_TrialSeconds = Engine_NumberFromEnv("OPENEMS_GPU_TRIAL", given.empty() ? 0.3 : 0, true);
	const char* fusedEnv = getenv("OPENEMS_GPU_FUSED");
	const bool fusedForced = fusedEnv && (std::string(fusedEnv)=="1");

	// tiles of whole planes, cut along x (wM the lines of y), and tiles cut along x and y as well, for planes too large for
	// the cache: those do not grow with the cross-section. Not along y with a cylinder (its hooks need the whole alpha
	// axis, y; cutting z, the fast axis, instead was slower than whole planes, measured at 100 and 200 million cells)
	// or a local absorber normal to y
	const int S = 0, M = 1;
	bool cutM = true;
	for (size_t n=0; n<m_Eng_exts.size(); ++n)
		if (dynamic_cast<const Engine_Ext_Cylinder*>(m_Eng_exts[n]))
			cutM = false;
	struct Tile {unsigned int k, wS, wM;};
	std::vector<Tile> tiles;
	std::string why;
	if (explicitTile && given.empty())
		why = "OPENEMS_GPU_TBLOCK=0";
	else if (m_SubGrid || m_ParentBackend)
		why = "a cylindrical multi-grid";
	// a local absorber needs its sheet and the next line along its normal in one box
	// (Engine_CPU blocks along its normal instead, Engine_CPU::ChooseLayout())
	for (size_t n=0; n<m_Eng_exts.size() && why.empty(); ++n)
		if (const Engine_Ext_Absorbing_BC* abc = dynamic_cast<const Engine_Ext_Absorbing_BC*>(m_Eng_exts[n]))
		{
			if (abc->GetNormalAxis()==S)
				why = "a local absorber normal to x";
			else if (abc->GetNormalAxis()==M)
				cutM = false;
		}
	if (why.empty())
		for (const std::pair<unsigned int, unsigned int>& t : given)
			tiles.push_back(Tile{t.first, t.second, cutM ? t.second : numLines[M]});

	std::string skipFused;   // why the fused step is not worth trying
	double cache = 0;
	const unsigned int cu = m_Backend->ComputeUnits();
	if (why.empty() && !explicitTile)
	{
		// the tile: what the main updates read of its lines (GPU_CellModel::NodeBytes()) in the last-level cache. Of
		// its size, if the backend tells it (or OPENEMS_GPU_CACHE): whole planes in 1/2, 3/4 and all of it, square
		// tiles in 1/8, 1/4 and 1/2 (they drift along two axes, measured: smaller ones faster); else of 8 to 256 MiB.
		// The trials keep the fastest
		std::string source;
		cache = (double)m_Backend->CacheBytes(source);
		if (const double mib = Engine_NumberFromEnv("OPENEMS_GPU_CACHE", 0, false))
		{
			cache = mib*1048576.0;
			source = "OPENEMS_GPU_CACHE";
		}
		std::vector<double> planeBudgets, squareBudgets;
		if (cache>0)
		{
			planeBudgets = {0.5*cache, 0.75*cache, cache};
			squareBudgets = {0.125*cache, 0.25*cache, 0.5*cache};
		}
		else if ((wfEnv!=0) && !fusedForced)
			for (double mib : {16.0, 64.0, 256.0})
			{
				planeBudgets.push_back(mib*1048576.0);
				squareBudgets.push_back(mib*1048576.0/4);
			}
		else
			for (double mib=8; mib<=256; mib*=2)
			{
				planeBudgets.push_back(mib*1048576.0);
				squareBudgets.push_back(mib*1048576.0/4);
			}
		if (g_settings.GetVerboseLevel()>0)
		{
			if (cache>0)
				cout << "Engine_GPU: last-level cache " << cache/1048576.0 << " MiB, " << source << endl;
			else
				cout << "Engine_GPU: last-level cache unknown, tiles for " << planeBudgets.front()/1048576.0 << " to " << planeBudgets.back()/1048576.0 << " MiB" << endl;
		}
		const double line = (double)numLines[2]*m_NodeBytes;   // along z, which every tile spans
		auto add = [&](std::vector<Tile>& list, unsigned int wS, unsigned int wM) {
			const unsigned int k = std::min(8u, (std::min(wS, wM)>0) ? (std::min(wS, wM)-1)/2 : 0);
			const unsigned int count = Engine_BlockedPlan::TileCount(numLines[S], wS)*Engine_BlockedPlan::TileCount(numLines[M], wM);
			if ((k<2) || (count<2) || (!list.empty() && (list.back().wS==wS)))
				return;
			// prune tiny L2 tiles whose per-tile launch cannot saturate the device's compute units
			if (cu>0)
			{
				const uint64_t blocks = (uint64_t)((numLines[2]+31u)/32u) * ((std::min(wM, numLines[M])+7u)/8u) * std::min(wS, numLines[S]);
				if (blocks < (uint64_t)6*cu)
					return;
			}
			list.push_back(Tile{k, wS, wM});
		};
		std::vector<Tile> planes, squares;
		for (double bytes : planeBudgets)
			add(planes, (unsigned int)(bytes/(line*numLines[M])), numLines[M]);
		// squares only where whole planes hold fewer than 8 timesteps: else those are as fast or faster (measured)
		if (cutM && (planes.empty() || (planes.back().k<8)))
			for (double bytes : squareBudgets)
			{
				const unsigned int w = (unsigned int)std::sqrt(bytes/line);
				if (w<numLines[M])
					add(squares, w, w);
			}
		// the first is the start without trials: the middle square if any, else the smallest plane
		if (!squares.empty())
		{
			const size_t mid = squares.size()/2;
			tiles.push_back(squares[mid]);
			squares.erase(squares.begin()+mid);
		}
		tiles.insert(tiles.end(), squares.begin(), squares.end());
		tiles.insert(tiles.end(), planes.begin(), planes.end());
		if (tiles.empty())
			why = "the model fits the cache, or the smallest tile is too large for it";
		// a tile of the full depth streams the fields once per 8 timesteps, the fused step once per timestep:
		// with the cache known to hold one, the fused step cannot win, so neither its memory nor its trial
		else if ((cache>0) && std::any_of(tiles.begin(), tiles.end(), [](const Tile& t) {return t.k>=8;}))
			skipFused = "the cache holds tiles of 8 timesteps";
	}

	m_SkipFused = skipFused;
	const bool hasFused = m_Backend->HasFused();
	// Backends with PrepareFused() (HIP) use leaner cm_fused instead of standalone K=1 wavefront;
	// backends without PrepareFused() (Metal, Reference) may trial K=1 wavefront when skipFused is empty
	const bool allowWF1 = !hasFused && skipFused.empty();
	// Skip automatic wavefront trials on tiny models that cannot populate 2 blocks per compute unit
	// (cache-independent so Windows AMD and Metal, where last-level cache size is unavailable, behave consistently)
	const char* wfTileEnv = getenv("OPENEMS_GPU_WAVEFRONT_TILE");
	const bool wfTileForced = wfTileEnv && (wfTileEnv[0]!='\0');
	const uint64_t estWF2Tiles = (uint64_t)((numLines[0]+7u)/8u) * ((numLines[1]+10u)/11u) * ((numLines[2]+28u)/29u);
	const unsigned int minCU = cu ? cu : 24u;
	const bool tinyGrid = (wfEnv<0) && !wfTileForced && (estWF2Tiles < (uint64_t)2u*minCU);
	// Wavefront is an automatic trial candidate on default runs (when neither TBLOCK nor FUSED=1 was explicitly requested)
	const bool canTryWF2 = (wfEnv!=0) && !explicitTile && !fusedForced && !tinyGrid && CheckWavefrontCandidate(2, false);
	const bool canTryWF1Only = !canTryWF2 && allowWF1 && (wfEnv!=0) && !explicitTile && !fusedForced && !tinyGrid && CheckWavefrontCandidate(1, false);
	const bool canTryWavefront = canTryWF2 || canTryWF1Only;

	for (const Tile& t : tiles)
	{
		std::vector<Engine_BlockedPlan> plans;
		for (unsigned int k=t.k; k>=2; --k)
			plans.push_back(Engine_BlockedPlan::Parallelograms(numLines, S, M, t.wS, t.wM, k));
		m_BlockCandidates.push_back(plans);
	}

	if (!canTryWavefront)
	{
		PrepareFused(skipFused);
		m_FusedTried = true;
		// the flat sweep: the fused step against the two updates, unless OPENEMS_GPU_FUSED=1 asks for it
		m_FlatTrial = m_Fused && !m_FusedForced;
		if (!why.empty())
		{
			if (g_settings.GetVerboseLevel()>0)
				cout << "Engine_GPU: no temporal blocking: " << why << endl;
			if (m_FlatTrial && (m_TrialSeconds>0))
			{
				if (g_settings.GetVerboseLevel()>0)
					cout << "Engine_GPU: trying the fused step and the two updates" << endl;
				m_TrialList = {{TRIAL_FUSED, -1}, {TRIAL_TWO_UPD, -1}};
				StartTrials();
			}
			return;
		}
		if (g_settings.GetVerboseLevel()>0)
		{
			cout << "Engine_GPU: temporal blocking along " << (char)('x'+S) << " and " << (char)('x'+M) << ", tiles to try (timesteps:lines)";
			for (size_t c=0; c<tiles.size(); ++c)
			{
				const Engine_BlockedPlan& plan = m_BlockCandidates[c].front();
				cout << " " << c+1 << ") " << tiles[c].k << ":" << tiles[c].wS << "x" << std::min(tiles[c].wM, numLines[M]) << " ("
				     << plan.tiles[0] << "x" << plan.tiles[1] << " tiles)";
			}
			cout << (m_TrialSeconds>0 ? (m_FlatTrial ? ", the fused step and the two updates" : ", and the flat sweep") : "") << endl;
		}
		m_Block = 0;
		if ((m_TrialSeconds<=0) && m_Fused)
		{
			// a tile without trials: the flat steps are rare
			m_Backend->ReleaseFused();
			m_Fused = false;
		}
		if (m_TrialSeconds>0)
		{
			for (size_t c=0; c<m_BlockCandidates.size(); ++c)
				m_TrialList.push_back({TRIAL_L2_TILE, (int)c});
			if (m_Fused)
				m_TrialList.push_back({TRIAL_FUSED, -1});
			if (!m_Fused || m_FlatTrial)
				m_TrialList.push_back({TRIAL_TWO_UPD, -1});
			StartTrials();
		}
		return;
	}

	// Deferred wavefront + L2 trials: try zero-extra-VRAM modes first, allocate wavefront only when its trial begins
	if (m_TrialSeconds<=0)
	{
		if (!m_BlockCandidates.empty())
			m_Block = 0;
		else if (ActivateWavefront())
			m_WavefrontK = m_WavefrontPlanCandidate.k;
		else if (allowWF1 && (m_WavefrontPlanCandidate.k==2) && CheckWavefrontCandidate(1, false) && ActivateWavefront())
			m_WavefrontK = 1;
		else
			PrepareFused(m_SkipFused);
		return;
	}
	if (g_settings.GetVerboseLevel()>0)
	{
		const std::string wfDesc = canTryWF2 ? ", and wavefront K=2" : ", and wavefront K=1";
		if (!tiles.empty())
		{
			cout << "Engine_GPU: temporal blocking along " << (char)('x'+S) << " and " << (char)('x'+M) << ", tiles to try (timesteps:lines)";
			for (size_t c=0; c<tiles.size(); ++c)
			{
				const Engine_BlockedPlan& plan = m_BlockCandidates[c].front();
				cout << " " << c+1 << ") " << tiles[c].k << ":" << tiles[c].wS << "x" << std::min(tiles[c].wM, numLines[M]) << " ("
				     << plan.tiles[0] << "x" << plan.tiles[1] << " tiles)";
			}
			cout << ", the two updates" << wfDesc << endl;
		}
		else
			cout << "Engine_GPU: trying the two updates" << wfDesc << endl;
	}
	m_FlatTrial = true;
	for (size_t c=0; c<m_BlockCandidates.size(); ++c)
		m_TrialList.push_back({TRIAL_L2_TILE, (int)c});
	m_TrialList.push_back({TRIAL_TWO_UPD, -1});
	m_TrialList.push_back({canTryWF2 ? TRIAL_WAVEFRONT2 : TRIAL_WAVEFRONT1, -1});
	StartTrials();
}

bool Engine_GPU::ActivateTrialCandidate()
{
	while (m_Trial < (int)m_TrialList.size())
	{
		const TrialCandidate c = m_TrialList[m_Trial];
		if (c.kind==TRIAL_L2_TILE)
		{
			m_Block = c.tileIndex;
			m_FlatSplit = false;
			m_WavefrontK = 0;
			return true;
		}
		if (c.kind==TRIAL_TWO_UPD)
		{
			m_Block = -1;
			m_FlatSplit = true;
			m_WavefrontK = 0;
			return true;
		}
		if (c.kind==TRIAL_FUSED)
		{
			if (!m_Fused && !m_FusedTried)
			{
				PrepareFused(m_SkipFused);
				m_FusedTried = true;
			}
			if (m_Fused)
			{
				m_Block = -1;
				m_FlatSplit = false;
				m_WavefrontK = 0;
				return true;
			}
			m_TrialSpeed[m_Trial] = 0;
			++m_Trial;
			continue;
		}
		if ((c.kind==TRIAL_WAVEFRONT1) || (c.kind==TRIAL_WAVEFRONT2))
		{
			const unsigned int wantK = (c.kind==TRIAL_WAVEFRONT2) ? 2u : 1u;
			if (!m_WavefrontPrepared && !m_WavefrontFailed)
			{
				if ((m_WavefrontPlanCandidate.k==wantK) && ActivateWavefront())
				{
					m_Block = -1;
					m_FlatSplit = false;
					m_WavefrontK = wantK;
					return true;
				}
				if (wantK==2u)
				{
					// K=2 rejected by backend: on fused-capable backends (HIP) fall back to cm_fused;
					// on backends without PrepareFused() (Metal, Reference) downgrade to an exact K=1 plan
					if (m_Backend->HasFused())
					{
						m_WavefrontFailed = true;
						if (m_SkipFused.empty() && !m_Fused && !m_FusedTried)
						{
							m_TrialList.push_back({TRIAL_FUSED, -1});
							m_TrialSpeed.push_back(0);
						}
					}
					else if (m_SkipFused.empty() && CheckWavefrontCandidate(1, false))
					{
						m_TrialList.push_back({TRIAL_WAVEFRONT1, -1});
						m_TrialSpeed.push_back(0);
					}
					else
						m_WavefrontFailed = true;
				}
				else
					m_WavefrontFailed = true;
			}
			else if (m_WavefrontPrepared && (m_WavefrontPlanCandidate.k==wantK))
			{
				m_Block = -1;
				m_FlatSplit = false;
				m_WavefrontK = wantK;
				return true;
			}
			m_TrialSpeed[m_Trial] = 0;
			++m_Trial;
			continue;
		}
	}
	return false;
}

void Engine_GPU::StartTrials()
{
	MarkTrialsStart();
	m_Trial = 0;
	m_TrialSteps = 0;
	m_TrialSpeed.assign(m_TrialList.size(), 0);
	m_TrialTime = 0;
	m_TrialMark = -1;
	m_TrialWarm = true;
	if (!ActivateTrialCandidate())
		FinishTrials();
}

void Engine_GPU::PrepareFused(const std::string& skip)
{
	m_Fused = false;
	const char* env = getenv("OPENEMS_GPU_FUSED");
	m_FusedForced = env && (std::string(env)=="1");
	if ((env && (std::string(env)=="0")) || m_SubGrid || m_ParentBackend)
		return;
	if (!skip.empty() && !m_FusedForced)
	{
		if (g_settings.GetVerboseLevel()>0)
			cout << "Engine_GPU: no fused step: " << skip << endl;
		return;
	}
	// the currents that wait for the hooks between the main updates: those the hooks read or
	// write, and those whose curl reads a voltage they write (the voltages at the node and
	// above: a current of node i reads the voltages at i, i+sx, i+sy and i+sz)
	std::vector<uint64_t> volt, late;
	for (const GPU_Extension* ext : m_GPU_exts)
		if (!ext->MidStepNodes(volt, late))
		{
			if (g_settings.GetVerboseLevel()>0)
				cout << "Engine_GPU: no fused step: an extension does not tell the nodes of its hooks" << endl;
			return;
		}
	const uint64_t sz = 1, sy = numLines[2], sx = (uint64_t)numLines[1]*numLines[2];
	for (uint64_t v : volt)
	{
		late.push_back(v);
		if (v/sx > 0)
			late.push_back(v-sx);
		if ((v/sy)%numLines[1] > 0)
			late.push_back(v-sy);
		if (v%numLines[2] > 0)
			late.push_back(v-sz);
	}
	std::sort(late.begin(), late.end());
	late.erase(std::unique(late.begin(), late.end()), late.end());
	m_Fused = m_Backend->PrepareFused(late);
	if (m_Fused && (g_settings.GetVerboseLevel()>0))
		cout << "Engine_GPU: fused step, " << late.size() << " late currents" << endl;
}

static bool BoxInside(const Engine_Box& inner, const Engine_Box& outer)
{
	for (int a=0; a<3; ++a)
		if ((inner.start[a]<outer.start[a]) || (inner.stop[a]>outer.stop[a]))
			return false;
	return true;
}

bool Engine_GPU::CheckWavefrontCandidate(unsigned int K, bool verbose)
{
	if (((K!=1) && (K!=2)) || m_SubGrid || m_ParentBackend)
		return false;
	std::vector<Engine_Box> active;
	std::vector<uint64_t> roNodes;
	std::vector<GPU_Extension*> roExts;
	// Read-only voltage probes run after SwapWavefrontBuffers() at substep K-1, which matches the flat sweep
	// whenever no later extension in m_GPU_exts modifies any probed node; if one does, fall back to causal pyramids.
	std::vector<Engine_Box> laterActive;
	for (GPU_Extension* ext : m_GPU_exts)
	{
		if (ext->ReadOnlyVoltNodes(roNodes))
		{
			roExts.push_back(ext);
			continue;
		}
		const size_t before = active.size();
		if (!ext->ActiveBoxes(active))
		{
			if (verbose && (g_settings.GetVerboseLevel()>0))
				cout << "Engine_GPU: no wavefront: an extension does not report ActiveBoxes()" << endl;
			return false;
		}
		if (!roExts.empty())
			laterActive.insert(laterActive.end(), active.begin() + before, active.end());
	}
	if (!laterActive.empty() && !roNodes.empty())
	{
		bool conflict = false;
		const uint64_t nyz = (uint64_t)numLines[1]*numLines[2];
		for (uint64_t n : roNodes)
		{
			const unsigned int x = (unsigned int)(n/nyz);
			const unsigned int y = (unsigned int)((n/numLines[2])%numLines[1]);
			const unsigned int z = (unsigned int)(n%numLines[2]);
			for (const Engine_Box& b : laterActive)
				if (b.Contains(x, y, z)) { conflict = true; break; }
			if (conflict)
				break;
		}
		if (conflict)
		{
			std::sort(roNodes.begin(), roNodes.end());
			roNodes.erase(std::unique(roNodes.begin(), roNodes.end()), roNodes.end());
			for (uint64_t n : roNodes)
			{
				const unsigned int x = (unsigned int)(n/nyz);
				const unsigned int y = (unsigned int)((n/numLines[2])%numLines[1]);
				const unsigned int z = (unsigned int)(n%numLines[2]);
				active.push_back({{x, y, z}, {x+1, y+1, z+1}});
			}
			roNodes.clear();
			roExts.clear();
		}
	}
	const Engine_WavefrontPlan wfPlan = Engine_WavefrontPlan::Build(numLines, K, std::move(active));
	const double maxFrac = Engine_NumberFromEnv("OPENEMS_GPU_WAVEFRONT_MAX_PYRAMID", 0.05, true);
	if (wfPlan.baseFraction > maxFrac)
	{
		if (verbose && (g_settings.GetVerboseLevel()>0))
			cout << "Engine_GPU: no wavefront: pyramid base covers " << 100.0*wfPlan.baseFraction << " % of grid" << endl;
		return false;
	}
	// Deduplicated 1x1x1 read-only voltage probe cells strictly outside every causal pyramid's substep-0 V box
	std::vector<Engine_Box> extraVolt0;
	if ((K>1) && !roNodes.empty())
	{
		std::sort(roNodes.begin(), roNodes.end());
		roNodes.erase(std::unique(roNodes.begin(), roNodes.end()), roNodes.end());
		std::vector<Engine_Box> pyrV0;
		pyrV0.reserve(wfPlan.cores.size());
		for (const Engine_Box& core : wfPlan.cores)
			pyrV0.push_back(Engine_WavefrontPlan::SubstepBox(core, numLines, K, 0, false));
		const uint64_t nyz = (uint64_t)numLines[1]*numLines[2];
		for (uint64_t n : roNodes)
		{
			const unsigned int x = (unsigned int)(n/nyz);
			const unsigned int y = (unsigned int)((n/numLines[2])%numLines[1]);
			const unsigned int z = (unsigned int)(n%numLines[2]);
			const Engine_Box b = {{x, y, z}, {x+1, y+1, z+1}};
			bool covered = false;
			for (const Engine_Box& pv : pyrV0)
				if (BoxInside(b, pv)) { covered = true; break; }
			if (!covered)
				extraVolt0.push_back(b);
		}
	}
	m_WavefrontPlanCandidate = wfPlan;
	m_WavefrontExtraVolt0Candidate = std::move(extraVolt0);
	m_WavefrontReadOnlyExtsCandidate = std::move(roExts);
	return true;
}

bool Engine_GPU::ActivateWavefront()
{
	if (m_WavefrontPlanCandidate.k<1)
		return false;
	GPU_WavefrontPlan plan;
	plan.k = m_WavefrontPlanCandidate.k;
	plan.pyramids = m_WavefrontPlanCandidate.cores;
	plan.extraVolt0 = m_WavefrontExtraVolt0Candidate;
	const bool ok = m_Backend->PrepareWavefront(plan);
	if (m_SharedMemory)
	{
		// PrepareWavefront() calls ReleaseWavefront(), which may free swapped buffers
		m_SharedViewDirty = true;
		RefreshSharedView();
	}
	if (!ok)
		return false;
	m_WavefrontPrepared = true;
	m_WavefrontPyramids = m_WavefrontPlanCandidate.cores;
	m_WavefrontReadOnlyExts = m_WavefrontReadOnlyExtsCandidate;
	if (g_settings.GetVerboseLevel()>0)
		cout << "Engine_GPU: wavefront K=" << plan.k << ", " << m_WavefrontPyramids.size() << " disjoint pyramid(s) ("
		     << 100.0*m_WavefrontPlanCandidate.baseFraction << " % base)" << endl;
	return true;
}

void Engine_GPU::WavefrontStep(unsigned int steps)
{
	const unsigned int K = m_WavefrontPlanCandidate.k;
	const unsigned int t0 = K - steps;   // 0 for steps==K, K-1 for steps==1 (r = 0)
	const bool hasRO = !m_WavefrontReadOnlyExts.empty();
	m_Backend->WavefrontStep(steps);
	if (!m_WavefrontPyramids.empty())
	{
		for (unsigned int s=0; s<steps; ++s)
		{
			const unsigned int substep = t0 + s;
			const bool isLast = (s + 1 == steps);
			// Substep 0's batched pyr_v[0] already includes any extraVolt0 read-only probe cells
			DeviceHalfStep(false, Domain(), numTS + s, [&]() {m_Backend->WavefrontPyramidUpdate(false, substep);}, isLast && hasRO);
			DeviceHalfStep(true,  Domain(), numTS + s, [&]() {m_Backend->WavefrontPyramidUpdate(true,  substep);});
		}
		m_Backend->CopyWavefrontPyramids();
	}
	else if ((steps>1) && hasRO)
	{
		// Single batched launch updates all read-only probe cells at substep 0
		m_Backend->WavefrontPyramidUpdate(false, 0);
		const Engine_Box dom = Domain();
		for (GPU_Extension* ext : m_WavefrontReadOnlyExts)
			ext->Hook(false, GPU_APPLY, dom, numTS);
	}
	m_Backend->SwapWavefrontBuffers();
	if (hasRO)
	{
		const Engine_Box dom = Domain();
		for (GPU_Extension* ext : m_WavefrontReadOnlyExts)
			ext->Hook(false, GPU_APPLY, dom, numTS + steps - 1);
	}
	if (m_SharedMemory)
		m_SharedViewDirty = true;
	for (unsigned int s=0; s<steps; ++s)
		NextTimestep();
}

template <typename Update>
void Engine_GPU::DeviceHalfStep(bool currents, const Engine_Box& box, unsigned int ts, Update update, bool skipReadOnly)
{
	// the extensions see the last line of an axis too, which has no current update (as Engine_ThreadPool::BlockedStep())
	Engine_Box hook = box;
	if (currents)
		for (int a=0; a<3; ++a)
			if (hook.stop[a]+1==numLines[a])
				hook.stop[a] = numLines[a];
	auto skip = [&](const GPU_Extension* ext) {
		return skipReadOnly && !currents &&
		       (std::find(m_WavefrontReadOnlyExts.begin(), m_WavefrontReadOnlyExts.end(), ext) != m_WavefrontReadOnlyExts.end());
	};
	for (size_t n=m_GPU_exts.size(); n-->0; )
		if (!skip(m_GPU_exts[n]))
			m_GPU_exts[n]->Hook(currents, GPU_PRE, hook, ts);
	update();
	for (GPU_Extension* ext : m_GPU_exts)
		if (!skip(ext))
			ext->Hook(currents, GPU_POST, hook, ts);
	for (GPU_Extension* ext : m_GPU_exts)
		if (!skip(ext))
			ext->Hook(currents, GPU_APPLY, hook, ts);
}

void Engine_GPU::FusedStep()
{
	DeviceHalfStep(false, Domain(), numTS, [this]() {m_Backend->FusedUpdate();});
	DeviceHalfStep(true, Domain(), numTS, [this]() {m_Backend->SeamUpdate();});
}

unsigned int Engine_GPU::BlockLength(unsigned int left, unsigned int kmax) const
{
	kmax = std::min(left, kmax);
	unsigned int k = 0;
	while (k<kmax)
	{
		bool flat = false;
		for (const GPU_Extension* ext : m_GPU_exts)
			flat = flat || ext->NeedsFlatStep(numTS+k);
		if (flat)
			break;
		++k;
	}
	return k;
}

void Engine_GPU::RunBlock(const Engine_BlockedPlan& plan)
{
	for (const std::vector< std::vector<Engine_Step> >& phase : plan.phases)
		for (const Engine_Step& step : phase.at(0))
			BlockedStep(step, numTS + step.t);
	for (unsigned int t=0; t<plan.k; ++t)
		NextTimestep();
}

void Engine_GPU::BlockedStep(const Engine_Step& step, unsigned int ts)
{
	if (step.volt)
		DeviceHalfStep(false, step.box, ts, [&]() {m_Backend->UpdateVoltages(step.box);});
	else
		DeviceHalfStep(true, step.box, ts, [&]() {m_Backend->UpdateCurrents(step.box);});
}

static double WallSeconds()
{
	return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

void Engine_GPU::TrialClock(bool run)
{
	if ((m_Trial<0) || (run==(m_TrialMark>=0)))
		return;
	m_Backend->Synchronize();
	const double now = WallSeconds();
	if (run)
		m_TrialMark = now;
	else
	{
		m_TrialTime += now - m_TrialMark;
		m_TrialMark = -1;
	}
}

void Engine_GPU::TrialProgress(unsigned int steps)
{
	if (m_Trial<0)
		return;
	if (m_TrialWarm)
	{
		// the first steps of a candidate are not timed (the warm-up of its kernels and caches)
		TrialClock(false);
		m_TrialTime = 0;
		m_TrialSteps = 0;
		m_TrialWarm = false;
		TrialClock(true);
		return;
	}
	m_TrialSteps += steps;
	// the launches are asynchronous: the host would queue far more than the trial's time of work (a few
	// hundred timesteps fit in the queue of HIP, seconds of a large model), so it waits for the device after
	// every block or flat step of a trial (a few 10 us; the candidates of a model small enough for that to
	// matter are flat steps alike)
	m_Backend->Synchronize();
	if (m_TrialTime + WallSeconds()-m_TrialMark < m_TrialSeconds)
		return;
	TrialClock(false);
	m_TrialSpeed[m_Trial] = m_TrialSteps/std::max(m_TrialTime, 1e-9);
	// If K=2 did not clear the 1.5x bandwidth ceiling of a 1-step fused pass, release K=2 buffers
	// and let cm_fused (HIP) or exact K=1 wavefront (Metal/Reference) compete without doubling VRAM
	if ((m_TrialList[m_Trial].kind==TRIAL_WAVEFRONT2) && m_SkipFused.empty())
	{
		double twoUpd = 0;
		for (size_t c=0; c<(size_t)m_Trial; ++c)
			if (m_TrialList[c].kind==TRIAL_TWO_UPD)
				twoUpd = m_TrialSpeed[c];
		if ((twoUpd>0) && (m_TrialSpeed[m_Trial] < 1.55*twoUpd))
		{
			if (m_Backend->HasFused() && !m_Fused && !m_FusedTried)
			{
				if (m_WavefrontPrepared)
				{
					m_Backend->ReleaseWavefront();
					m_WavefrontPrepared = false;
					if (m_SharedMemory) { m_SharedViewDirty = true; RefreshSharedView(); }
				}
				m_TrialList.push_back({TRIAL_FUSED, -1});
				m_TrialSpeed.push_back(0);
			}
			else if (!m_Backend->HasFused() && CheckWavefrontCandidate(1, false))
			{
				if (m_WavefrontPrepared)
				{
					m_Backend->ReleaseWavefront();
					m_WavefrontPrepared = false;
					if (m_SharedMemory) { m_SharedViewDirty = true; RefreshSharedView(); }
				}
				m_TrialList.push_back({TRIAL_WAVEFRONT1, -1});
				m_TrialSpeed.push_back(0);
			}
		}
	}
	++m_Trial;
	m_TrialTime = 0;
	m_TrialWarm = true;
	if (ActivateTrialCandidate())
	{
		TrialClock(true);
		return;
	}
	FinishTrials();
}

void Engine_GPU::FinishTrials()
{
	int best = 0;
	for (size_t c=1; c<m_TrialSpeed.size(); ++c)
		if (m_TrialSpeed[c]>m_TrialSpeed[best])
			best = (int)c;
	TrialCandidate win = m_TrialList[best];
	m_Block = (win.kind==TRIAL_L2_TILE) ? win.tileIndex : -1;
	m_FlatSplit = (win.kind==TRIAL_TWO_UPD);
	m_WavefrontK = (win.kind==TRIAL_WAVEFRONT2) ? 2u : ((win.kind==TRIAL_WAVEFRONT1) ? 1u : 0u);
	m_Trial = -1;
	MarkTrialsEnd();
	if (m_Fused && (win.kind!=TRIAL_FUSED))
	{
		// the memory of the fused step back (the flat steps of the blocked runs are rare)
		m_Backend->ReleaseFused();
		m_Fused = false;
	}
	if ((win.kind==TRIAL_WAVEFRONT2) && (!m_WavefrontPrepared || (m_WavefrontPlanCandidate.k!=2)))
	{
		// K=2 was released to let cm_fused or K=1 trial without doubling VRAM, and K=2 won: re-activate K=2
		if (m_WavefrontPrepared)
		{
			m_Backend->ReleaseWavefront();
			m_WavefrontPrepared = false;
			if (m_SharedMemory) { m_SharedViewDirty = true; RefreshSharedView(); }
		}
		if (!CheckWavefrontCandidate(2, false) || !ActivateWavefront())
		{
			// Re-activation failed (e.g. transient OOM): fall back to fastest non-wavefront/non-fused candidate
			int fb = -1;
			for (size_t c=0; c<m_TrialSpeed.size(); ++c)
				if ((m_TrialList[c].kind==TRIAL_L2_TILE || m_TrialList[c].kind==TRIAL_TWO_UPD)
				    && (m_TrialSpeed[c]>0) && ((fb<0) || (m_TrialSpeed[c]>m_TrialSpeed[fb])))
					fb = (int)c;
			win = (fb>=0) ? m_TrialList[fb] : TrialCandidate{TRIAL_TWO_UPD, -1};
			m_Block = (win.kind==TRIAL_L2_TILE) ? win.tileIndex : -1;
			m_FlatSplit = (win.kind==TRIAL_TWO_UPD);
			m_WavefrontK = 0;
		}
	}
	if (m_WavefrontPrepared && (m_WavefrontK==0))
	{
		m_Backend->ReleaseWavefront();
		m_WavefrontPrepared = false;
		m_WavefrontPyramids.clear();
		m_WavefrontReadOnlyExts.clear();
		if (m_SharedMemory)
		{
			m_SharedViewDirty = true;
			RefreshSharedView();
		}
	}
	if (g_settings.GetVerboseLevel()>0)
	{
		const double cells = (double)numLines[0]*numLines[1]*numLines[2]/1e6;
		auto name = [&](const TrialCandidate& tc) {
			if (tc.kind==TRIAL_L2_TILE)
				return "tile " + std::to_string(tc.tileIndex + 1);
			if (tc.kind==TRIAL_FUSED)
				return std::string(m_FlatTrial ? "the fused step" : "the flat sweep");
			if (tc.kind==TRIAL_WAVEFRONT1)
				return std::string("wavefront K=1");
			if (tc.kind==TRIAL_WAVEFRONT2)
				return std::string("wavefront K=2");
			return std::string(m_FlatTrial ? "the two updates" : "the flat sweep");
		};
		cout << "Engine_GPU: tried";
		bool first = true;
		for (size_t c=0; c<m_TrialSpeed.size(); ++c)
		{
			if (m_TrialSpeed[c]<=0)
				continue;
			cout << (first ? " " : ", ") << name(m_TrialList[c]) << " " << (int)(m_TrialSpeed[c]*cells) << " MC/s";
			first = false;
		}
		cout << "; running " << name(win) << endl;
	}
}

void Engine_GPU::ClearGPUExtensions()
{
	for (size_t n=0; n<m_GPU_exts.size(); ++n)
		delete m_GPU_exts.at(n);
	m_GPU_exts.clear();
}

void Engine_GPU::Reset()
{
	// the sub-grid backend shares the work stream of ours, the coupling refers to both
	ClearSubGrid();
	// the device extensions refer to the backend and to the engine extensions
	ClearGPUExtensions();
	delete m_Backend;
	m_Backend = NULL;
	Engine::Reset();
}

void Engine_GPU::RefreshSharedView()
{
	if (!m_SharedMemory || !m_SharedViewDirty)
		return;
	volt_ptr->InitView("volt", {numLines[0], numLines[1], numLines[2]}, m_Backend->GetShared(false));
	curr_ptr->InitView("curr", {numLines[0], numLines[1], numLines[2]}, m_Backend->GetShared(true));
	m_SharedViewDirty = false;
}

void Engine_GPU::VoltagesToHost()
{
	if (m_SharedMemory)
	{
		m_Backend->Synchronize();
		RefreshSharedView();
	}
	else
		m_Backend->Download(false, *volt_ptr);
	m_StaleVolt.stale = false;
	m_StaleVolt.lines.clear();
}

void Engine_GPU::CurrentsToHost()
{
	if (m_SharedMemory)
	{
		m_Backend->Synchronize();
		RefreshSharedView();
	}
	else
		m_Backend->Download(true, *curr_ptr);
	m_StaleCurr.stale = false;
	m_StaleCurr.lines.clear();
}

FDTD_FLOAT Engine_GPU::GetVolt(unsigned int n, unsigned int x, unsigned int y, unsigned int z) const
{
	if (m_StaleVolt.stale)
		return ReadStale(false, n, x, y, z);
	return Engine::GetVolt(n, x, y, z);
}

FDTD_FLOAT Engine_GPU::GetCurr(unsigned int n, unsigned int x, unsigned int y, unsigned int z) const
{
	if (m_StaleCurr.stale)
		return ReadStale(true, n, x, y, z);
	return Engine::GetCurr(n, x, y, z);
}

// Reading a z-line takes about the latency of a transfer, the whole field (24 bytes
// per node) a lot longer. Probes read a few lines per batch, dumps all of them.
static const size_t MAX_STALE_LINES = 256;

FDTD_FLOAT Engine_GPU::ReadStale(bool currents, unsigned int n, unsigned int x, unsigned int y, unsigned int z) const
{
	Engine_GPU* self = const_cast<Engine_GPU*>(this);   // the host mirror is a cache of the device fields
	StaleField& field = currents ? m_StaleCurr : m_StaleVolt;
	const size_t key = ((size_t)n*numLines[0] + x)*numLines[1] + y;
	std::unordered_map<size_t, std::vector<FDTD_FLOAT>>::const_iterator it = field.lines.find(key);
	if (it!=field.lines.end())
		return it->second.at(z);

	if (!field.full_last_batch && (field.lines.size()<MAX_STALE_LINES))
	{
		std::vector<FDTD_FLOAT> line(numLines[2]);
		m_Backend->DeviceDownload(line.data(), m_Backend->DeviceField(currents) + key*numLines[2], numLines[2]*sizeof(FDTD_FLOAT));
		const FDTD_FLOAT value = line.at(z);
		field.lines[key].swap(line);
		return value;
	}

	// many lines: the whole field
	if (currents)
		self->CurrentsToHost();
	else
		self->VoltagesToHost();
	field.full_this_batch = true;
	return currents ? Engine::GetCurr(n, x, y, z) : Engine::GetVolt(n, x, y, z);
}

void Engine_GPU::MarkStale(StaleField& field)
{
	// a batch that read the whole field is likely followed by another one (e.g. dumps)
	field.full_last_batch = field.full_this_batch;
	field.full_this_batch = false;
	field.stale = true;
	field.lines.clear();
}

bool Engine_GPU::SnapshotFields(const FDTD_FLOAT* &volt, const FDTD_FLOAT* &curr)
{
	if (m_DumpPath>=2)
		return false;
	// not for a sub-grid: the dumps read the base grid, which FinishBatch() gave the
	// sub-grid fields on the work stream before
	if (m_ParentBackend)
		return false;
	// A snapshot has a fixed cost (a separate command buffer or stream, the background thread), which
	// small grids with short batches between dumps do not recover (e.g. 69k cells dumped
	// every few timesteps: twice the engine time). The copy itself scales with the grid,
	// like the timesteps between the dumps.
	if ((size_t)numLines[0]*numLines[1]*numLines[2] < 512*1024)
		return false;
	if (CanSnapshotGather() && !m_SnapshotGatherSet)
	{
		// once: without enough device memory the backend has no snapshots
		m_Backend->SetSnapshotGather(m_SnapshotGather[0], m_SnapshotGather[1]);
		m_SnapshotGatherSet = true;
		std::vector<Engine_GatherRegion>().swap(m_SnapshotGather[0]);
		std::vector<Engine_GatherRegion>().swap(m_SnapshotGather[1]);
	}
	if (!m_Backend->SnapshotFields(volt, curr))
		return false;
	if (!m_SnapshotsUsed && (g_settings.GetVerboseLevel()>1))
		cout << "Engine_GPU: field dumps from snapshots of the fields" << endl;
	m_SnapshotsUsed = true;
	return true;
}

void Engine_GPU::WaitSnapshot() const
{
	m_Backend->WaitSnapshot();
}

bool Engine_GPU::CanSnapshotGather() const
{
	if (m_ParentBackend || (m_DumpPath>=2))
		return false;
	return m_Backend->CanSnapshotGather();
}

bool Engine_GPU::AddSnapshotGather(bool h_field, const Engine_GatherRegion& region, size_t& offset)
{
	if (m_SnapshotGatherSet || !CanSnapshotGather())
		return false;
	const int f = h_field ? 1 : 0;
	offset = m_SnapshotGatherSize[f];
	m_SnapshotGather[f].push_back(region);
	m_SnapshotGatherSize[f] += region.Size();
	return true;
}

int Engine_GPU::AddFieldDFT(bool h_field, const Engine_GatherRegion& region, unsigned int count)
{
	if (m_DumpPath>=1)
		return -1;
	const int id = m_Backend->AddFieldDFT(h_field, region, count);
	if ((id>=0) && !m_FieldDFTUsed)
	{
		if (g_settings.GetVerboseLevel()>1)
			cout << "Engine_GPU: frequency domain dumps accumulated on the device" << endl;
		m_FieldDFTUsed = true;
	}
	return id;
}

void Engine_GPU::UpdateHostMirror()
{
	if (m_SharedMemory)
	{
		if (m_SharedViewDirty)
		{
			m_Backend->Synchronize();
			RefreshSharedView();
		}
		return;
	}
	if (m_StaleVolt.stale)
		VoltagesToHost();
	if (m_StaleCurr.stale)
		CurrentsToHost();
}

bool Engine_GPU::IterateTS(unsigned int iterTS)
{
	// at the first call: a sub-grid is attached after Init() (Operator_CylinderMultiGrid::CreateEngine())
	if (!m_BlockingPrepared)
	{
		PrepareBlocking();
		m_BlockingPrepared = true;
	}
	TrialClock(true);
	unsigned int done = 0;
	while (done<iterTS)
	{
		// a block of k timesteps (wavefront or temporal blocking), or one flat timestep
		unsigned int k = 0;
		bool stepped = false;
		if (m_WavefrontK>=1)
		{
			k = BlockLength(iterTS-done, m_WavefrontK);
			if (k>=1)
			{
				WavefrontStep(k);
				stepped = true;
			}
		}
		else if (m_Block>=0)
		{
			const std::vector<Engine_BlockedPlan>& plans = m_BlockCandidates[m_Block];
			k = BlockLength(iterTS-done, plans.front().k);
			if (k>=2)
				RunBlock(plans[plans.front().k - k]);
		}
		if (!stepped && (k<2))
		{
			k = 1;
			// an extension that needs the whole domain between the main updates (the steady-state
			// check reads the energy of all fields) gets the two main updates
			bool fused = m_Fused && !m_FlatSplit;
			for (size_t n=0; n<m_GPU_exts.size() && fused; ++n)
				fused = !m_GPU_exts[n]->NeedsFlatStep(numTS);
			if (fused)
				FusedStep();
			else
			{
				VoltageHalfStep();
				CurrentHalfStep();
			}
			NextTimestep();
		}
		done += k;
		TrialProgress(k);
	}
	TrialClock(false);
	FinishBatch();
	return true;
}

// A sub-grid follows in every half step, then the coupling of the two (the order
// of Engine_ThreadPool: the innermost coupling first).

void Engine_GPU::VoltageHalfStep()
{
	DeviceHalfStep(false, Domain(), numTS, [this]() {m_Backend->UpdateVoltages(Domain());});

	if (m_SubGrid)
	{
		static_cast<Engine_GPU*>(m_SubGrid)->VoltageHalfStep();
		SyncSubGridVoltages();
	}
}

void Engine_GPU::CurrentHalfStep()
{
	DeviceHalfStep(true, Domain(), numTS, [this]() {m_Backend->UpdateCurrents(Domain());});

	if (m_SubGrid)
	{
		static_cast<Engine_GPU*>(m_SubGrid)->CurrentHalfStep();
		SyncSubGridCurrents();
	}
}

bool Engine_GPU::CalcFastEnergy(const unsigned int numNodes[3], double& E_energy, double& H_energy) const
{
	return m_Backend->CalcFastEnergy(numNodes, E_energy, H_energy);
}

void Engine_GPU::NextTimestep()
{
	++numTS;
	if (m_SubGrid)
		static_cast<Engine_GPU*>(m_SubGrid)->NextTimestep();
}

void Engine_GPU::FinishBatch()
{
	// the sub-grid first fills itself from its own sub-grids (see Engine_ThreadPool::IterateTS())
	if (m_SubGrid)
	{
		static_cast<Engine_GPU*>(m_SubGrid)->FinishBatch();
		InterpolateFromSubGrid();
	}
	if (m_SharedMemory)
	{
		// the host mirror is the device memory
		VoltagesToHost();
		CurrentsToHost();
	}
	else
	{
		// read on demand, see GetVolt()
		MarkStale(m_StaleVolt);
		MarkStale(m_StaleCurr);
		// IterateTS() returns with its timesteps done, as on the CPU, e.g. for the
		// speed of the run: the kernels run asynchronously
		m_Backend->Synchronize();
	}
}
