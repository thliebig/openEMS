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

#ifndef ENGINE_PLAN_H
#define ENGINE_PLAN_H

#include <algorithm>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

//! A box of mesh lines, [start, stop) per axis
struct Engine_Box
{
	unsigned int start[3];
	unsigned int stop[3];

	bool Empty() const {return (start[0]>=stop[0]) || (start[1]>=stop[1]) || (start[2]>=stop[2]);}
	bool Contains(unsigned int x, unsigned int y, unsigned int z) const
	{
		return (x>=start[0]) && (x<stop[0]) && (y>=start[1]) && (y<stop[1]) && (z>=start[2]) && (z<stop[2]);
	}
};

//! Whether \a box (all cells if NULL) holds the cell (x, y, z): the filter of the extensions' box hooks
inline bool Engine_Box_Contains(const Engine_Box* box, unsigned int x, unsigned int y, unsigned int z)
{
	return (box==NULL) || box->Contains(x, y, z);
}

//! The work of the threads of Engine_ThreadPool in a half step
/*!
  Per thread the boxes of its voltage and of its current update. The plan is
  in mesh coordinates; how a box maps to memory is the engine's business
  (Engine::UpdateVoltages(const Engine_Box&)). A generator builds the plan from
  what the engine can update; the pool only walks it.

  The voltages are updated on the lines [0, numLines) of each axis, the
  currents on [0, numLines-1): the last line of an axis has no current.
  */
struct Engine_Plan
{
	std::vector< std::vector<Engine_Box> > volt;   //!< per thread its voltage boxes
	std::vector< std::vector<Engine_Box> > curr;   //!< per thread its current boxes

	unsigned int GetNumThreads() const {return volt.size();}

	//! The flat sweep: the domain split into one box per thread along \a splitAxis; fewer threads than requested if the axis has fewer lines
	/*!
	  \a first: per axis the first line updated (default 0), e.g. the outer grid of a
	  cylindrical multi-grid leaves the lines its sub-grid covers (Operator::CalcStartStopLines())
	  */
	static Engine_Plan Flat(const unsigned int numLines[3], unsigned int numThreads, int splitAxis, const unsigned int* first=NULL);
};

//! One half step of one thread in a blocked plan: the voltages or currents of a box at timestep t of the block
struct Engine_Step
{
	bool volt;
	unsigned int t;
	Engine_Box box;
};

//! Several timesteps per cache-sized tile (temporal blocking)
/*!
  A block advances the whole domain by k timesteps in phases; a barrier ends
  each phase, within a phase each thread walks its steps in order. Every cell
  is updated exactly once per half step, its neighbours at the right time
  levels (tests/test_engine_plan.cpp). The extensions run per step on its box
  (Engine_Extension::SupportsBoxes()).
  */
struct Engine_BlockedPlan
{
	unsigned int k = 0;   //!< the timesteps of a block
	unsigned int tiles[2] = {0, 0};   //!< the tiles along the split and the mid axis
	std::vector< std::vector< std::vector<Engine_Step> > > phases;   //!< [phase][thread] its steps

	unsigned int GetNumThreads() const {return phases.empty() ? 0 : phases[0].size();}
	//! The bytes of the \a spanned caches that \a numThreads threads fill at least, of \a caches (the bytes of each) for \a cores cores
	/*!
	  The smallest ones: the trials still find larger tiles and the flat sweep, but a model said to fit the cache gets no trials.
	  */
	static size_t SpannedCache(std::vector<size_t> caches, unsigned int numThreads, unsigned int cores, unsigned int& spanned);

	//! The tiles of \a width lines at least along an axis of \a N lines; the lines left over are spread over the tiles
	static unsigned int TileCount(unsigned int N, unsigned int width) {return (std::max)(1u, N/(std::max)(1u, width));}

	//! Parallelograms of \a widthS lines along \a splitAxis by \a widthM along \a midAxis, one tile after the other, for a single thread (a GPU)
	/*!
	  Along each axis a tile moves down by a line per timestep: V_t on
	  [a-t, b-t), I_t on [a-t-1, b-t-1), so over a block its data drift by k
	  lines. It reads only lines of the tiles before it along either axis,
	  which those have finished up to there (and not further), so
	  no wedges are needed, but the tiles run in order, along the mid axis
	  first, each through all k timesteps; one phase. The first tile of an axis
	  starts at line 0 at every step, the last reaches its end. Needs widths
	  >= 2k+1, the tiles are equally wide to a line; a width of the whole
	  axis does not cut it.
	  */
	static Engine_BlockedPlan Parallelograms(const unsigned int numLines[3], int splitAxis, int midAxis,
	                                         unsigned int widthS, unsigned int widthM, unsigned int k);
	//! Trapezoids along two axes, \a widthS lines along \a splitAxis by \a widthM along \a midAxis, each tile on one thread
	/*!
	  Per axis the trapezoids of a tile (the cores, shrinking by a line per
	  timestep on each side that borders another tile) and the wedges between
	  them, which grow into the gaps; their products in four phases:
	  the cores, the wedges along the split axis (cores along the mid axis), the
	  wedges along the mid axis, the corners where both meet. The pieces of a
	  phase do not touch each other, so a thread takes a piece through all k
	  timesteps on its own: four barriers per block, and the tile size no longer
	  grows with the cross-section. The pieces of a phase are dealt to the
	  threads in order, about the same number of cells each. Needs widths
	  >= 2k+1, the tiles are equally wide to a line.
	  */
	static Engine_BlockedPlan Tiles(const unsigned int numLines[3], unsigned int numThreads, int splitAxis, int midAxis,
	                                unsigned int widthS, unsigned int widthM, unsigned int k);
	//! Trapezoids of \a width lines at least along \a splitAxis, each swept along \a midAxis by a wavefront on one thread
	/*!
	  The cores and the wedges of Tiles() along the split axis only, in two
	  phases. A thread takes its piece along the mid axis in slabs of SLAB
	  lines, one after the other, each through all k timesteps, a line down per
	  timestep (as the tiles of Parallelograms()). So a line stays in the cache
	  from its first to its last timestep of a phase: it is read from memory
	  twice per block, not once in each of the four phases of Tiles(). But only
	  the split axis feeds the threads: with fewer tiles than threads some are
	  idle. The tiles are a multiple of the threads if there are enough.
	  */
	static Engine_BlockedPlan Wavefronts(const unsigned int numLines[3], unsigned int numThreads, int splitAxis, int midAxis,
	                                     unsigned int width, unsigned int k);
	enum {SLAB = 2};   //!< the lines a wavefront advances by along the mid axis
	//! The tiles of Wavefronts() along a split axis of \a N lines
	static unsigned int WavefrontCount(unsigned int N, unsigned int width, unsigned int numThreads);
};

//! The blocked plans an engine offers its thread pool (Engine::BuildBlockedPlans())
/*!
  Each candidate is a set of plans, one per k by decreasing k (the processing
  between two calls of the engine may leave fewer timesteps than the largest
  k). The candidates are ordered, e.g. by decreasing tile size. With a trial
  window the pool runs, at the start of the run, candidates for that many
  seconds each (after a warm-up of \a start): \a start, then on to the next
  as long as each is faster than the one before; if already the one after
  \a start is slower, from \a start towards the first. Then each of the last
  \a others candidates, which are not part of that search, and the flat sweep,
  and it keeps the fastest: the blocked and the flat sweep compute the same,
  so it may switch between two chunks of the trials. Without a window it runs
  \a start.
  */
struct Engine_BlockedChoice
{
	std::vector< std::vector<Engine_BlockedPlan> > candidates;
	std::vector<std::string> names;   //!< of each candidate, for the report of the trials
	unsigned int start = 0;    //!< the candidate expected fastest
	unsigned int others = 0;   //!< the candidates at the end that are of another kind, all tried
	double trialSeconds = 0;   //!< 0: no trials, \a start
};

//! The tiles of the temporal blocking the environment variable \a name sets, as (k, W): "0" none, "k:W" or "k:W,k:W,..." (k timesteps per block, at least 2; tiles of W lines, at least 2k+1, "k" alone the narrowest)
/*!
  For OPENEMS_CPU_TBLOCK and OPENEMS_GPU_TBLOCK. Returns false if the variable is
  unset or empty (the engine chooses), true with \a tiles empty for "0". Throws
  std::invalid_argument for anything else. With \a waves a tile may end in "w"
  (Engine_BlockedPlan::Wavefronts()), which sets its entry there.
  */
bool Engine_TilesFromEnv(const char* name, std::vector< std::pair<unsigned int, unsigned int> >& tiles, std::vector<bool>* waves=NULL);
//! The number the environment variable \a name sets, \a fallback if it is unset or empty; throws std::invalid_argument if it is no number, negative, or 0 and not \a zero
double Engine_NumberFromEnv(const char* name, double fallback, bool zero);

#endif // ENGINE_PLAN_H
