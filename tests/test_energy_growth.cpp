/*
*	Copyright (C) 2026 Kevin Juszczyk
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
  Tests for EnergyGrowth, the check for fields that grow after the sources
  have ended: made-up energies at each limit of its rule, what it says about
  them, and the end of the pulse for the kinds of signals.

  Run through ctest, see test_engine_plan.cpp. Exits non-zero and prints
  "FAIL: ..." per failed check.
*/

#include "FDTD/energy_growth.h"

#include <climits>
#include <iostream>
#include <string>
#include <vector>

static int g_failures = 0;

static void Check(const std::string& name, const std::string& result, const std::string& expected)
{
	if (result==expected)
		return;
	std::cerr << "FAIL: " << name << ": " << result << ", expected " << expected << std::endl;
	++g_failures;
}

static void Check(const std::string& name, unsigned int result, unsigned int expected)
{
	Check(name, std::to_string(result), std::to_string(expected));
}

// the end of the signal, at a timestep of 1 s, 2 of them per Nyquist period of 0.25 Hz
static unsigned int EndOf(Excitation& exc)
{
	exc.Reset(1);
	exc.buildExcitationSignal(100);
	return exc.GetEndTimestep();
}

struct Part {unsigned int stop; double energy, total=0;};   // the energy up to (including) the timestep stop

// the first timestep with a growing energy, 0 if there is none, and what is said at the end
struct Result {unsigned int timestep=0; std::string state, change;};

// the pulse ends at timestep 1, that of the last source 4 later: the sections end at the timesteps
// 25, 50, 100 and 200
static Result Run(const std::vector<Part>& parts)
{
	Excitation exc;
	exc.SetupCustomExcite("if(t<1,1,0)", 0.25, 0.25);
	EndOf(exc);
	EnergyGrowth growth("energy", exc, 4);
	Result result;
	unsigned int timestep = 0;
	for (const Part& part : parts)
		while (timestep<part.stop)
			if (growth.Update(++timestep, part.energy, part.total) && (result.timestep==0))
				result.timestep = timestep;
	result.state = growth.GetState();
	std::ostringstream change;
	growth.ReportChange(change);
	result.change = change.str();
	return result;
}

static unsigned int GrowsAt(const std::vector<Part>& parts)
{
	return Run(parts).timestep;
}

int main()
{
	Check("more than 30 times", GrowsAt({{25, 1e-20}, {99, 30.01e-20}}), 26);
	Check("largest value of a section", GrowsAt({{24, 2}, {25, 1}, {99, 59}}), 0);
	Check("-60dB of the maximum", GrowsAt({{25, 1e6}, {50, 1e-3}, {99, 0.99}}), 0);
	Check("above -60dB of the maximum", GrowsAt({{25, 1e6}, {50, 1e-3}, {99, 1.01}}), 51);
	// here the rounding errors make an energy of up to (timestep/10)^2
	const double total = 0.01*pow(FLT_EPSILON, -2);
	Check("above the rounding errors", GrowsAt({{59, 1}, {60, 35.9, total}, {99, 37.3, total}}), 61);
	// here they may make any energy, but it grows like the square of the time
	Check("faster than rounding errors",
		GrowsAt({{25, 1}, {49, 2}, {50, 1}, {51, 62.42, 1e30}, {99, 64.9, 1e30}}), 52);
	Check("lowest section over the square of the time", GrowsAt({{25, 1}, {50, 30}, {99, 125, 1e30}}), 51);

	// a pulse with a peak of 100, then an energy that grows from timestep 51 on
	std::vector<Part> parts = {{10, 1}, {11, 100}, {25, 2}, {50, 3}, {51, 100}};
	Check("no time has passed", Run(parts).change, "");
	parts.push_back({61, 100});
	Check("no change", Run(parts).change, "RunFDTD: Warning: since timestep 51 the energy has grown by 0.0 dB "
		"(0.00 dB per 1000 timesteps), to 0.0 dB above its peak during the pulse\n");
	parts.push_back({71, 105});
	Check("state", Run(parts).state, "timestep 71, energy 0.2 dB above its peak during the pulse");
	Check("grown", Run(parts).change, "RunFDTD: Warning: since timestep 51 the energy has grown by 0.2 dB "
		"(10.59 dB per 1000 timesteps), to 0.2 dB above its peak during the pulse\n");
	parts.insert(parts.end(), {{150, 95}, {201, 1}});
	Check("fallen, the largest value of the last section", Run(parts).change, "RunFDTD: since timestep 51 the "
		"energy has fallen by 0.2 dB (1.49 dB per 1000 timesteps), to 0.2 dB below its peak during the pulse\n");
	parts.push_back({202, std::numeric_limits<double>::infinity()});
	Check("overflow", Run(parts).change, "");

	Excitation exc;
	exc.SetupGaussianPulse(0.1, 0.1);
	Check("Gaussian pulse", EndOf(exc), 29);
	exc.SetupCustomExcite("if(t<19.2,1,0)-if(t<10,1,0)", 0.25, 0.25);
	Check("custom pulse", EndOf(exc), 20);
	exc.SetupCustomExcite("0", 0.25, 0.25);
	Check("custom signal of zeros", EndOf(exc), 0);
	exc.SetupStepExcite(0.25);
	Check("step", EndOf(exc), UINT_MAX);

	if (g_failures==0)
		std::cout << "test_energy_growth: all checks passed" << std::endl;
	return g_failures ? 1 : 0;
}
