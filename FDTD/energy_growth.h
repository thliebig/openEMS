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

#ifndef ENERGY_GROWTH_H
#define ENERGY_GROWTH_H

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include "excitation.h"

//! Notices an energy that grows although the sources have ended, as in an unstable simulation
/*!
  The energy of a passive model can only fall then, but its estimate ripples while the energy moves
  between cells, materials and lumped elements. The largest value over a long time does not: the time
  is cut into sections, each as long as the run before it, and the energy is compared with the lowest
  of their largest values. In healthy models it stays below 30 times that.

  Rounding errors let a small energy grow in healthy models, too: a static electric field, left by the
  pulse, has the same rounding error in every timestep, and the magnetic field collects these errors.
  Their energy grows like the square of the time: an energy that they can explain is compared with the
  sections as if these had grown on like that.
  */
class EnergyGrowth
{
public:
	//! The first section holds the pulse of the last source, which starts at the timestep \a delay,
	//! and 10 Nyquist periods for the fields to spread; the \a name is for the messages
	EnergyGrowth(const std::string& name, const Excitation& exc, double delay)
		: m_name(name), m_sectionEnd(delay + exc.GetEndTimestep() + 10*exc.GetNyquistNum()) {}

	//! Take the energy at a timestep, returns true if it has grown; if it is only a part of the \a total
	//! energy, the rounding errors of the rest add up in it
	bool Update(unsigned int timestep, double energy, double total=0)
	{
		const double time2 = pow(timestep, 2);
		m_max = (std::max)(m_max, energy);
		m_sectionMax = (std::max)(m_sectionMax, energy);
		// what rounding errors can explain: FLT_EPSILON of the fields in every timestep, always in
		// the same direction, but not 30 times the growth up to an earlier section
		const double rounding = (std::min)(total*pow(FLT_EPSILON, 2), 30*m_drift)*time2;
		// a growth below -60dB of the maximum does no harm yet
		const bool grown = energy>(std::max)({30*m_level, 1e-6*m_max, rounding});
		if (timestep>=m_sectionEnd)
		{
			if (!m_peak)
				m_peak = m_sectionMax;
			m_lastMax = m_sectionMax;
			m_level = (std::min)(m_level, m_sectionMax);
			m_drift = (std::min)(m_drift, m_sectionMax/time2);
			m_sectionMax = 0;
			m_sectionEnd *= 2;
		}
		m_timestep = timestep;
		if (grown && !m_start)
		{
			m_start = timestep;
			m_startdB = GetdB();
		}
		return grown;
	}

	//! The timestep and the energy, e.g. "timestep 4030, energy 12.3 dB below its peak during the pulse"
	std::string GetState() const
	{
		return "timestep " + std::to_string(m_timestep) + ", " + m_name + " " + DistanceToPeak();
	}

	//! Tell what the energy has done since Update() first returned true, as a warning if it has grown; nothing
	//! if that is not known: no time has passed, or the fields overflowed
	void ReportChange(std::ostream& out) const
	{
		const double change = GetdB() - m_startdB;
		const double rate = 1000*change/(m_timestep-m_start);
		if (!std::isfinite(rate))
			return;
		std::ostringstream text;   // the format of out stays as it is
		text << std::fixed << "RunFDTD: " << (change<0 ? "" : "Warning: ") << "since timestep " << m_start
		     << " the " << m_name << " has " << (change<0 ? "fallen" : "grown") << " by "
		     << std::setprecision(1) << fabs(change) << " dB (" << std::setprecision(2) << fabs(rate)
		     << " dB per 1000 timesteps), to " << DistanceToPeak();
		out << text.str() << std::endl;
	}

protected:
	//! The energy in dB of its peak during the pulse; as it ripples, the largest value since the last section began
	double GetdB() const {return 10*log10((std::max)(m_lastMax, m_sectionMax)/m_peak);}

	//! E.g. "12.3 dB below its peak during the pulse"
	std::string DistanceToPeak() const
	{
		const double dB = GetdB();
		std::ostringstream text;
		text << std::fixed << std::setprecision(1) << fabs(dB) << " dB " << (dB<0 ? "below" : "above")
		     << " its peak during the pulse";
		return text.str();
	}

	std::string m_name;
	double m_sectionEnd, m_sectionMax=0, m_max=0;
	double m_level=std::numeric_limits<double>::infinity(), m_drift=m_level;
	double m_peak=0, m_lastMax=0, m_startdB=0;   // for the messages only
	unsigned int m_timestep=0, m_start=0;
};

#endif // ENERGY_GROWTH_H
