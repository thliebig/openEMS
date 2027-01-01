/*
*	Copyright (C) 2010 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#ifndef EXCITATION_H
#define EXCITATION_H

#include <cmath>
#include <vector>
#include <string>
#include "tools/constants.h"

class Excitation
{
public:
	enum ExciteTypes {UNDEFINED=-1, GaussianPulse=0, Sinusoidal=1, DiracPulse=2, Step=3, CustomExcite=10};
	Excitation();
	virtual ~Excitation();

	virtual void Reset( double timestep );

	//! Gaussian pulse at \a f0 with the -20dB half bandwidth \a fc
	/*!
	  With \a dcFree the carrier is a sine instead of a cosine: the pulse is odd
	  about its center, so it has no DC part and a soft excitation leaves no
	  static charge behind. Its spectrum is the same away from DC; below about
	  f0-fc it falls to zero at DC. At f0=0 it is the derivative of the
	  Gaussian (monocycle) instead, with its peak at about 0.47*fc.
	  */
	void SetupGaussianPulse(double f0, double fc, bool dcFree=false);
	void SetupSinusoidal(double f0);
	void SetupDiracPulse(double fmax);
	void SetupStepExcite(double fmax);
	void SetupCustomExcite(std::string str, double f0, double fmax);

	double GetCenterFreq() {return m_f0;}
	double GetCutOffFreq() {return m_fc;}
	bool GetGaussDCFree() const {return m_GaussDCFree;}
	double GetMaxFreq() {return m_f_max;}

	//! Throws if the signal is not defined or the timestep is not valid
	void buildExcitationSignal(unsigned int maxTS);

	//! Get the excitation timestep with the (first) max amplitude
	virtual unsigned int GetMaxExcitationTimestep() const;

	//! Get the timestep at which the pulse has ended, UINT_MAX for a step
	unsigned int GetEndTimestep() const;

	void SetNyquistNum(unsigned int nyquist) {m_nyquistTS=nyquist;}
	unsigned int GetNyquistNum() const {return m_nyquistTS;}

	//! Dump voltage excitation signal to ASCII file
	void DumpVoltageExcite(std::string filename);

	//! Dump current excitation signal to ASCII file
	void DumpCurrentExcite(std::string filename);

	//! Get the used timestep
	double GetTimestep() const {return m_dT;}

	//! Get the type of excitation
	int GetExciteType() const {return m_Excit_Type;}

	//! Get the length of the excitation signal
	unsigned int GetLength() const {return m_length;}

	//! Get the max frequency excited by this signal
	double GetMaxFrequency() const {return m_f_max;}

	//! Get the frequency of interest
	double GetFrequencyOfInterest() const {return m_foi;}

	//! Get the signal period, 0 if not a periodical signal
	double GetSignalPeriod() const {return m_SignalPeriod;}
	//! Get the signal period in timesteps (rounded), 0 if not a periodical signal
	unsigned int GetSignalPeriodTS() const {return (m_SignalPeriod>0 && m_dT>0) ? (unsigned int)std::lround(m_SignalPeriod/m_dT) : 0;}

	std::string GetCustomFunction() const {return m_CustomExc_Str;}

	FDTD_FLOAT* GetVoltageSignal() const {return m_signal_volt;}
	FDTD_FLOAT* GetCurrentSignal() const {return m_signal_curr;}

protected:
	double m_dT;
	unsigned int m_nyquistTS;
	double m_SignalPeriod;
	ExciteTypes m_Excit_Type;

	//Excitation time-signal
	unsigned int m_length;
	FDTD_FLOAT* m_signal_volt;
	FDTD_FLOAT* m_signal_curr;

	// center frequency
	double m_f0;

	// cutoff-frequency (Gaussian pulse only)
	double m_fc;
	// sine carrier, no DC part (Gaussian pulse only)
	bool m_GaussDCFree;

	std::string m_CustomExc_Str;
	double m_user_f_max;    // as given by the user, Reset() clears m_f_max

	// max frequency
	double m_f_max;
	// frequency of interest
	double m_foi;

	//! Calculate a custom signal
	virtual void CalcCustomExcitation(double f0, int nTS, std::string signal);
	//! Calculate an excitation with center of \a f0 and the half bandwidth \a fc
	virtual void CalcGaussianPulsExcitation(double f0, double fc, int nTS);
	//! The Gaussian pulse at time \a t
	double CalcGaussianPulse(double f0, double fc, double t) const;
	//! The max (-20dB) frequency of the Gaussian pulse
	double CalcGaussianMaxFreq(double f0, double fc) const;
	//! Calculate a sinusoidal excitation with frequency \a f0 and a duration of \a nTS number of timesteps
	virtual void CalcSinusExcitation(double f0, int nTS);
	//! Calculate a dirac impuls excitation
	virtual void CalcDiracPulsExcitation();
	//! Calculate a step excitation
	virtual void CalcStepExcitation();
};

#endif // EXCITATION_H
