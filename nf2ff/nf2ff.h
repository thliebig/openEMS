/*
*	Copyright (C) 2012-2014 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#ifndef NF2FF_H
#define NF2FF_H

#include <vector>
#include <cmath>
#include <complex>
#include <string>

#ifdef _MSC_VER
// members of exported classes are of types of the standard library
#pragma warning(disable:4251)
#endif

#if defined(_WIN32)
	#ifdef BUILD_NF2FF_LIB
	#define NF2FF_EXPORT __declspec(dllexport)
	#else
	#define NF2FF_EXPORT __declspec(dllimport)
	#endif
#else
#define NF2FF_EXPORT
#endif


class TiXmlElement;
class nf2ff_calc;

class NF2FF_EXPORT nf2ff
{
public:
	nf2ff(std::vector<float> freq, std::vector<float> theta, std::vector<float> phi, std::vector<float> center, unsigned int numThreads=0);
	~nf2ff();

	//! Add the far field of a recorded plane; Write2HDF5() stores the data_id of its files with the result
	bool AnalyseFile(std::string E_Field_file, std::string H_Field_file);

	void SetRadius(float radius);
	void SetPermittivity(std::vector<float> permittivity);
	void SetPermeability(std::vector<float> permeability);

	void SetMirror(int type, int dir, float pos);

	double GetTotalRadPower(size_t f_idx) const;
	double GetMaxDirectivity(size_t f_idx) const;

	//! Write results to a hdf5 file
	bool Write2HDF5(std::string filename);

	//! Write the far-field in the legacy format, needed by the Octave/Matlab interface
	void SetLegacyFormat(bool val) {m_legacy_fmt=val;}

	void SetVerboseLevel(int level) {m_Verbose=level;}

	//! How a result file relates to what this object would calculate
	enum ResultState {RESULT_OUTDATED, RESULT_UP_TO_DATE, RESULT_FIELDS_MISSING};
	//! Compare \a filename, written by Write2HDF5(), with the settings of this object and with the
	//! recorded \a files which are there. Deleted recordings leave a result usable, but only all of
	//! them together: with some of them left it is RESULT_FIELDS_MISSING.
	ResultState CheckResult(const std::string &filename, const std::vector<std::string> &files) const;

	//! Calculate as described by an "nf2ff" element. With the attribute ReadCached the result file is
	//! kept if it was calculated with the same settings from the same recorded fields.
	static bool AnalyseXMLNode(TiXmlElement* ti_nf2ff);
	static bool AnalyseXMLFile(std::string filename);

protected:
	//! An ID of all settings which go into the result
	std::string SettingsID() const;

	std::vector<float> m_freq;
	std::vector<float> m_center;
	int m_mirrorType[3] = {0,0,0};
	float m_mirrorPos[3] = {0,0,0};
	std::vector<float> m_permittivity;
	std::vector<float> m_permeability;
	unsigned int m_numTheta;
	unsigned int m_numPhi;
	float* m_theta;
	float* m_phi;
	float m_radius;
	int m_Verbose;
	bool m_legacy_fmt;
	std::vector<nf2ff_calc*> m_nf2ff;
	std::vector<std::string> m_DataIDs; //!< of each file read by AnalyseFile(), E and H in turn
};

#endif // NF2FF_H
