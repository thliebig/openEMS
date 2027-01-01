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

#include "nf2ff.h"
#include "nf2ff_calc.h"
#include "../tools/array_ops.h"
#include "../tools/arraylib/array_ij.h"
#include "../tools/useful.h"
#include "../tools/hdf5_file_reader.h"
#include "../tools/hdf5_file_writer.h"
#include <hdf5.h>
#include <boost/algorithm/string.hpp>
#include <boost/uuid/uuid.hpp>
#include <boost/uuid/uuid_generators.hpp>
#include <boost/uuid/uuid_io.hpp>
#include <algorithm>
#include <clocale>
#include <vector>
#include <cmath>
#include <complex>
#include <fstream>
#include <iostream>
#include <sstream>

//external libs
#include "tinyxml.h"

using namespace std;

nf2ff::nf2ff(vector<float> freq, vector<float> theta, vector<float> phi, vector<float> center, unsigned int numThreads)
{
	setlocale(LC_NUMERIC, "en_US.UTF-8");
	m_freq = freq;
	m_center = (center.size()==3) ? center : vector<float>(3, 0);

	m_numTheta = theta.size();
	m_theta = new float[m_numTheta];
	for (size_t n=0;n<m_numTheta;++n)
		 m_theta[n]=theta.at(n);

	m_numPhi = phi.size();
	m_phi = new float[m_numPhi];
	for (size_t n=0;n<m_numPhi;++n)
		 m_phi[n]=phi.at(n);

	m_nf2ff.resize(freq.size(),NULL);
	for (size_t fn=0;fn<freq.size();++fn)
	{
		m_nf2ff.at(fn) = new nf2ff_calc(freq.at(fn),theta, phi, center);
		if (numThreads)
			m_nf2ff.at(fn)->SetNumThreads(numThreads);
	}
	m_radius = 1;
	m_Verbose = 0;
	m_legacy_fmt = false;
}

nf2ff::~nf2ff()
{
	m_freq.clear();
	for (size_t fn=0;fn<m_nf2ff.size();++fn)
		delete m_nf2ff.at(fn);
	m_nf2ff.clear();

	delete[] m_phi;
	m_phi = NULL;
	delete[] m_theta;
	m_theta = NULL;
}

void nf2ff::SetRadius(float radius)
{
	m_radius = radius;
	for (size_t fn=0;fn<m_nf2ff.size();++fn)
		m_nf2ff.at(fn)->SetRadius(radius);
}

void nf2ff::SetPermittivity(vector<float> permittivity)
{
	if (permittivity.size()==0)
		return;

	m_permittivity = permittivity;
	if (permittivity.size()==1)
	{
		for (size_t fn=0;fn<m_nf2ff.size();++fn)
			m_nf2ff.at(fn)->SetPermittivity(permittivity.at(0));
		return;
	}

	if (permittivity.size()!=m_freq.size())
	{
		cerr << __func__ << ": Error, permittivity vector size must match number of set frequencies! skipping!" << endl;
		return;
	}
	for (size_t fn=0;fn<m_nf2ff.size();++fn)
		m_nf2ff.at(fn)->SetPermittivity(permittivity.at(fn));
}

void nf2ff::SetPermeability(vector<float> permeability)
{
	if (permeability.size()==0)
		return;

	m_permeability = permeability;
	if (permeability.size()==1)
	{
		for (size_t fn=0;fn<m_nf2ff.size();++fn)
			m_nf2ff.at(fn)->SetPermeability(permeability.at(0));
		return;
	}

	if (permeability.size()!=m_freq.size())
	{
		cerr << __func__ << ": Error, permeability vector size must match number of set frequencies! skipping!" << endl;
		return;
	}
	for (size_t fn=0;fn<m_nf2ff.size();++fn)
		m_nf2ff.at(fn)->SetPermeability(permeability.at(fn));
}

void nf2ff::SetMirror(int type, int dir, float pos)
{
	if (m_Verbose>0)
		cerr << "Enable mirror of type: "<< type << " in direction: " << dir << " at: " << pos << endl;
	for (size_t fn=0;fn<m_nf2ff.size();++fn)
		m_nf2ff.at(fn)->SetMirror(type, dir, pos);
	// one mirror per direction, as nf2ff_calc keeps it
	if ((dir>=0) && (dir<3) && ((type==MIRROR_PEC) || (type==MIRROR_PMC)))
	{
		m_mirrorType[dir] = type;
		m_mirrorPos[dir] = pos;
	}
}

string nf2ff::SettingsID() const
{
	// everything which changes the result: add a new setting here, too
	string settings;
	auto add = [&settings](const float* values, size_t num)
	{
		settings += to_string(num) + ':';
		settings.append(reinterpret_cast<const char*>(values), num*sizeof(float));
	};
	add(m_freq.data(), m_freq.size());
	add(m_theta, m_numTheta);
	add(m_phi, m_numPhi);
	add(m_center.data(), m_center.size());
	add(&m_radius, 1);
	add(m_permittivity.data(), m_permittivity.size());
	add(m_permeability.data(), m_permeability.size());
	add(m_mirrorPos, 3);
	for (int type : m_mirrorType)
		settings += to_string(type);
	settings += m_legacy_fmt ? 'L' : 'C';

	boost::uuids::name_generator generator(boost::uuids::uuid{});
	return boost::uuids::to_string(generator(settings));
}

nf2ff::ResultState nf2ff::CheckResult(const string &filename, const vector<string> &files) const
{
	if (!ifstream(filename).good())
		return RESULT_OUTDATED;

	HDF5_File_Reader result(filename);
	vector<string> stored_settings, stored_IDs;
	if (!result.ReadAttribute("/nf2ff", "SettingsID", stored_settings) || !result.ReadAttribute("/nf2ff", "RecordedDataIDs", stored_IDs))
		return RESULT_OUTDATED;

	for (const string &file : files)
	{
		string id = HDF5_File_Reader(file).ReadDataID();
		if (id.empty() || (find(stored_IDs.begin(), stored_IDs.end(), id)==stored_IDs.end()))
			return RESULT_OUTDATED;
	}
	// before the settings: a new calculation would miss the deleted faces
	if (!files.empty() && (files.size()<stored_IDs.size()))
		return RESULT_FIELDS_MISSING;

	return (stored_settings==vector<string>{SettingsID()}) ? RESULT_UP_TO_DATE : RESULT_OUTDATED;
}


double nf2ff::GetTotalRadPower(size_t f_idx) const
{
	return m_nf2ff.at(f_idx)->GetTotalRadPower();
}

double nf2ff::GetMaxDirectivity(size_t f_idx) const
{
	return m_nf2ff.at(f_idx)->GetMaxDirectivity();
}

bool nf2ff::AnalyseXMLNode(TiXmlElement* ti_nf2ff)
{
	if (ti_nf2ff==NULL)
		return false;

	unsigned int numThreads=0;
	int ihelp=0;
	if (ti_nf2ff->QueryIntAttribute("NumThreads",&ihelp) == TIXML_SUCCESS)
	{
		numThreads = ihelp;
		cerr << "nf2ff: Set number of threads to: " << numThreads << endl;
	}
	int Verbose=0;
	if (ti_nf2ff->QueryIntAttribute("Verbose",&Verbose) == TIXML_SUCCESS)
		cerr << "nf2ff: Set verbose level to " << Verbose << endl;
	else
		Verbose = 0;

	const char* attr = NULL;
	attr = ti_nf2ff->Attribute("freq");
	if (attr==NULL)
	{
		cerr << "nf2ff::AnalyseXMLNode: Can't read frequency information..." << endl;
		return false;
	}
	vector<float> freq = SplitString2Float(attr);

	vector<float> center;
	attr = ti_nf2ff->Attribute("Center");
	if (attr!=NULL)
		center = SplitString2Float(attr);

	attr = ti_nf2ff->Attribute("Outfile");
	if (attr==NULL)
	{
		cerr << "nf2ff::AnalyseXMLNode: Can't read output file name..." << endl;
		return false;
	}
	string outfile = string(attr);
	if (outfile.empty())
	{
		cerr << "nf2ff::AnalyseXMLNode: outfile is empty, skipping nf2ff... " << endl;
		return false;
	}

	TiXmlElement* ti_theta = ti_nf2ff->FirstChildElement("theta");
	if (ti_theta==NULL)
	{
		cerr << "nf2ff::AnalyseXMLNode: Can't read theta values ... " << endl;
		return false;
	}
	TiXmlNode* ti_theta_node = ti_theta->FirstChild();
	if (ti_theta_node==NULL)
	{
		cerr << "nf2ff::AnalyseXMLNode: Can't read theta text child ... " << endl;
		return false;
	}
	TiXmlText* ti_theta_text = ti_theta_node->ToText();
	if (ti_theta_text==NULL)
	{
		cerr << "nf2ff::AnalyseXMLNode: Can't read theta text values ... " << endl;
		return false;
	}
	vector<float> theta = SplitString2Float(ti_theta_text->Value());

	TiXmlElement* ti_phi = ti_nf2ff->FirstChildElement("phi");
	if (ti_phi==NULL)
	{
		cerr << "nf2ff::AnalyseXMLNode: Can't read phi values ... " << endl;
		return false;
	}
	TiXmlNode* ti_phi_node = ti_phi->FirstChild();
	if (ti_phi_node==NULL)
	{
		cerr << "nf2ff::AnalyseXMLNode: Can't read phi text child ... " << endl;
		return false;
	}
	TiXmlText* ti_phi_text = ti_phi_node->ToText();
	if (ti_phi_text==NULL)
	{
		cerr << "nf2ff::AnalyseXMLNode: Can't read phi text values ... " << endl;
		return false;
	}
	vector<float> phi = SplitString2Float(ti_phi_text->Value());

	// the recorded files, E and H in turn
	vector<string> files;
	for (TiXmlElement* ti_Planes = ti_nf2ff->FirstChildElement("Planes"); ti_Planes!=NULL; ti_Planes = ti_Planes->NextSiblingElement("Planes"))
	{
		const char* E_name = ti_Planes->Attribute("E_Field");
		const char* H_name = ti_Planes->Attribute("H_Field");
		if ((E_name==NULL) || (H_name==NULL) || (*E_name=='\0') || (*H_name=='\0'))
		{
			cerr << "nf2ff::AnalyseXMLNode: Error, invalid plane entry ... " << endl;
			return false;
		}
		files.push_back(E_name);
		files.push_back(H_name);
	}

	nf2ff* l_nf2ff = new nf2ff(freq,theta,phi,center,numThreads);
	l_nf2ff->SetVerboseLevel(Verbose);

	attr = ti_nf2ff->Attribute("Eps_r");
	if (attr!=NULL)
		l_nf2ff->SetPermittivity(SplitString2Float(attr));

	attr = ti_nf2ff->Attribute("Mue_r");
	if (attr!=NULL)
		l_nf2ff->SetPermeability(SplitString2Float(attr));

	float radius = 1;
	if (ti_nf2ff->QueryFloatAttribute("Radius",&radius) ==  TIXML_SUCCESS)
		l_nf2ff->SetRadius(radius);

	int legacy_fmt = 0;
	if (ti_nf2ff->QueryIntAttribute("LegacyHDF5",&legacy_fmt) == TIXML_SUCCESS)
		l_nf2ff->SetLegacyFormat(legacy_fmt!=0);

	// read mirrors
	TiXmlElement* ti_Mirror = ti_nf2ff->FirstChildElement("Mirror");
	int dir=-1;
	string type;
	float pos=0.0;
	while (ti_Mirror!=NULL)
	{
		type = string(ti_Mirror->Attribute("Type"));
		if (ti_Mirror->QueryIntAttribute("Dir",&dir) != TIXML_SUCCESS)
			dir = -1;
		if (ti_Mirror->QueryFloatAttribute("Pos",&pos) != TIXML_SUCCESS)
			dir = -1;
		if ((dir>=0) && (strcmp(type.c_str(),"PEC")==0))
			l_nf2ff->SetMirror(MIRROR_PEC, dir, pos);
		else if ((dir>=0) && (strcmp(type.c_str(),"PMC")==0))
			l_nf2ff->SetMirror(MIRROR_PMC, dir, pos);
		ti_Mirror = ti_Mirror->NextSiblingElement("Mirror");
	}

	int read_cached = 0;
	if ((ti_nf2ff->QueryIntAttribute("ReadCached",&read_cached) == TIXML_SUCCESS) && read_cached)
	{
		ResultState state = l_nf2ff->CheckResult(outfile, files);
		if (state!=RESULT_OUTDATED)
		{
			if (state==RESULT_UP_TO_DATE)
				cout << "nf2ff: " << outfile << " is up to date, not calculated again" << endl;
			else
				cerr << "nf2ff::AnalyseXMLNode: Error, the result is from more recorded fields than given now: run the simulation again, "
					 << "or, if a face was switched off on purpose, calculate without ReadCached (CalcNF2FF: 'Mode', 1)" << endl;
			delete l_nf2ff;
			return state==RESULT_UP_TO_DATE;
		}
	}
	if (files.empty())
	{
		cerr << "nf2ff::AnalyseXMLNode: Error, no recorded fields, run the simulation first" << endl;
		delete l_nf2ff;
		return false;
	}

	for (size_t n=0;n<files.size();n+=2)
	{
		if (l_nf2ff->AnalyseFile(files.at(n),files.at(n+1))==false)
		{
			cerr << "nf2ff::AnalyseXMLNode: Error, analysing Plane ... " << endl;
			delete l_nf2ff;
			return false;
		}
	}
	bool ok = l_nf2ff->Write2HDF5(outfile);
	delete l_nf2ff;
	return ok;
}

bool nf2ff::AnalyseXMLFile(string filename)
{
	TiXmlDocument doc(filename.c_str());
	if (!doc.LoadFile())
	{
		cerr << "nf2ff::AnalyseXMLFile: Error loading xml-file failed!!! File: " << filename << endl;
		return false;
	}
	TiXmlElement* ti_nf2ff = doc.FirstChildElement("nf2ff");
	if (ti_nf2ff==NULL)
	{
		cerr << "nf2ff::AnalyseXMLFile: Can't read nf2ff ... " << endl;
		return false;
	}

	return AnalyseXMLNode(ti_nf2ff);
}

bool nf2ff::AnalyseFile(string E_Field_file, string H_Field_file)
{
	HDF5_File_Reader E_file(E_Field_file);
	HDF5_File_Reader H_file(H_Field_file);

	if (m_Verbose>0)
		cerr << "nf2ff: Reading planes: " << E_Field_file << " & " << H_Field_file << endl;

	// read E-mesh
	float* E_lines[3]={NULL,NULL,NULL};
	unsigned int E_numLines[3];
	int E_meshType;
	if (E_file.ReadMesh(E_lines, E_numLines, E_meshType) == false)
	{
		cerr << "nf2ff::AnalyseFile: Error reading  E-field mesh..." << endl;
		return false;
	}

	// read H-mesh
	float* H_lines[3]={NULL,NULL,NULL};
	unsigned int H_numLines[3];
	int H_meshType;
	if (H_file.ReadMesh(H_lines, H_numLines, H_meshType) == false)
	{
		cerr << "nf2ff::AnalyseFile: Error reading H-Field mesh..." << endl;
		for (int n=0;n<3;++n)
			delete[] E_lines[n];
		return false;
	}

	// compare E/H meshs
	if (E_meshType!=H_meshType)
	{
		cerr << "nf2ff::AnalyseFile: Error mesh types don't agree" << endl;
		for (int n=0;n<3;++n)
		{
			delete[] H_lines[n];
			delete[] E_lines[n];
		}
		return false;
	}
	if ((E_numLines[0]!=H_numLines[0]) || (E_numLines[1]!=H_numLines[1]) || (E_numLines[2]!=H_numLines[2]))
	{
		cerr << "nf2ff::AnalyseFile: Error mesh dimensions don't agree" << endl;
		for (int n=0;n<3;++n)
		{
			delete[] H_lines[n];
			delete[] E_lines[n];
		}
		return false;
	}
	for (int n=0;n<3;++n)
		for (unsigned int m=0;m<E_numLines[n];++m)
			if (E_lines[n][m]!=H_lines[n][m])
			{
				cerr << "nf2ff::AnalyseFile: Error mesh lines don't agree" << endl;
				for (int n=0;n<3;++n)
				{
					delete[] H_lines[n];
					delete[] E_lines[n];
				}
				return false;
			}

	for (int n=0;n<3;++n)
		delete[] H_lines[n];

	m_DataIDs.push_back(E_file.ReadDataID());
	m_DataIDs.push_back(H_file.ReadDataID());

	bool closedAlpha = false;
	if (E_meshType==1)
		E_file.ReadAttribute("/Mesh", "closed_alpha", closedAlpha, true);

	if (m_Verbose>0)
		cerr << "nf2ff: Data-Size: " << E_numLines[0] << "x" << E_numLines[1] << "x"  << E_numLines[2] << endl;

	// test if FD data available or fallback to TD is necessary
	bool fallBack_TD=false;
	vector<float> FD_freq;
	if (E_file.ReadFrequencies(FD_freq)==false)
		fallBack_TD = true;
	if (FD_freq.size()>0)
	{
		vector<float> H_freq;
		if (H_file.ReadFrequencies(H_freq)==false)
		{
			cerr << "nf2ff::AnalyseFile: Error, number of FD data mismatch, fallback to TD data..." << endl;
			fallBack_TD = true;
		}
		else
		{
			for (size_t nf=0;nf<FD_freq.size();++nf)
				if (FD_freq.at(nf)!=H_freq.at(nf))
				{
					cerr << "nf2ff::AnalyseFile: Error, frequency data mismatch, fallback to TD data..." << endl;
					fallBack_TD = true;
					break;
				}
		}
	}
	else
		fallBack_TD = true;

	// search FD-data frequency index that matches requested nf2ff frequencies
	vector<size_t> FD_index;
	if (fallBack_TD==false)
	{
		FD_index.resize(FD_freq.size(),-1);

		for (size_t n=0;n<m_freq.size();++n)
		{
			bool found=false;
			for (size_t nf=0;nf<FD_freq.size();++nf)
			{
				if (FD_freq.at(nf)==m_freq.at(n))
				{
					FD_index.at(n)=nf;
					found = true;
					break;
				}
			}
			if (found==false)
			{
				fallBack_TD=true;
				cerr << "nf2ff::AnalyseFile: Frequency " << m_freq.at(n) << " not found in FD data, general fallback to TD data..." << endl;
				break;
			}
		}
	}

	if (fallBack_TD)
	{
		vector<ArrayLib::ArrayNIJK<std::complex<float>>*> E_fd_data;
		vector<ArrayLib::ArrayNIJK<std::complex<float>>*> H_fd_data;

		if (m_Verbose>1)
			cerr << "nf2ff: calculate dft..." << endl;

		if (E_file.CalcFDVectorData(m_freq,E_fd_data)==false)
		{
			for (int n=0;n<3;++n)
				delete[] E_lines[n];
			return false;
		}
		for (size_t fn=0;fn<E_fd_data.size();++fn)
		{
			if ((E_fd_data.at(fn)->extent(1)!=E_numLines[0]) || (E_fd_data.at(fn)->extent(2)!=E_numLines[1]) || (E_fd_data.at(fn)->extent(3)!=E_numLines[2]) )
			{
				cerr << E_fd_data.at(fn)->extent(1) << " != " << E_numLines[0]  << ", " <<  E_fd_data.at(fn)->extent(2) << " != " << E_numLines[1]  << ", " <<  E_fd_data.at(fn)->extent(3) << " != " << E_numLines[2] << endl;
				cerr << "nf2ff::AnalyseFile: E FD data size mismatch... " << endl;
				for (size_t fn=0;fn<m_nf2ff.size();++fn)
					delete E_fd_data.at(fn);
				for (int n=0;n<3;++n)
					delete[] E_lines[n];
				return false;
			}
		}

		if (H_file.CalcFDVectorData(m_freq,H_fd_data)==false)
		{
			for (size_t fn=0;fn<m_nf2ff.size();++fn)
				delete E_fd_data.at(fn);
			for (int n=0;n<3;++n)
				delete[] E_lines[n];
			return false;
		}
		for (size_t fn=0;fn<E_fd_data.size();++fn)
		{
			if ((H_fd_data.at(fn)->extent(1)!=E_numLines[0]) || (H_fd_data.at(fn)->extent(2)!=E_numLines[1]) || (H_fd_data.at(fn)->extent(3)!=E_numLines[2]) )
			{
				cerr << H_fd_data.at(fn)->extent(1) << " != " << E_numLines[0]  << ", " <<  H_fd_data.at(fn)->extent(2) << " != " << E_numLines[1]  << ", " <<  H_fd_data.at(fn)->extent(3) << " != " << E_numLines[2] << endl;
				cerr << "nf2ff::AnalyseFile: H FD data size mismatch... " << endl;
				for (size_t fn=0;fn<m_nf2ff.size();++fn)
					delete E_fd_data.at(fn);
				for (size_t fn=0;fn<m_nf2ff.size();++fn)
					delete H_fd_data.at(fn);
				for (int n=0;n<3;++n)
					delete[] E_lines[n];
				return false;
			}
		}
		if (m_Verbose>0)
			cerr << "nf2ff: Analysing far-field for " <<  m_nf2ff.size() << " frequencies.  " << endl;

		for (size_t fn=0;fn<m_nf2ff.size();++fn)
		{
			if (m_Verbose>1)
				cerr << "nf2ff: f = " << m_freq.at(fn) << "Hz (" << fn+1 << "/" << m_freq.size() << ") ...";
			if (!m_nf2ff.at(fn)->AddPlane(E_lines, E_numLines, *E_fd_data.at(fn), *H_fd_data.at(fn), E_meshType, closedAlpha))
			{
				for (size_t fn=0;fn<m_nf2ff.size();++fn)
				{
					delete E_fd_data.at(fn);
					delete H_fd_data.at(fn);
				}
				for (int n=0;n<3;++n)
					delete[] E_lines[n];
				return false;
			}
			if (m_Verbose>1)
				cerr << " done." << endl;
		}

	}
	else
	{
		ArrayLib::ArrayNIJK<std::complex<float>> E_fd_data;
		ArrayLib::ArrayNIJK<std::complex<float>> H_fd_data;
		for (size_t n=0;n<m_freq.size();++n)
		{
			if (!E_file.GetFDVectorData(FD_index.at(n), E_fd_data))
			{
				for (int n=0;n<3;++n)
					delete[] E_lines[n];
				return false;
			}
			if ((E_fd_data.extent(1)!=E_numLines[0]) || (E_fd_data.extent(2)!=E_numLines[1]) || (E_fd_data.extent(3)!=E_numLines[2]) )
			{
				cerr << E_fd_data.extent(1) << " != " << E_numLines[0]  << ", " <<  E_fd_data.extent(2) << " != " << E_numLines[1]  << ", " <<  E_fd_data.extent(3) << " != " << E_numLines[2] << endl;
				cerr << "nf2ff::AnalyseFile: E- FD data size mismatch... " << endl;
				for (int n=0;n<3;++n)
					delete[] E_lines[n];
				return false;
			}

			if (!H_file.GetFDVectorData(FD_index.at(n), H_fd_data))
			{
				for (int n=0;n<3;++n)
					delete[] E_lines[n];
				return false;
			}
			if ((H_fd_data.extent(1)!=E_numLines[0]) || (H_fd_data.extent(2)!=E_numLines[1]) || (H_fd_data.extent(3)!=E_numLines[2]) )
			{
				cerr << H_fd_data.extent(1) << " != " << E_numLines[0]  << ", " <<  H_fd_data.extent(2) << " != " << E_numLines[1]  << ", " <<  H_fd_data.extent(3) << " != " << E_numLines[2] << endl;
				cerr << "nf2ff::AnalyseFile: H- FD data size mismatch... " << endl;
				for (int n=0;n<3;++n)
					delete[] E_lines[n];
				return false;
			}

			if (m_Verbose>1)
				cerr << "nf2ff: f = " << m_freq.at(n) << "Hz (" << n+1 << "/" << m_freq.size() << ") ...";
			if (!m_nf2ff.at(n)->AddPlane(E_lines, E_numLines, E_fd_data, H_fd_data, E_meshType, closedAlpha))
			{
				for (int n=0;n<3;++n)
					delete[] E_lines[n];
				return false;
			}
			if (m_Verbose>1)
				cerr << " done." << endl;
		}
	}

	for (int n=0;n<3;++n)
		delete[] E_lines[n];

	return true;
}

bool nf2ff::Write2HDF5(string filename)
{
	HDF5_File_Writer hdf_file(filename);

	//write mesh information
	hdf_file.SetCurrentGroup("/Mesh");
	size_t meshsize[1]={m_numTheta};
	if (hdf_file.WriteData(string("theta"),m_theta,1,meshsize)==false)
		return false;
	meshsize[0]=m_numPhi;
	if (hdf_file.WriteData(string("phi"),m_phi,1,meshsize)==false)
		return false;
	meshsize[0]=1;
	float rad[1]={m_radius};
	if (hdf_file.WriteData(string("r"),rad,1,meshsize)==false)
		return false;

	float attr_value = 2;
	hdf_file.WriteAttribute("/Mesh", "MeshType", &attr_value, 1);

	hdf_file.WriteAttribute("/", "openEMS_HDF5_version", OPENEMS_HDF5_VERSION);
	if (m_legacy_fmt)
		hdf_file.WriteAttribute("/", "legacy_fmt", true);

	//write field data, as one complex dataset per frequency, stored (theta,phi).
	//the legacy format splits the complex data into a real and an imaginary
	//dataset and stores them (phi,theta), the only layout Octave can read.
	size_t dim = 2;
	size_t datasize[2]={m_numTheta,m_numPhi};
	size_t legacy_datasize[2]={m_numPhi,m_numTheta};
	//buffer to transpose into, needed for the legacy format only
	double* buffer = NULL;
	if (m_legacy_fmt)
		buffer = new double[m_numTheta*m_numPhi];
	ArrayLib::ArrayIJ<std::complex<double> >* field_data;
	string field_names[2]={"E_theta", "E_phi"};
	for (int n=0;n<2;++n)
	{
		hdf_file.SetCurrentGroup("/nf2ff/" + field_names[n] + "/FD");
		for (size_t fn=0;fn<m_freq.size();++fn)
		{
			stringstream ss;
			ss << "f" << fn;
			if (n==0)
				field_data = m_nf2ff.at(fn)->GetETheta();
			else
				field_data = m_nf2ff.at(fn)->GetEPhi();

			bool success = true;
			if (m_legacy_fmt)
			{
				size_t pos = 0;
				for (size_t j=0;j<m_numPhi;++j)
					for (size_t i=0;i<m_numTheta;++i)
					{
						buffer[pos++]=real((*field_data)(i, j));
					}
				success = hdf_file.WriteData(ss.str() + "_real",buffer,dim,legacy_datasize);

				pos = 0;
				for (size_t j=0;j<m_numPhi;++j)
					for (size_t i=0;i<m_numTheta;++i)
					{
						buffer[pos++]=imag((*field_data)(i, j));
					}
				success &= hdf_file.WriteData(ss.str() + "_imag",buffer,dim,legacy_datasize);
			}
			else
				success = hdf_file.WriteData(ss.str(),field_data->data(),dim,datasize);

			if (success==false)
			{
				delete[] buffer;
				cerr << "nf2ff::Write2HDF5: Error writing field data" << endl;
				return false;
			}
		}
	}

	//dump radiated power
	hdf_file.SetCurrentGroup("/nf2ff/P_rad/FD");
	for (size_t fn=0;fn<m_freq.size();++fn)
	{
		stringstream ss;
		ss << "f" << fn;
		ArrayLib::ArrayIJ<double>* rad_power = m_nf2ff.at(fn)->GetRadPower();

		bool success = true;
		if (m_legacy_fmt)
		{
			size_t pos = 0;
			for (size_t j=0;j<m_numPhi;++j)
				for (size_t i=0;i<m_numTheta;++i)
				{
					buffer[pos++]=(*rad_power)(i, j);
				}
			success = hdf_file.WriteData(ss.str(),buffer,dim,legacy_datasize);
		}
		else
			success = hdf_file.WriteData(ss.str(),rad_power->data(),dim,datasize);

		if (success==false)
		{
			delete[] buffer;
			cerr << "nf2ff::Write2HDF5: Error writing field data" << endl;
			return false;
		}
	}
	delete[] buffer;

	//write frequency attribute
	hdf_file.WriteAttribute("/nf2ff", "Frequency",m_freq);

	//what this result was calculated from
	if (m_DataIDs.size()>0)
		hdf_file.WriteAttribute("/nf2ff", "RecordedDataIDs", m_DataIDs);

	buffer = new double[m_freq.size()];
	//write radiated power attribute
	for (size_t fn=0;fn<m_freq.size();++fn)
		buffer[fn] = GetTotalRadPower(fn);
	hdf_file.WriteAttribute("/nf2ff", "Prad",buffer,m_freq.size());
	delete[] buffer;

	//write max directivity attribute
	buffer = new double[m_freq.size()];
	for (size_t fn=0;fn<m_freq.size();++fn)
		buffer[fn] = GetMaxDirectivity(fn);
	hdf_file.WriteAttribute("/nf2ff", "Dmax",buffer,m_freq.size());
	delete[] buffer;

	if (m_permittivity.size()>0)
	{
		buffer = new double[m_permittivity.size()];
		for (size_t n=0;n<m_permittivity.size();++n)
			buffer[n] = m_permittivity.at(n);
		hdf_file.WriteAttribute("/nf2ff", "Eps_r",buffer,m_permittivity.size());
		delete[] buffer;
	}

	if (m_permeability.size()>0)
	{
		buffer = new double[m_permeability.size()];
		for (size_t n=0;n<m_permeability.size();++n)
			buffer[n] = m_permeability.at(n);
		hdf_file.WriteAttribute("/nf2ff", "Mue_r",buffer,m_permeability.size());
		delete[] buffer;
	}

	hdf_file.WriteAttribute("/nf2ff", "Center", m_center);

	// last, a result without it is not complete
	hdf_file.WriteAttribute("/nf2ff", "SettingsID", vector<string>{SettingsID()});

	return true;
}
