/*
*	Copyright (C) 2010-2015 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#include "tools/global.h"
#include "tools/useful.h"
#include "Common/operator_base.h"
#include <algorithm>
#include "processing.h"
#include <climits>

using namespace std;

Processing::Processing(Engine_Interface_Base* eng_if)
{
	m_Eng_Interface = NULL;
	SetEngineInterface(eng_if);

	Enabled = true;
	m_PS_pos = 0;
	SetPrecision(12);
	ProcessInterval=0;
	m_FD_SampleCount=0;
	m_FD_Interval=0;
	m_FD_OverSampling=1;
	m_weight=1;
	m_Flush = false;
	m_dualMesh = false;
	m_dualTime = false;
	m_SnapMethod = 0;
	m_Mesh_Type = CARTESIAN_MESH;

	startTS=0;
	stopTS =UINT_MAX;
	for (int n=0;n<3;++n)
	{
		start[n]=0;
		stop[n]=0;
	}
}

Processing::~Processing()
{
	SetEngineInterface(NULL);
	file.close();
}

void Processing::Reset()
{
	m_PS_pos=0;
}

void Processing::SetEngineInterface(Engine_Interface_Base* eng_if)
{
	delete m_Eng_Interface;
	m_Eng_Interface = eng_if;
	if (m_Eng_Interface)
		Op=m_Eng_Interface->GetOperator();
	else
		Op=NULL;
}

void Processing::SetName(string val, int number)
{
	stringstream ss;
	ss << val << "_" << number;
	SetName(ss.str());
}

bool Processing::CheckTimestep()
{
	unsigned int ts = m_Eng_Interface->GetNumberOfTimesteps();
	if (ts<startTS || ts>stopTS)
		return false;
	if (m_ProcessSteps.size()>m_PS_pos)
	{
		if (m_ProcessSteps.at(m_PS_pos)==ts)
		{
			++m_PS_pos;
			return true;
		}
	}
	if (ProcessInterval)
	{
		if (ts%ProcessInterval==0) return true;
	}

	if (m_FD_Interval)
	{
		if (ts%m_FD_Interval==0) return true;
	}
	return false;
}

int Processing::GetNextInterval() const
{
	if (Enabled==false) return -1;
	int next=INT_MAX;
	int ts = (int)m_Eng_Interface->GetNumberOfTimesteps();
	if (m_ProcessSteps.size()>m_PS_pos)
	{
		next = (int)m_ProcessSteps.at(m_PS_pos)-ts;
	}
	if (ProcessInterval!=0)
	{
		int next_Interval = (int)ProcessInterval - ts%ProcessInterval;
		if (next_Interval<next)
			next = next_Interval;
	}

	//check for FD sample interval
	if (m_FD_Interval!=0)
	{
		int next_Interval = (int)m_FD_Interval - ts%m_FD_Interval;
		if (next_Interval<next)
			next = next_Interval;
	}

	return next;
}

void Processing::AddStep(unsigned int step)
{
	if (m_ProcessSteps.size()==0)
		m_ProcessSteps.push_back(step);
	else if (find(m_ProcessSteps.begin(), m_ProcessSteps.end(),step)==m_ProcessSteps.end())
		m_ProcessSteps.push_back(step);
}

void Processing::AddSteps(vector<unsigned int> steps)
{
	for (size_t n=0; n<steps.size(); ++n)
	{
		AddStep(steps.at(n));
	}
}

void Processing::AddFrequency(double freq)
{
	unsigned int nyquistTS = CalcNyquistNum(freq,Op->GetTimestep());

	if (nyquistTS == 0)
	{
		cerr << "Processing::AddFrequency: Requested frequency " << freq << " is too high for the current timestep used... skipping..." << endl;
		return;
	}
	else if (nyquistTS<Op->GetNumberOfNyquistTimesteps())
	{
		cerr << "Processing::AddFrequency: Warning: Requested frequency " << freq << " is higher than maximum excited frequency..." << endl;
	}

	// The box at f also sees what is excited at fs-f, fs being the sampling rate: with
	// fs = f + 2*f_max this is at twice the highest excited frequency, where nothing is left
	const unsigned int excNyquistTS = Op->GetNumberOfNyquistTimesteps();
	unsigned int interval = 1/(freq*Op->GetTimestep() + 1.0/excNyquistTS);
	// more samples if the OverSampling of the box asks for them
	interval = std::max(1u, std::min(interval, std::min(excNyquistTS, nyquistTS)/m_FD_OverSampling));
	// on the grid of the time domain samples: no further stops of the engine
	if (interval>ProcessInterval)
		interval -= interval%ProcessInterval;
	m_FD_Interval = m_FD_Interval ? std::min(m_FD_Interval, interval) : interval;

	m_FD_Samples.push_back(freq);
}

void Processing::SetFDOverSampling(unsigned int factor)
{
	m_FD_OverSampling = std::max(1u, factor);
}

void Processing::AddFrequency(vector<double> *freqs)
{
	for (size_t n=0; n<freqs->size(); ++n)
	{
		AddFrequency(freqs->at(n));
	}
}

void Processing::DefineStartStopCoord(double* dstart, double* dstop)
{
	m_Dimension = Op->SnapBox2Mesh(dstart,dstop,start,stop,m_dualMesh,false,m_SnapMethod, m_start_inside, m_stop_inside);
	if (m_Dimension<0)
	{
		cerr << "Processing::DefineStartStopCoord: Warning in " << m_Name << " (" << GetProcessingName() << ") : Box is outside the field domain!! Disabling" << endl;
		Enabled = false;
		return;
	}
}

bool Processing::IsClosed(int ny) const
{
	unsigned int first, last;
	return Op->GetClosedMeshLines(ny, first, last) && (start[ny]==first) && (stop[ny]==last-1);
}

double Processing::GetSnappedCoord(int n, unsigned int pos, bool dualMesh) const
{
	unsigned int first, last;
	if (Op->GetClosedMeshLines(n, first, last) && (pos>=last))
		return Op->GetDiscLine(n, pos-last, dualMesh) + Op->GetDiscLine(n, last) - Op->GetDiscLine(n, first);
	return Op->GetDiscLine(n, pos, dualMesh);
}

void Processing::ShowSnappedCoords()
{
	cerr << m_Name << ": snapped ";
	if (m_dualMesh)
		cerr << "dual";
	else
		cerr << "primary";
	cerr << " coords: (" << GetSnappedCoord( 0, start[0], m_dualMesh ) << ","
		 << GetSnappedCoord( 1, start[1], m_dualMesh ) << "," << GetSnappedCoord( 2, start[2], m_dualMesh ) << ") -> ("
		 << GetSnappedCoord( 0, stop[0], m_dualMesh ) << ","<< GetSnappedCoord( 1, stop[1], m_dualMesh ) << ","
		 << GetSnappedCoord( 2, stop[2], m_dualMesh ) << ")";
	cerr << "   [" << start[0] << "," << start[1] << "," << start[2] << "] -> ["
		 << stop[0] << "," << stop[1] << "," << stop[2] << "]" << endl;
}

void Processing::SetProcessInterval(unsigned int interval)
{
	ProcessInterval=std::max((unsigned int)1,interval);
}

void Processing::SetProcessStartStopTime(double start, double stop)
{
	double dT = Op->GetTimestep();
	startTS = 0;
	stopTS  = UINT_MAX;
	if (start>0)
		startTS = floor(start/dT);
	if (stop>0)
		stopTS = ceil(stop/dT);
	if (stopTS<=startTS)
	{
		cerr << "Processing::SetProcessStartStopTimestep: Invalid start/stop values! Disabling!" << endl;
		startTS = 0;
		stopTS  = UINT_MAX;
	}
}

void Processing::OpenFile( string outfile )
{
	if (file.is_open())
		file.close();

	file.open( outfile.c_str() );
	if (!file.is_open())
		cerr << "Can't open file: " << outfile << endl;

	m_filename = outfile;
}

void Processing::PostProcess()
{
	FlushData();
}

void Processing::DumpBox2File( string vtkfilenameprefix, bool dualMesh ) const
{
	string vtkfilename = vtkfilenameprefix + m_filename + ".vtk";

	ofstream file( vtkfilename.c_str() );
	if (!file.is_open())
	{
		cerr << "Processing::DumpBoxes2File(): Can't open file: " << vtkfilename << endl;
		return;
	}

	// normalize coordinates
	double s1[3], s2[3];
	for (int i=0; i<3; i++)
	{
		s1[i] = min(GetSnappedCoord(i,start[i],dualMesh),GetSnappedCoord(i,stop[i],dualMesh));
		s2[i] = max(GetSnappedCoord(i,start[i],dualMesh),GetSnappedCoord(i,stop[i],dualMesh));
	}

	// fix degenerate box/plane -> line (paraview display problem)
	if (((s1[0] == s2[0]) && (s1[1] == s2[1])) || ((s1[0] == s2[0]) && (s1[2] == s2[2])) || ((s1[2] == s2[2]) && (s1[1] == s2[1])))
	{
		// line are not displayed correctly -> enlarge
		for (int i=0; i<3; i++)
		{
			double delta = min( Op->GetEdgeLength( i, start,dualMesh ), Op->GetEdgeLength( i, stop,dualMesh ) ) / Op->GetGridDelta() / 4.0;
			s1[i] -= delta;
			s2[i] += delta;
		}
	}

	// rescale coordinates
#ifndef OUTPUT_IN_DRAWINGUNITS
	double scaling = Op->GetGridDelta();
	for (int i=0; i<3; i++)
	{
		s1[i] *= scaling;
		s2[i] *= scaling;
	}
#endif

	file << "# vtk DataFile Version 2.0" << endl;
	file << "" << endl;
	file << "ASCII" << endl;
	file << "DATASET POLYDATA" << endl;

	file << "POINTS 8 float" << endl;
	file << s1[0] << " " << s1[1] << " " << s1[2] << endl;
	file << s2[0] << " " << s1[1] << " " << s1[2] << endl;
	file << s2[0] << " " << s2[1] << " " << s1[2] << endl;
	file << s1[0] << " " << s2[1] << " " << s1[2] << endl;
	file << s1[0] << " " << s1[1] << " " << s2[2] << endl;
	file << s2[0] << " " << s1[1] << " " << s2[2] << endl;
	file << s2[0] << " " << s2[1] << " " << s2[2] << endl;
	file << s1[0] << " " << s2[1] << " " << s2[2] << endl;

	file << "POLYGONS 6 30" << endl;
	file << "4 0 1 2 3" << endl;
	file << "4 4 5 6 7" << endl;
	file << "4 7 6 2 3" << endl;
	file << "4 4 5 1 0" << endl;
	file << "4 0 4 7 3" << endl;
	file << "4 5 6 2 1" << endl;

	file.close();
}

void ProcessingArray::AddProcessing(Processing* proc)
{
	ProcessArray.push_back(proc);
}

void ProcessingArray::InitAll()
{
	for (size_t i=0; i<ProcessArray.size(); ++i)
	{
		ProcessArray.at(i)->InitProcess();
	}
}

void ProcessingArray::FlushNext()
{
	for (size_t i=0; i<ProcessArray.size(); ++i)
	{
		ProcessArray.at(i)->FlushNext();
	}
}

void ProcessingArray::Reset()
{
	for (size_t i=0; i<ProcessArray.size(); ++i)
	{
		ProcessArray.at(i)->Reset();
	}
}

void ProcessingArray::DeleteAll()
{
	for (size_t i=0; i<ProcessArray.size(); ++i)
	{
		delete ProcessArray.at(i);
	}
	ProcessArray.clear();
}

void ProcessingArray::PreProcess()
{
	for (size_t i=0; i<ProcessArray.size(); ++i) ProcessArray.at(i)->PreProcess();
}

int ProcessingArray::Process()
{
	int nextProcess=maxInterval;
	//this could be done nicely in parallel??
	for (size_t i=0; i<ProcessArray.size(); ++i)
	{
		int step = ProcessArray.at(i)->Process();
		if ((step>0) && (step<nextProcess))
			nextProcess=step;
	}
	return nextProcess;
}

void ProcessingArray::PostProcess()
{
	// background processing first, it may use the same libraries (e.g. HDF5) as the post-processing
	for (size_t i=0; i<ProcessArray.size(); ++i) ProcessArray.at(i)->FinishAsync();
	for (size_t i=0; i<ProcessArray.size(); ++i) ProcessArray.at(i)->PostProcess();
}

void ProcessingArray::DumpFDNow()
{
	// as PostProcess(): the background writer is the only user of HDF5 during the run
	for (size_t i=0; i<ProcessArray.size(); ++i) ProcessArray.at(i)->FinishAsync();
	for (size_t i=0; i<ProcessArray.size(); ++i) ProcessArray.at(i)->DumpFDNow();
}

void ProcessingArray::DumpBoxes2File( string vtkfilenameprefix ) const
{
	for (size_t i=0; i<ProcessArray.size(); ++i)
		ProcessArray.at(i)->DumpBox2File( vtkfilenameprefix );
}
