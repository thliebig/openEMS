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

#ifndef OPENEMS_H
#define OPENEMS_H

#include <sstream>
#if defined(_WIN32) && !defined(__GNUC__)
#include <Winsock2.h> // for struct timeval
#else
#include <sys/time.h>
#endif
#include <ctime>
#include <vector>
#include <climits>
#include <atomic>

#include "openems_global.h"

#define OPENEMS_STAT_FILE "openEMS_stats.txt"
#define OPENEMS_RUN_STAT_FILE "openEMS_run_stats.txt"

class Operator;
class Engine;
class Engine_Interface_FDTD;
class ProcessingArray;
class TiXmlElement;
class TiXmlNode;
class ContinuousStructure;
class Engine_Interface_FDTD;
class Excitation;
class Engine_Ext_SteadyState;
class ControlRecord;

double CalcDiffTime(timeval t1, timeval t2);
std::string FormatTime(int sec);

class OPENEMS_EXPORT openEMS
{
public:
	openEMS();
	virtual ~openEMS();

	virtual void showUsage();

	bool ParseFDTDSetup(std::string file);
	virtual bool Parse_XML_FDTDSetup(TiXmlElement* openEMSxml);
	virtual int SetupFDTD();
	virtual void RunFDTD();

	void Reset();
	//! Free the operator, the engine and the processings of a simulation, the setup is kept (called at the end of RunFDTD())
	void FreeSimulation();

	//! The run counts the timesteps as int: more than INT_MAX are INT_MAX, a run that long is unlimited anyway
	void SetNumberOfTimeSteps(unsigned int val) {NrTS = (val>(unsigned int)INT_MAX) ? (unsigned int)INT_MAX : val;}
	void SetEnableDumps(bool val) {Enable_Dumps=val;}
	void SetEndCriteria(double val) {endCrit=val;}
	void SetOverSampling(int val) {m_OverSampling=val;}
	void SetCellConstantMaterial(bool val) {m_CellConstantMaterial=val;}

	void SetCylinderCoords(bool val) {CylinderCoords=val;}
	void SetupCylinderMultiGrid(std::vector<double> val) {m_CC_MultiGrid=val;}
	void SetupCylinderMultiGrid(std::string val);

	void SetTimeStepMethod(int val) {m_TS_method=val;}
	void SetTimeStep(double val) {m_TS=val;}
	void SetTimeStepFactor(double val) {m_TS_fac=val;}
	void SetMaxTime(double val) {m_maxTime=val;}

	// used by Python binding when running as a shared library
	void SetLibraryArguments(std::vector<std::string> allOptions);

	void SetNumberOfThreads(int val);

	void DebugMaterial() {DebugMat=true;}
	void DebugOperator() {DebugOp=true;}
	void DebugBox() {m_debugBox=true;}
	void DebugPEC() {m_debugPEC=true;}
	void DebugCSX() {m_debugCSX=true;}

	void Set_BC_Type(int idx, int type);
	int Get_BC_Type(int idx);
	void Set_BC_PML(int idx, unsigned int size);
	int Get_PML_Size(int idx);
	void Set_Mur_PhaseVel(int idx, double val);

	//! Get information about external libs used by openEMS
	static std::string GetExtLibsInfo(std::string prefix="\t");

	//! Get welcome screen for openEMS
	static void WelcomeScreen();

	//! Set this to about FDTD iteration process
	void SetAbort(bool val) {m_Abort=val;}
	//! Check for abort conditions
	bool CheckAbortCond();

	//! Write the frequency domain field dumps with the sums so far at the next timestep the running simulation reaches, e.g. from another thread; they are written again at the end. The file "DUMP_FD" in the simulation directory asks for it as well, and is removed once they are written.
	void RequestFDDump() {m_FDDumpRequest=true;}
	//! A requested dump is not written yet
	bool FDDumpPending() const {return m_FDDumpRequest;}

	void SetGaussExcite(double f0, double fc, bool dcFree=false);
	void SetSinusExcite(double f0);
	void SetDiracExcite(double f_max);
	void SetStepExcite(double f_max);
	void SetCustomExcite(std::string str, double f0, double fmax);
	//! Excitation type (Excitation::ExciteTypes), -1 if none is set
	int GetExciteType() const;
	double GetExciteCenterFreq() const;
	double GetExciteCutOffFreq() const;
	double GetExciteMaxFreq() const;

	Excitation* InitExcitation();

	//! Set the geometry, taking ownership: \a csx is destroyed by this class,
	//! as is any structure set before. \sa GetCSX
	void SetCSX(ContinuousStructure* csx);
	//! Get the geometry, which stays owned by this class. \sa SetCSX
	ContinuousStructure* GetCSX() const;

	Engine_Interface_FDTD* NewEngineInterface(int multigridlevel = 0);

	void SetVerboseLevel(int level);

	bool Write2XML(TiXmlNode* rootNode);
	bool Write2XML(std::string file);
	bool ReadFromXML(std::string file);

protected:
	void collectCommandLineArguments();

	bool CylinderCoords;
	std::vector<double> m_CC_MultiGrid;

	ContinuousStructure* m_CSX;

	//! Number of Timesteps
	unsigned int NrTS;
	int m_TS_method;
	double m_TS;
	double m_TS_fac;
	double m_maxTime;

	// some command line flags
	bool Enable_Dumps;
	bool DebugMat;
	bool DebugOp;
	bool m_debugCSX;
	bool m_DumpStats;
	bool m_debugBox, m_debugPEC, m_no_simulation;
	bool m_exactEndCriteria;
	bool m_MemoryCheck;   //!< see CheckMemory(), off with --no-memory-check
	bool m_StdioControl;  //!< status records on stdout and commands from stdin, --stdio-control (tools/stdio_control.h)

	double endCrit;
	int m_OverSampling;
	bool m_CellConstantMaterial;
	Operator* FDTD_Op;
	Engine* FDTD_Eng;
	Engine_Ext_SteadyState* Eng_Ext_SSD; //!< non-owning observer; owned/deleted by the engine (m_Eng_exts)
	ProcessingArray* PA;

	Excitation* m_Exc;

	std::atomic<bool> m_Abort;   //!< also set from another thread, see SetAbort()
	std::atomic<bool> m_FDDumpRequest;
	bool m_FDDumpFile;   //!< whether to look for the file DUMP_FD (no more after it could not be removed)
	//! Write the frequency domain dumps if asked for, see RequestFDDump()
	void DumpFDOnRequest();

	//! The max. number of timesteps after the setup: a custom excitation is sampled up to it
	unsigned int m_SetupNrTS;
	//! Write a status record, with --stdio-control only
	void WriteRecord(const ControlRecord& rec) const;
	//! The max. number of timesteps and the end criteria (in dB, null for none) of a status record
	void AddRunLimits(ControlRecord& rec) const;
	//! A "probe" record for each time domain probe file, once the files are opened for the run
	void WriteProbeRecords() const;
	//! Apply the commands read from stdin (--stdio-control) at timestep  currTS; true if one asked for a status record
	bool ApplyControlCommands(unsigned int currTS);
	//! The steps of SetupFDTD(), which adds the status records around them
	int SetupSteps();
	//! The time loop and the post-processing of RunFDTD(), which adds the status records for an error
	void RunSteps();

	enum EngineType {EngineType_Basic, EngineType_SSE, EngineType_GPU, EngineType_GPU_Reference, EngineType_CPU};
	EngineType m_engine;
	unsigned int m_engine_numThreads;

	//! Setup an operator matching the requested engine
	virtual bool SetupOperator();
	//! Whether the free memory (AvailableMemory()) can hold what the engine needs at least for the mesh: false with an error message
	bool CheckMemory() const;

	//! Read boundary conditions from xml element and apply to FDTD operator
	bool SetupBoundaryConditions();
	int m_BC_type[6];
	unsigned int m_PML_size[6];
	double m_Mur_v_ph[6];

	//! Setup local absorbing boundary conditions
	void SetupAbsorbingSheets();

	//! Check whether or not the FDTD-Operator has to store material data.
	bool SetupMaterialStorages();

	//! Setup all processings.
	virtual bool SetupProcessing();

	//! Dump statistics to file
	virtual bool DumpStatistics(const std::string& filename, double time);

	//! Dump run statistivs to file
	virtual bool InitRunStatistics(const std::string& filename);
	virtual bool DumpRunStatistics(const std::string& filename, double time, unsigned int ts, double speed, double energy);
};

#endif // OPENEMS_H
