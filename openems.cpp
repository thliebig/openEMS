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

#include "openems.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <locale>
#include "tools/signal.h"
#include "tools/useful.h"
#include "tools/denormal.h"
#include "tools/stdio_control.h"
#include "FDTD/operator_cylinder.h"
#include "FDTD/operator_cylindermultigrid.h"
#include "FDTD/engine_sse.h"
#include "FDTD/extensions/operator_ext_excitation.h"
#include "FDTD/extensions/operator_ext_tfsf.h"
#include "FDTD/extensions/operator_ext_mur_abc.h"
#include "FDTD/extensions/operator_ext_upml.h"
#include "FDTD/extensions/operator_ext_lorentzmaterial.h"
#include "FDTD/extensions/operator_ext_debyematerial.h"
#include "FDTD/extensions/operator_ext_lumpedRLC.h"
#include "FDTD/extensions/operator_ext_conductingsheet.h"
#include "FDTD/extensions/operator_ext_steadystate.h"
#include "FDTD/extensions/operator_ext_absorbing_bc.h"
#include "FDTD/extensions/engine_ext_steadystate.h"
#include "FDTD/engine_interface_fdtd.h"
#include "FDTD/engine_interface_sse_fdtd.h"
#include "FDTD/engine_interface_gpu_fdtd.h"
#include "FDTD/engine_gpu.h"
#include "FDTD/gpu_backend.h"
#include "Common/processvoltage.h"
#include "Common/processcurrent.h"
#include "Common/processfieldprobe.h"
#include "Common/processmodematch.h"
#include "Common/processfields_td.h"
#include "Common/processfields_fd.h"
#include "Common/processfields_sar.h"
#include <hdf5.h>            // only for H5get_libversion()
#include <boost/version.hpp> // only for BOOST_LIB_VERSION
#include <zlib.h>

//external libs
#include "tinyxml.h"
#include "ContinuousStructure.h"
#include "CSPropProbeBox.h"
#include "CSPrimBox.h"
#include "CSPropDumpBox.h"

using namespace std;
namespace po = boost::program_options;

// restores the original SIGINT handler when leaving a function, also by an exception
struct RestoreSIGINT
{
	~RestoreSIGINT() {Signal::SetupHandlerForSIGINT(SIGNAL_ORIGINAL);}
};

double CalcDiffTime(timeval t1, timeval t2)
{
	double s_diff = t1.tv_sec - t2.tv_sec;
	s_diff += (t1.tv_usec-t2.tv_usec)*1e-6;
	return s_diff;
}

openEMS::openEMS()
{
	setlocale(LC_NUMERIC, "C");
	FDTD_Op=NULL;
	FDTD_Eng=NULL;
	Eng_Ext_SSD=NULL;
	m_CSX=NULL;
	PA=NULL;
	Enable_Dumps = true;
	DebugMat = false;
	DebugOp = false;
	m_debugCSX = false;
	m_debugBox = m_debugPEC = m_no_simulation = false;
	m_DumpStats = false;
	m_exactEndCriteria = false;
	m_StdioControl = false;
	m_SetupNrTS = 0;

	m_engine = EngineType_SSE; //default engine type
	m_engine_numThreads = 0;

	m_Abort = false;
	m_FDDumpRequest = false;
	m_FDDumpFile = true;
	m_Exc = 0;

	Reset();

	collectCommandLineArguments();
}

openEMS::~openEMS()
{
	Reset();
}

void openEMS::FreeSimulation()
{
	if (PA) PA->DeleteAll();
	delete PA;
	PA=0;
	delete FDTD_Eng;
	FDTD_Eng=0;
	delete FDTD_Op;
	FDTD_Op=0;
	Eng_Ext_SSD=0; // non-owning observer; deleted by the engine (m_Eng_exts) in 'delete FDTD_Eng' above
}

void openEMS::Reset()
{
	FreeSimulation();
	delete m_CSX;
	m_CSX=0;
	delete m_Exc;
	m_Exc=0;

	CylinderCoords = false;
	m_CC_MultiGrid.clear();
	m_CellConstantMaterial=false;
	endCrit = 1e-6;
	m_OverSampling = 4;

	m_TS_method=3;
	m_TS=0;
	m_TS_fac=1.0;
	m_maxTime=0.0;

	for (int n=0;n<6;++n)
	{
		m_BC_type[n]  = 0;
		m_PML_size[n] = 8;
		m_Mur_v_ph[n] = 0;
	}
}

void openEMS::collectCommandLineArguments()
{
	po::options_description optdesc("Options");
	optdesc.add_options()
		(
			"help,h",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					if (!val) return;
					showUsage();
					std::exit(0);
				}
			),
			"Show this help message and exit"
		)
		(
			"disable-dumps",
			po::bool_switch()->notifier(
				[&](bool val) {
					if (!val) return;
					cout << "openEMS - force-disabling all field dumps" << endl;
					SetEnableDumps(!val);
				}
			),
			"Disable all field dumps for faster simulation"
		)
		(
			"debug-material",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					if (!val) return;
					cout << "openEMS - dumping material to 'material_dump.vtk'" << endl;
					DebugMaterial();
				}
			),
			"Dump material distribution to a vtk file for debugging"
		)
		(
			"debug-PEC",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					if (!val) return;
					cout << "openEMS - dumping PEC info to 'PEC_dump.vtk'" << endl;
					DebugPEC();
				}
			),
			"Dump metal distribution to a vtk file for debugging"
		)
		(
			"debug-operator",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					if (!val) return;
					cout << "openEMS - dumping operator to 'operator_dump.vtk'" << endl;
					DebugOperator();
				}
			),
			"Dump operator to vtk file for debugging (the CPU and GPU engines: also their cell model, 'cellmodel_dump.h5')"
		)
		(
			"debug-boxes",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					if (!val) return;
					cout << "openEMS - dumping boxes to 'box_dump*.vtk'" << endl;
					DebugBox();
				}
			),
			"Dump e.g. probe boxes to vtk file for debugging"
		)
		(
			"debug-CSX",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					if (!val) return;
					cout << "openEMS - dumping CSX geometry to 'debugCSX.xml'" << endl;
					DebugCSX();
				}
			),
			"Write CSX geometry file to debugCSX.xml"
		)
		(
			"engine",
			po::value<std::string>()->default_value("fastest")->notifier(
				[&](std::string val)
				{
					if (val == "fastest")
					{
						// default, don't show console output
						m_engine = EngineType_SSE;
					}
					else if (val == "basic")
					{
						cout << "openEMS - enabled basic engine" << endl;
						m_engine = EngineType_Basic;
					}
					else if ((val == "sse") || (val == "sse-compressed") || (val == "multithreaded"))
					{
						// one engine with three names, see the help text
						cout << "openEMS - enabled the multithreaded SSE engine" << endl;
						m_engine = EngineType_SSE;
					}
					else if (val == "gpu")
					{
						cout << "openEMS - enabled GPU engine" << endl;
						m_engine = EngineType_GPU;
					}
					else if (val == "gpu-reference")
					{
						cout << "openEMS - enabled GPU engine with the reference backend" << endl;
						m_engine = EngineType_GPU_Reference;
					}
					else if (val == "cpu")
					{
						cout << "openEMS - enabled the CPU engine (experimental)" << endl;
						m_engine = EngineType_CPU;
					}
					else
					{
						po::invalid_option_value e(val);
						e.set_option_name("--engine");
						throw e;
					}
				}
			),
		    "Choose engine type \n\n"
			"  fastest: \tfastest available engine (default)\n"
			"  basic: \tbasic FDTD engine, multithreaded\n"
			"  multithreaded: \tengine using compressed "
			"operator + SSE vector extensions + multithreading\n"
			"  sse, sse-compressed: \tother names of multithreaded\n"
			"  gpu: \tGPU engine on the best available backend\n"
			"  gpu-reference: \tGPU engine with the reference backend on the CPU\n"
			"  cpu: \tCPU engine on cell runs, experimental\n"
		)
		(
			"gpu-device",
			po::value<int>()->default_value(-1)->notifier(
				[&](int val)
				{
					g_settings.SetGPUDevice(val);
				}
			),
			"GPU device of --engine=gpu, a number of the device list "
			"printed at --verbose=1 (default: the best device)"
		)
		(
			"numThreads",
			po::value<int>()->default_value(0)->notifier(
				[&](int val)
				{
					this->SetNumberOfThreads(val);
					if (val > 0)
						cout << "openEMS - fixed number of threads: "
							 << m_engine_numThreads << endl;
				}
			),
			"Force use n threads for multithreaded engine "
			"(needs: --engine=multithreaded)"
		)
		(
			"no-simulation",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					if (!val) return;
					cout << "openEMS - disabling simulation => preprocessing only" << endl;
					m_no_simulation = true;
				}
			),
			"only run preprocessing; do not simulate"
		)
		(
			"no-memory-check",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					g_settings.SetMemoryCheck(!val);
				}
			),
			"set up the simulation also if the free memory cannot hold what the engine needs at least for the mesh, and run it on a GPU also if its free memory cannot hold the fields and the cell model"
		)
		(
			"dump-statistics",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					if (!val) return;
					cout << "openEMS - dump simulation statistics to '"
						 << OPENEMS_RUN_STAT_FILE << "' and '"
						 << OPENEMS_STAT_FILE << "'" << endl;
					m_DumpStats = true;
				}
			),
			"dump simulation statistics to '" OPENEMS_RUN_STAT_FILE
			"' and '" OPENEMS_STAT_FILE "'"
		)
		(
			"exact-endcriteria",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					if (!val) return;
					cout << "openEMS - evaluating the end criteria on a fixed timestep schedule "
						 << "for a machine-independent stopping point (reduces speed)" << endl;
					m_exactEndCriteria = true;
				}
			),
			"evaluate the energy end criteria every Nyquist timesteps for the whole "
			"run, not only during its first minute and then every few seconds of "
			"wall-clock time, so the run stops at the same timestep regardless of "
			"machine speed/load; costs performance, useful mainly for engine/code "
			"verification"
		)
		(
			"stdio-control",
			po::bool_switch()->notifier(
				[&](bool val)
				{
					m_StdioControl = val;
					if (val)
						StdioControl::Enable();
				}
			),
			(std::string("status records on stdout (lines starting with '@openEMS ') and "
			"commands from stdin (") + StdioControl::COMMANDS + "), for a program that "
			"runs openEMS and shows its progress, e.g. openems-run; the end of stdin "
			"stops the simulation").c_str()
		);

	// register our supported options to g_settings
	// see commands in tools/global.h
	g_settings.clearOptionDesc();
	g_settings.appendOptionDesc(optdesc);
	g_settings.appendOptionDesc(g_settings.optionDesc());
}

void openEMS::showUsage()
{
	cout << " Usage: openEMS <FDTD_XML_FILE> [<options>...]" << endl;

	cout << " ";
	g_settings.showOptionUsage(cout);
}

// used by Python binding when running as a shared library
void openEMS::SetLibraryArguments(std::vector<std::string> allOptions)
{
	collectCommandLineArguments();
	g_settings.parseLibraryArguments(allOptions);
}

void openEMS::SetNumberOfThreads(int val)
{
	SetThreadLimit(0);   // clamp to the machine, not to the limit of a previous run
	if ((val<0) || (val>(int)AvailableThreads()))
		val = AvailableThreads();
	m_engine_numThreads = val;
}

string openEMS::GetExtLibsInfo(string prefix)
{
	stringstream str;

	str << prefix << "Used external libraries:" << endl;
	str << prefix << "\t" << ContinuousStructure::GetInfoLine(true) << endl;

	// libhdf5
	unsigned int major, minor, release;
	if (H5get_libversion( &major, &minor, &release ) >= 0)
	{
		str << prefix << "\t" << "hdf5   -- Version: " << major << '.' << minor << '.' << release << endl;
		str << prefix << "\t" << "          compiled against: " H5_VERS_INFO << endl;
	}

	// tinyxml
	str << prefix << "\t" << "tinyxml -- compiled against: " << TIXML_MAJOR_VERSION << '.' << TIXML_MINOR_VERSION << '.' << TIXML_PATCH_VERSION << endl;

	// fparser
	str << prefix << "\t" << "fparser" << endl;

	// boost
	str << prefix << "\t" << "boost  -- compiled against: " << BOOST_LIB_VERSION << endl;

	// zlib
	str << prefix << "\t" << "zlib   -- Version: " << zlibVersion() << endl;
	str << prefix << "\t" << "          compiled against: " << ZLIB_VERSION << endl;

	return str.str();
}

void openEMS::WelcomeScreen()
{
#if defined(_LP64) || defined(_WIN64)
	string bits = "64bit";
#else
	string bits = "32bit";
#endif

	cout << " ---------------------------------------------------------------------- " << endl;
	cout << " | openEMS " << bits << " -- version " << GIT_VERSION << endl;
	cout << " | (C) 2010-2026 Thorsten Liebig <thorsten.liebig@gmx.de>  GPL license"   << endl;
	cout << " ---------------------------------------------------------------------- " << endl;
	cout << openEMS::GetExtLibsInfo("\t") << endl;
}

bool openEMS::CheckMemory() const
{
	// what the engine cannot do without, per node: the E and H fields (24 bytes); the basic engine keeps
	// its coefficients dense (48 bytes) for the run, the SSE engine builds into them next to the index of
	// the material table (4 bytes) before it compresses them
	double perNode = 24;
	if (m_engine==EngineType_Basic)
		perNode = 72;
	else if (m_engine==EngineType_SSE)
		perNode = 52;
	const double nodes = FDTD_Op->GetNumberCells();
	const double need = perNode*nodes;
	const size_t avail = AvailableMemory();
	if (avail==0)
		return true;   // the system does not say
	const double GiB = 1024.0*1024.0*1024.0;
	// formatted on their own stream: setprecision on cout or cerr would stay set for everything printed after
	std::ostringstream msg;
	msg << std::fixed << std::setprecision(1);
	if (g_settings.GetVerboseLevel()>0)
	{
		msg << "Memory: " << avail/GiB << " GiB available, the engine needs at least " << need/GiB << " GiB";
		cout << msg.str() << endl;
		msg.str("");
	}
	if (need<=avail)
		return true;
	msg << "openEMS::SetupFDTD: Error, the mesh of " << nodes/1e6 << " MCells needs at least " << need/GiB
	    << " GiB of memory with this engine, " << avail/GiB << " GiB are available. Check the mesh,"
	    << " or set up anyway with --no-memory-check.";
	cerr << msg.str() << endl;
	return false;
}

bool openEMS::SetupBoundaryConditions()
{
	FDTD_Op->SetBoundaryCondition(m_BC_type); //operator only knows about PEC and PMC, everything else is defined by extensions (see below)

	/**************************** create all operator/engine extensions here !!!! **********************************/
	for (int n=0; n<6; ++n)
	{
		FDTD_Op->SetBCSize(n, 0);
		if (m_BC_type[n]==2) //Mur-ABC
		{
			FDTD_Op->SetBCSize(n, 1);
			Operator_Ext_Mur_ABC* op_ext_mur = new Operator_Ext_Mur_ABC(FDTD_Op);
			op_ext_mur->SetDirection(n/2,n%2);
			if (m_Mur_v_ph[n]>0)
				op_ext_mur->SetPhaseVelocity(m_Mur_v_ph[n]);
			FDTD_Op->AddExtension(op_ext_mur);
		}
		if (m_BC_type[n]==3)
			FDTD_Op->SetBCSize(n, m_PML_size[n]);
	}


	//create the upml
	Operator_Ext_UPML::Create_UPML(FDTD_Op, m_BC_type, m_PML_size, string());

	return true;
}

void openEMS::SetupAbsorbingSheets()
{
	vector<CSProperties*>	cs_props;
	cs_props = m_CSX->GetPropertyByType(CSProperties::ABSORBING_BC);

	for(size_t n = 0 ; n < cs_props.size() ; ++n)
	{
		CSPropAbsorbingBC * cABCprops = dynamic_cast<CSPropAbsorbingBC*>(cs_props.at(n));

		// Now start iterating through primitives
		vector<CSPrimitives*> cs_abc_prims = cABCprops->GetAllPrimitives();
		for (size_t sheetIdx = 0 ; sheetIdx < cs_abc_prims.size() ; ++sheetIdx)
		{

			// Attempt to initialize operator extension
			Operator_Ext_Absorbing_BC* op_ext_abc = new Operator_Ext_Absorbing_BC(FDTD_Op);

			CSPrimitives* cPrimitive = cs_abc_prims.at(sheetIdx);

			// Initialize all necessary parameters so the extension operator can be
			// built later on.
			if (op_ext_abc->SetInitParams(cPrimitive,cABCprops))
				// Finally, add the extension
				FDTD_Op->AddExtension(op_ext_abc);
			else
			{
				cerr << "openEMS::SetupAbsorbingSheets(): Warning: Absorbing sheet #" << sheetIdx << " setup failed.";
				delete op_ext_abc;
			}

		}

	}

}

//! The engine interface for the field storage of the engine of \a op; what depends on the mesh, the interfaces ask the operator
static Engine_Interface_FDTD* NewEngineInterface(Operator* op)
{
	// without an engine the basic interface throws
	switch (op->GetEngine() ? op->GetEngine()->GetType() : Engine::UNKNOWN)
	{
	case Engine::GPU:
		return new Engine_Interface_GPU_FDTD(op);
	case Engine::SSE:
		return new Engine_Interface_SSE_FDTD(op);
	default:
		return new Engine_Interface_FDTD(op);
	}
}

Engine_Interface_FDTD* openEMS::NewEngineInterface(int multigridlevel)
{
	Operator_CylinderMultiGrid* op_cyl_mg = dynamic_cast<Operator_CylinderMultiGrid*>(FDTD_Op);
	while (op_cyl_mg && multigridlevel>0)
	{
		int mgl = op_cyl_mg->GetMultiGridLevel();
		if (mgl==multigridlevel)
		{
			if (g_settings.GetVerboseLevel()>0)
				cout << __func__ << ": Operator with requested multi-grid level found." << endl;
			return ::NewEngineInterface(op_cyl_mg);
		}
		Operator_Cylinder* op_cyl_inner = op_cyl_mg->GetInnerOperator();
		op_cyl_mg = dynamic_cast<Operator_CylinderMultiGrid*>(op_cyl_inner);
		if (op_cyl_mg==NULL) //inner most operator reached
		{
			if (g_settings.GetVerboseLevel()>0)
				cout << __func__ << ": Operator with highest multi-grid level chosen." << endl;
			return ::NewEngineInterface(op_cyl_inner);
		}
		// try next level
	}
	return ::NewEngineInterface(FDTD_Op);
}

void openEMS::SetVerboseLevel(int level)
{
    g_settings.SetVerboseLevel(level);
}

bool openEMS::SetupProcessing()
{
	//*************** setup processing ************//
	if (g_settings.GetVerboseLevel()>0)
		cout << "Setting up processing..." << endl;

	unsigned int Nyquist = FDTD_Op->GetExcitationSignal()->GetNyquistNum();
	PA = new ProcessingArray(Nyquist);

	double start[3];
	double stop[3];
	bool l_MultiBox = false;
	vector<CSProperties*> Probes = m_CSX->GetPropertyByType(CSProperties::PROBEBOX);
	for (size_t i=0; i<Probes.size(); ++i)
	{
		CSPropProbeBox* pb = Probes.at(i)->ToProbeBox();
		if (!pb)
			continue;
		//check whether one or more probe boxes are defined
		l_MultiBox =  (pb->GetQtyPrimitives()>1);

		for (size_t nb=0; nb<pb->GetQtyPrimitives(); ++nb)
		{
			CSPrimitives* prim = pb->GetPrimitive(nb);
			if (prim!=NULL)
			{
				double bnd[6] = {0,0,0,0,0,0};
				prim->GetBoundBox(bnd,true);
				start[0]= bnd[0];
				start[1]=bnd[2];
				start[2]=bnd[4];
				stop[0] = bnd[1];
				stop[1] =bnd[3];
				stop[2] =bnd[5];

				ProcessIntegral* proc = NULL;
				if (pb->GetProbeType()==0)
				{
					CSPrimBox* box = prim->ToBox();
					if (!(box) || box->GetDimension()!=1)
					{
						cerr << "openEMS::SetupProcessing: Error: Probe primitive type or dimension not suitable ... skipping probe " << pb->GetName() << endl;
						continue;
					}
					// use the direction and coordinates of the box
					for (int n=0;n<3;++n)
					{
						start[n] = box->GetCoord(2*n);
						stop[n]  = box->GetCoord(2*n+1);
					}
					ProcessVoltage* procVolt = new ProcessVoltage(NewEngineInterface());
					proc=procVolt;
				}
				else if (pb->GetProbeType()==1)
				{
					ProcessCurrent* procCurr = new ProcessCurrent(NewEngineInterface());
					proc=procCurr;
				}
				else if (pb->GetProbeType()==2)
					proc = new ProcessFieldProbe(NewEngineInterface(),0);
				else if (pb->GetProbeType()==3)
					proc = new ProcessFieldProbe(NewEngineInterface(),1);
				else if ((pb->GetProbeType()==10) || (pb->GetProbeType()==11))
				{
					ProcessModeMatch* pmm = new ProcessModeMatch(NewEngineInterface());
					pmm->SetFieldType(pb->GetProbeType()-10);

					if (!pb->GetModeFile().empty())
						pmm->SetWeightFile(pb->GetModeFile());
					else
					{
						pmm->SetWeightFunction(0, pb->GetModeFunction(0));
						pmm->SetWeightFunction(1, pb->GetModeFunction(1));
						pmm->SetWeightFunction(2, pb->GetModeFunction(2));
					}
					pmm->SetWeightOrigin(pb->GetModeOrigin(0), pb->GetModeOrigin(1), pb->GetModeOrigin(2));
					proc = pmm;
				}
				else
				{
					cerr << "openEMS::SetupFDTD: Warning: Probe type " << pb->GetProbeType() << " of property '" << pb->GetName() << "' is unknown..." << endl;
					continue;
				}
				if (CylinderCoords)
					proc->SetMeshType(Processing::CYLINDRICAL_MESH);
				if ((pb->GetProbeType()==1) || (pb->GetProbeType()==3))
				{
					proc->SetDualTime(true);
					proc->SetDualMesh(true);
				}
				if (pb->GetProbeType()==11)
					proc->SetDualTime(true);
				// an explicit per-box override applies to both TD and FD; absent that, TD keeps the
				// global OverSampling default while FD defaults to 1 (plain Nyquist rate) so existing
				// simulations keep their FD/SAR results and performance unless they opt in
				unsigned int probeOverSampling = (pb->GetOverSampling()>=0) ? (unsigned int)pb->GetOverSampling() : m_OverSampling;
				unsigned int probeFDOverSampling = (pb->GetOverSampling()>=0) ? (unsigned int)pb->GetOverSampling() : 1;
				proc->SetProcessInterval(Nyquist/probeOverSampling);
				if (pb->GetStartTime()>0 || pb->GetStopTime()>0)
					proc->SetProcessStartStopTime(pb->GetStartTime(), pb->GetStopTime());
				proc->SetFDOverSampling(probeFDOverSampling);
				proc->AddFrequency(pb->GetFDSamples());
				proc->GetNormalDir(pb->GetNormalDir());
				if (l_MultiBox==false)
					proc->SetName(pb->GetName());
				else
					proc->SetName(pb->GetName(),nb);
				proc->DefineStartStopCoord(start,stop);
				if (g_settings.showProbeDiscretization())
					proc->ShowSnappedCoords();
				proc->SetWeight(pb->GetWeighting());
				if (g_settings.GetVerboseLevel()>1)
				{
					cout << "openEMS::SetupProcessing: probe '" << proc->GetName() << "': time-domain sampling every "
						 << proc->GetProcessInterval() << " timestep(s) (Nyquist/" << Nyquist/proc->GetProcessInterval() << ")";
					if ((pb->CountFDSamples()>0) && (proc->GetFDInterval()!=proc->GetProcessInterval()))
						cout << ", frequency-domain accumulation every " << proc->GetFDInterval() << " timestep(s) (Nyquist/"
							 << Nyquist/proc->GetFDInterval() << ")";
					cout << endl;
				}
				PA->AddProcessing(proc);
				prim->SetPrimitiveUsed(true);
			}
		}
	}

	vector<CSProperties*> DumpProps = m_CSX->GetPropertyByType(CSProperties::DUMPBOX);
	for (size_t i=0; i<DumpProps.size(); ++i)
	{
		ProcessFields* ProcField=NULL;

		//check whether one or more probe boxes are defined
		l_MultiBox =  (DumpProps.at(i)->GetQtyPrimitives()>1);

		for (size_t nb=0; nb<DumpProps.at(i)->GetQtyPrimitives(); ++nb)
		{

			CSPrimitives* prim = DumpProps.at(i)->GetPrimitive(nb);
			if (prim!=NULL)
			{
				double bnd[6] = {0,0,0,0,0,0};
				prim->GetBoundBox(bnd,true);
				start[0]= bnd[0];
				start[1]=bnd[2];
				start[2]=bnd[4];
				stop[0] = bnd[1];
				stop[1] =bnd[3];
				stop[2] =bnd[5];
				CSPropDumpBox* db = DumpProps.at(i)->ToDumpBox();
				if (db)
				{
					if ((db->GetDumpType()>=0) && (db->GetDumpType()<=5))
						ProcField = new ProcessFieldsTD(NewEngineInterface(db->GetMultiGridLevel()));
					else if ((db->GetDumpType()>=10) && (db->GetDumpType()<=15))
						ProcField = new ProcessFieldsFD(NewEngineInterface(db->GetMultiGridLevel()));
					else if ( ((db->GetDumpType()>=20) && (db->GetDumpType()<=22)) || (db->GetDumpType()==29) )
					{
						ProcessFieldsSAR* procSAR = new ProcessFieldsSAR(NewEngineInterface(db->GetMultiGridLevel()));
						ProcField = procSAR;
						string method = db->GetAttributeValue("SAR_Method");
						if (!method.empty())
							procSAR->SetSARAveragingMethod(method);
						// use (center)-cell based conductivity only
						procSAR->SetUseCellConductivity(true);
					}
					else
						cerr << "openEMS::SetupFDTD: unknown dump box type... skipping!" << endl;
					if (ProcField)
					{
						ProcField->SetEnable(Enable_Dumps);
						// an explicit per-box override applies to both TD and FD; absent that, TD keeps the
						// global OverSampling default while FD defaults to 1 (plain Nyquist rate) so existing
						// simulations keep their FD/SAR results and performance unless they opt in
						unsigned int dumpOverSampling = (db->GetOverSampling()>=0) ? (unsigned int)db->GetOverSampling() : m_OverSampling;
						unsigned int dumpFDOverSampling = (db->GetOverSampling()>=0) ? (unsigned int)db->GetOverSampling() : 1;
						ProcField->SetProcessInterval(Nyquist/dumpOverSampling);
						if (db->GetStopTime()>0 || db->GetStartTime()>0)
							ProcField->SetProcessStartStopTime(db->GetStartTime(), db->GetStopTime());
						if ((db->GetDumpType()==1) || (db->GetDumpType()==11) || (db->GetDumpType()==5) || (db->GetDumpType()==15))
						{
							ProcField->SetDualTime(true);
							//make dualMesh the default mesh for h- and b-field dumps, maybe overwritten by interpolation type (node-interpolation)
							ProcField->SetDualMesh(true);
						}
						if (db->GetDumpType()>=10)
						{
							ProcField->SetFDOverSampling(dumpFDOverSampling);
							ProcField->AddFrequency(db->GetFDSamples());
							ProcField->SetDumpType((ProcessFields::DumpType)(db->GetDumpType()-10));
						}
						else
							ProcField->SetDumpType((ProcessFields::DumpType)db->GetDumpType());

						if (db->GetDumpType()==20)
							ProcField->SetDumpType(ProcessFields::SAR_LOCAL_DUMP);
						if (db->GetDumpType()==21)
							ProcField->SetDumpType(ProcessFields::SAR_1G_DUMP);
						if (db->GetDumpType()==22)
							ProcField->SetDumpType(ProcessFields::SAR_10G_DUMP);
						if (db->GetDumpType()==29)
							ProcField->SetDumpType(ProcessFields::SAR_RAW_DATA);

						//SetupMaterialStorages() has previewed storage needs... refresh here to prevent cleanup!!!
						if ( ProcField->NeedPermittivity() && Enable_Dumps)
							FDTD_Op->SetMaterialStoreFlags(0,true);
						if ( ProcField->NeedConductivity() && Enable_Dumps)
							FDTD_Op->SetMaterialStoreFlags(1,true);
						if ( ProcField->NeedPermeability() && Enable_Dumps)
							FDTD_Op->SetMaterialStoreFlags(2,true);

						ProcField->SetDumpMode((Engine_Interface_Base::InterpolationType)db->GetDumpMode());
						ProcField->SetFileType((ProcessFields::FileType)db->GetFileType());
						if (CylinderCoords)
							ProcField->SetMeshType(Processing::CYLINDRICAL_MESH);
						if (db->GetSubSampling())
							for (int n=0; n<3; ++n)
								ProcField->SetSubSampling(db->GetSubSampling(n),n);
						if (db->GetOptResolution())
							for (int n=0; n<3; ++n)
								ProcField->SetOptResolution(db->GetOptResolution(n),n);

						if (l_MultiBox==false)
							ProcField->SetName(db->GetName());
						else
							ProcField->SetName(db->GetName(),nb);

						ProcField->SetFileName(ProcField->GetName());
						ProcField->DefineStartStopCoord(start,stop);
						if (g_settings.showProbeDiscretization())
							ProcField->ShowSnappedCoords();
						if (g_settings.GetVerboseLevel()>1)
						{
							cout << "openEMS::SetupProcessing: dump '" << ProcField->GetName() << "': ";
							// FD/SAR dumps only ever accumulate on the FD interval; ProcessInterval is not used for those
							if (db->CountFDSamples()>0)
								cout << "frequency-domain accumulation every " << ProcField->GetFDInterval() << " timestep(s) (Nyquist/"
									 << Nyquist/ProcField->GetFDInterval() << ")";
							else
								cout << "time-domain sampling every " << ProcField->GetProcessInterval() << " timestep(s) (Nyquist/"
									 << Nyquist/ProcField->GetProcessInterval() << ")";
							cout << endl;
						}
						PA->AddProcessing(ProcField);
						prim->SetPrimitiveUsed(true);
					}
				}
			}
		}
	}

	return true;
}

bool openEMS::SetupMaterialStorages()
{
	vector<CSProperties*> DumpProps = m_CSX->GetPropertyByType(CSProperties::DUMPBOX);
	for (size_t i=0; i<DumpProps.size(); ++i)
	{
		CSPropDumpBox* db = DumpProps.at(i)->ToDumpBox();
		if (!db)
			continue;
		if (db->GetQtyPrimitives()==0)
			continue;
		//check for current density dump types
		if ( ((db->GetDumpType()==2) || (db->GetDumpType()==12) || // current density storage
			  (db->GetDumpType()==20) || (db->GetDumpType()==21) || (db->GetDumpType()==22)) && // SAR dump types
			  Enable_Dumps )
			FDTD_Op->SetMaterialStoreFlags(1,true); //tell operator to store kappa material data
		if ( ((db->GetDumpType()==4) || (db->GetDumpType()==14)) && Enable_Dumps) // electric flux density storage
			FDTD_Op->SetMaterialStoreFlags(0,true); //tell operator to store epsR material data
		if ( ((db->GetDumpType()==5) || (db->GetDumpType()==15)) && Enable_Dumps) // magnetic flux density storage
			FDTD_Op->SetMaterialStoreFlags(2,true); //tell operator to store mueR material data
	}
	return true;
}

void openEMS::SetupCylinderMultiGrid(std::string val)
{
	m_CC_MultiGrid.clear();
	m_CC_MultiGrid = SplitString2Double(val,',');
}

bool openEMS::SetupOperator()
{
	// what defaults to AvailableThreads() (GPU operator build, field dumps, SAR, nf2ff) honours numThreads
	SetThreadLimit(m_engine_numThreads);

	// the command-line choice (openEMS::EngineType) as the engine type of the operator
	Engine::EngineType type = Engine::UNKNOWN;
	switch (m_engine)
	{
	case EngineType_Basic:
		type = Engine::BASIC;
		break;
	case EngineType_SSE:
		type = Engine::SSE;
		break;
	case EngineType_CPU:
		type = Engine::CPU;
		break;
	case EngineType_GPU:
	case EngineType_GPU_Reference:   // the GPU engine, the reference backend chosen below
		type = Engine::GPU;
		break;
	}

	// the GPU backend first: without a usable device the operator is not worth building
	const bool gpu = (type==Engine::GPU);
	GPU_Backend* gpu_backend = NULL;
	if (gpu)
	{
		try
		{
			gpu_backend = GPU_Backend::New(m_engine == EngineType_GPU_Reference ? "reference" : "auto");
		}
		catch (const std::exception& e)
		{
			cerr << "openEMS::SetupFDTD: Error: " << e.what() << endl;
			return false;
		}
		if (gpu_backend==NULL)
		{
			cerr << "openEMS::SetupFDTD: Error: no GPU backend with a usable device is available for --engine=gpu" << endl;
			return false;
		}
	}

	// one line for every mesh, ending in the engine type (bench.py looks for "(GPU)")
	const char* name = Engine::GetTypeName(type);
	if (CylinderCoords)
	{
		Operator_Cylinder* op_cyl = NULL;
		if (m_CC_MultiGrid.size()>0)
			op_cyl = Operator_CylinderMultiGrid::New(m_CC_MultiGrid, m_engine_numThreads);
		if (op_cyl)
			cout << "Create cylindrical multi-grid FDTD operator with " << m_CC_MultiGrid.size() << " sub-grid" << (m_CC_MultiGrid.size()==1 ? "" : "s") << " (" << name << ")" << endl;
		else
		{
			op_cyl = Operator_Cylinder::New(m_engine_numThreads);
			cout << "Create cylindrical FDTD operator (" << name << ")" << endl;
		}
		FDTD_Op = op_cyl;
	}
	else
	{
		cout << "Create FDTD operator (" << name << ")" << endl;
		FDTD_Op = Operator::New(m_engine_numThreads);
	}
	FDTD_Op->SetEngineType(type);
	if (gpu)
		FDTD_Op->SetGPUBackend(gpu_backend);
	return true;
}

void openEMS::Set_BC_Type(int idx, int type)
{
	if ((idx<0) || (idx>5))
		return;
	m_BC_type[idx] = type;
}

int openEMS::Get_BC_Type(int idx)
{
	if ((idx<0) || (idx>5))
		return -1;
	return m_BC_type[idx];
}

void openEMS::Set_BC_PML(int idx, unsigned int size)
{
	if ((idx<0) || (idx>5))
		return;
	m_BC_type[idx] = 3;
	m_PML_size[idx] = size;
}

int openEMS::Get_PML_Size(int idx)
{
	if ((idx<0) || (idx>5))
		return -1;
	if (m_BC_type[idx]!=3)
		return -1; // return -1 if BC was *not* a PML
	return m_PML_size[idx];
}

void openEMS::Set_Mur_PhaseVel(int idx, double val)
{
	if ((idx<0) || (idx>5))
	return;
	m_Mur_v_ph[idx] = val;
}

bool openEMS::ParseFDTDSetup(std::string file)
{
	// numbers have a decimal point, whatever the locale of the program
	setlocale(LC_NUMERIC, "C");
	Reset();
	WriteRecord(ControlRecord("phase").Add("phase", "read"));

	if (g_settings.GetVerboseLevel()>0)
		cout << "Read openEMS xml file: " << file << " ..." << endl;

	TiXmlDocument doc(file);
	if (!doc.LoadFile())
	{
		cerr << "openEMS: Error File-Loading failed!!! File: " << file << endl;
		return false;
	}

	if (g_settings.GetVerboseLevel()>0)
		cout << "Read openEMS Settings..." << endl;
	TiXmlElement* openEMSxml = doc.FirstChildElement("openEMS");
	if (openEMSxml==NULL)
	{
		cerr << "Can't read openEMS ... " << endl;
		return false;
	}
	TiXmlElement* FDTD_Opts = openEMSxml->FirstChildElement("FDTD");

	if (FDTD_Opts==NULL)
	{
		cerr << "Can't read openEMS FDTD Settings... " << endl;
		return false;
	}

	if (g_settings.GetVerboseLevel()>0)
		cout << "Read Geometry..." << endl;
	ContinuousStructure* csx = new ContinuousStructure();
	string EC(csx->ReadFromXML(openEMSxml));
	if (EC.empty()==false)
		cerr << EC << endl;
	this->SetCSX(csx);


	return this->Parse_XML_FDTDSetup(FDTD_Opts);
}

bool openEMS::Parse_XML_FDTDSetup(TiXmlElement* FDTD_Opts)
{
	double dhelp=0;
	FDTD_Opts->QueryDoubleAttribute("NumberOfTimesteps",&dhelp);
	if (dhelp<0)
		this->SetNumberOfTimeSteps(0);
	else
		this->SetNumberOfTimeSteps((unsigned int)(dhelp>INT_MAX ? INT_MAX : dhelp));

	int ihelp = 0;
	FDTD_Opts->QueryIntAttribute("CylinderCoords",&ihelp);
	if (ihelp==1)
	{
		this->SetCylinderCoords(true);
		const char* cchelp = FDTD_Opts->Attribute("MultiGrid");
		if (cchelp!=NULL)
			this->SetupCylinderMultiGrid(string(cchelp));
	}

	dhelp = 0;
	FDTD_Opts->QueryDoubleAttribute("MaxTime",&dhelp);
	if (dhelp>0)
		this->SetMaxTime(dhelp);

	// a missing one is the default, 0 is none (run all timesteps)
	dhelp = 1e-6;
	FDTD_Opts->QueryDoubleAttribute("endCriteria",&dhelp);
	this->SetEndCriteria(dhelp);

	ihelp = 0;
	FDTD_Opts->QueryIntAttribute("OverSampling",&ihelp);
	if (ihelp>1)
		this->SetOverSampling(ihelp);

	// check for cell constant material averaging
	if (FDTD_Opts->QueryIntAttribute("CellConstantMaterial",&ihelp)==TIXML_SUCCESS)
		this->SetCellConstantMaterial(ihelp==1);

	TiXmlElement* BC = FDTD_Opts->FirstChildElement("BoundaryCond");
	if (BC==NULL)
	{
		cerr << "Can't read openEMS boundary cond Settings... " << endl;
		return false;
	}

	string bound_names[] = {"xmin","xmax","ymin","ymax","zmin","zmax"};
	string s_bc;
	for (int n=0; n<6; ++n)
	{
		int EC = BC->QueryIntAttribute(bound_names[n].c_str(),&ihelp);
		if (EC==TIXML_SUCCESS)
		{
			this->Set_BC_Type(n, ihelp);
			continue;
		}
		if (EC==TIXML_WRONG_TYPE)
		{
			const char* tmp = BC->Attribute(bound_names[n].c_str());
			if (tmp)
				s_bc = string(tmp);
			else
				cerr << "openEMS::SetupBoundaryConditions: Warning,  boundary condition for \"" << bound_names[n] << "\" unknown... set to PEC " << endl;
			if (s_bc=="PEC")
				this->Set_BC_Type(n, 0);
			else if (s_bc=="PMC")
				this->Set_BC_Type(n, 1);
			else if (s_bc=="MUR")
				this->Set_BC_Type(n, 2);
			else if (strncmp(s_bc.c_str(),"PML_=",4)==0)
				this->Set_BC_PML(n, atoi(s_bc.c_str()+4));
			else
				cerr << "openEMS::SetupBoundaryConditions: Warning,  boundary condition for \"" << bound_names[n] << "\" unknown... set to PEC " << endl;
		}
		else
			cerr << "openEMS::SetupBoundaryConditions: Warning, boundary condition for \"" << bound_names[n] << "\" not found... set to PEC " << endl;
	}

	//read general mur phase velocity
	if (BC->QueryDoubleAttribute("MUR_PhaseVelocity",&dhelp) == TIXML_SUCCESS)
		for (int n=0;n<6;++n)
			this->Set_Mur_PhaseVel(n, dhelp);

	string mur_v_ph_names[6] = {"MUR_PhaseVelocity_xmin", "MUR_PhaseVelocity_xmax", "MUR_PhaseVelocity_ymin", "MUR_PhaseVelocity_ymax", "MUR_PhaseVelocity_zmin", "MUR_PhaseVelocity_zmax"};
	for (int n=0; n<6; ++n)
		if (BC->QueryDoubleAttribute(mur_v_ph_names[n].c_str(),&dhelp) == TIXML_SUCCESS)
			this->Set_Mur_PhaseVel(n, dhelp);

	TiXmlElement* m_Excite_Elem = FDTD_Opts->FirstChildElement("Excitation");
	if (!m_Excite_Elem)
	{
		cerr << "Excitation::setupExcitation: Error, can't read openEMS excitation settings... " << endl;
		return false;
	}

	Excitation* exc = this->InitExcitation();
	double f0=0, fc=0, f_max=0;
	ihelp = -1;
	m_Excite_Elem->QueryIntAttribute("Type",&ihelp);
	switch (ihelp)
	{
	case Excitation::GaussianPulse:
		m_Excite_Elem->QueryDoubleAttribute("f0",&f0);
		m_Excite_Elem->QueryDoubleAttribute("fc",&fc);
		ihelp = 0;
		m_Excite_Elem->QueryIntAttribute("DCFree",&ihelp);
		exc->SetupGaussianPulse(f0, fc, ihelp!=0);
		break;
	case Excitation::Sinusoidal:  // sinusoidal excite
		m_Excite_Elem->QueryDoubleAttribute("f0",&f0);
		exc->SetupSinusoidal(f0);
		break;
	case Excitation::DiracPulse:
		FDTD_Opts->QueryDoubleAttribute("f_max",&f_max);
		exc->SetupDiracPulse(f_max);
		break;
	case Excitation::Step:
		FDTD_Opts->QueryDoubleAttribute("f_max",&f_max);
		exc->SetupStepExcite(f_max);
		break;
	case Excitation::CustomExcite:
		m_Excite_Elem->QueryDoubleAttribute("f0",&f0);
		FDTD_Opts->QueryDoubleAttribute("f_max",&f_max);
		exc->SetupCustomExcite(m_Excite_Elem->Attribute("Function"), f0, f_max);
		break;
	}

	if (FDTD_Opts->QueryIntAttribute("TimeStepMethod",&ihelp)==TIXML_SUCCESS)
		this->SetTimeStepMethod(ihelp);
	if (FDTD_Opts->QueryDoubleAttribute("TimeStep",&dhelp)==TIXML_SUCCESS)
		this->SetTimeStep(dhelp);
	if (FDTD_Opts->QueryDoubleAttribute("TimeStepFactor",&dhelp)==TIXML_SUCCESS)
		this->SetTimeStepFactor(dhelp);
	return true;
}


bool openEMS::Write2XML(TiXmlNode* rootNode)
{
	// ParseFDTDSetup() cannot read a setup without either of them
	if (m_Exc==NULL)
	{
		cerr << "openEMS::Write2XML: Error, no excitation defined" << endl;
		return false;
	}
	if (m_CSX==NULL)
	{
		cerr << "openEMS::Write2XML: Error, no structure (CSX) defined" << endl;
		return false;
	}

	TiXmlElement main("openEMS");

	TiXmlElement fdtd("FDTD");
	fdtd.SetAttribute("NumberOfTimesteps", this->NrTS);

	if (this->CylinderCoords)
	{
		fdtd.SetAttribute("CylinderCoords", this->CylinderCoords);
		if (this->m_CC_MultiGrid.size()>0)
		{
			fdtd.SetAttribute("MultiGrid", CombineVector2String(m_CC_MultiGrid, ','));
		}
	}
	if (this->m_maxTime>0)
		fdtd.SetAttribute("MaxTime", Double2String(this->m_maxTime).c_str());
	fdtd.SetAttribute("endCriteria", Double2String(this->endCrit).c_str());
	fdtd.SetAttribute("OverSampling", this->m_OverSampling);
	if (this->m_CellConstantMaterial)
		fdtd.SetAttribute("CellConstantMaterial", this->m_CellConstantMaterial);


	TiXmlElement exc("Excitation");
	exc.SetAttribute("Type", m_Exc->GetExciteType());
	switch (m_Exc->GetExciteType())
	{
	case Excitation::GaussianPulse:
		exc.SetAttribute("f0", Double2String(m_Exc->GetCenterFreq()).c_str());
		exc.SetAttribute("fc", Double2String(m_Exc->GetCutOffFreq()).c_str());
		if (m_Exc->GetGaussDCFree())
			exc.SetAttribute("DCFree", 1);
		break;
	case Excitation::Sinusoidal:  // sinusoidal excite
		exc.SetAttribute("f0", Double2String(m_Exc->GetCenterFreq()).c_str());
		break;
	case Excitation::DiracPulse:
		fdtd.SetAttribute("f_max", Double2String(m_Exc->GetMaxFreq()).c_str());
		break;
	case Excitation::Step:
		fdtd.SetAttribute("f_max", Double2String(m_Exc->GetMaxFreq()).c_str());
		break;
	case Excitation::CustomExcite:
		exc.SetAttribute("f0", Double2String(m_Exc->GetCenterFreq()).c_str());
		fdtd.SetAttribute("f_max", Double2String(m_Exc->GetMaxFreq()).c_str());
		exc.SetAttribute("Function", m_Exc->GetCustomFunction());
		break;
	}

	fdtd.SetAttribute("TimeStepMethod", m_TS_method);
	if (m_TS>0)
		fdtd.SetAttribute("TimeStep", Double2String(m_TS).c_str());
	if (m_TS_fac<1)
		fdtd.SetAttribute("TimeStepFactor", Double2String(m_TS_fac).c_str());
	fdtd.InsertEndChild(exc);

	TiXmlElement BC("BoundaryCond");
	string bound_names[] = {"xmin","xmax","ymin","ymax","zmin","zmax"};
	string BC_names[] = {"PEC", "PMC", "MUR", "PML_"};
	for (int n=0; n<6; ++n)
	{
		if (m_BC_type[n]==3)
			BC.SetAttribute(bound_names[n], "PML_" + std::to_string(m_PML_size[n]));
		else if ((m_BC_type[n]<3) && (m_BC_type[n]>=0))
			BC.SetAttribute(bound_names[n], BC_names[m_BC_type[n]]);
		else
			BC.SetAttribute(bound_names[n], m_BC_type[n]);

		if (m_Mur_v_ph[n]>0)
			BC.SetAttribute("MUR_PhaseVelocity_" + bound_names[n], Double2String(m_Mur_v_ph[n]));
	}
	fdtd.InsertEndChild(BC);

	main.InsertEndChild(fdtd);
	this->m_CSX->Write2XML(&main);
	rootNode->InsertEndChild(main);
	return true;
}

bool openEMS::Write2XML(std::string file)
{
	setlocale(LC_NUMERIC, "C");
	TiXmlDocument doc(file);
	doc.InsertEndChild(TiXmlDeclaration("1.0","UTF-8","yes"));

	if (Write2XML(&doc)==false) return false;

	doc.SaveFile();
	return doc.SaveFile();
}

bool openEMS::ReadFromXML(std::string file)
{
	this->Reset();
	return this->ParseFDTDSetup(file);
}

int openEMS::GetExciteType() const
{
	return m_Exc ? m_Exc->GetExciteType() : -1;
}

double openEMS::GetExciteCenterFreq() const
{
	return m_Exc ? m_Exc->GetCenterFreq() : 0;
}

double openEMS::GetExciteCutOffFreq() const
{
	return m_Exc ? m_Exc->GetCutOffFreq() : 0;
}

double openEMS::GetExciteMaxFreq() const
{
	return m_Exc ? m_Exc->GetMaxFreq() : 0;
}

void openEMS::SetGaussExcite(double f0, double fc, bool dcFree)
{
	this->InitExcitation();
	m_Exc->SetupGaussianPulse(f0, fc, dcFree);
}

void openEMS::SetSinusExcite(double f0)
{
	this->InitExcitation();
	m_Exc->SetupSinusoidal(f0);
}

void openEMS::SetDiracExcite(double f_max)
{
	this->InitExcitation();
	m_Exc->SetupDiracPulse(f_max);
}

void openEMS::SetStepExcite(double f_max)
{
	this->InitExcitation();
	m_Exc->SetupStepExcite(f_max);
}

void openEMS::SetCustomExcite(std::string str, double f0, double fmax)
{
	this->InitExcitation();
	m_Exc->SetupCustomExcite(str, f0, fmax);
}

Excitation* openEMS::InitExcitation()
{
	delete m_Exc;
	m_Exc = new Excitation();
	return m_Exc;
}

void openEMS::SetCSX(ContinuousStructure* csx)
{
	delete m_CSX;
	m_CSX = csx;
	// we destroy it, so tell language bindings not to do it as well
	if (m_CSX)
		m_CSX->SetOwnedExternally(true);
}

ContinuousStructure* openEMS::GetCSX() const
{
	return m_CSX;
}

int openEMS::SetupFDTD()
{
	WriteRecord(ControlRecord("phase").Add("phase", "setup"));
	timeval startTime;
	gettimeofday(&startTime,NULL);
	int EC;
	try
	{
		EC = SetupSteps();
	}
	catch (const std::exception& e)
	{
		WriteRecord(ControlRecord("error").Add("kind", "exception").Add("message", e.what()));
		throw;
	}
	const bool setupOnly = m_no_simulation && (EC==1) && FDTD_Op && m_Exc;   // as asked, not a failure
	if (EC && !setupOnly)
	{
		WriteRecord(ControlRecord("error").Add("kind", "setup").Add("code", EC)
					.Add("message", "the setup failed, see the output above"));
		return EC;
	}
	if (m_StdioControl)
	{
		timeval doneTime;
		gettimeofday(&doneTime,NULL);
		std::vector<unsigned int> lines;
		for (int n=0; n<3; ++n)
			lines.push_back(FDTD_Op->GetNumberOfLines(n));
		ControlRecord rec("setup");
		rec.Add("cells", (long long)FDTD_Op->GetNumberCells());
		rec.Add("lines", lines);
		rec.Add("timestep", FDTD_Op->GetTimestep());
		rec.Add("nyquist", m_Exc->GetNyquistNum());
		AddRunLimits(rec);
		rec.Add("excitation", m_Exc->GetExciteType());
		rec.Add("engine", Engine::GetTypeName(FDTD_Op->GetEngineType()));
		rec.Add("threads", m_engine_numThreads ? m_engine_numThreads : AvailableThreads());
		rec.Add("setup_time", CalcDiffTime(doneTime,startTime));
		WriteRecord(rec);
		if (setupOnly)
			WriteRecord(ControlRecord("end").Add("reason", "setup_only"));
	}
	return EC;
}

int openEMS::SetupSteps()
{
	// of a previous setup that was not run
	FreeSimulation();

	timeval startTime;
	gettimeofday(&startTime,NULL);

	Signal::SetupHandlerForSIGINT(SIGNAL_EXIT_FORCE);
	RestoreSIGINT restoreSIGINT;

	if (m_CSX==NULL)
	{
		cerr << "openEMS::SetupFDTD: Error: CSXCAD is not set!" << endl;
		return 3;
	}
	if (m_CSX==NULL)
	{
		cerr << "openEMS::SetupFDTD: Error: CSXCAD is not set!" << endl;
		return 3;
	}
	std::string ec = m_CSX->Update();
	if (!ec.empty())
		cerr << ec << endl;
	if (g_settings.GetVerboseLevel()>2)
		m_CSX->ShowPropertyStatus(cerr);

	if (CylinderCoords)
		if (m_CSX->GetCoordInputType()!=CYLINDRICAL)
		{
			cerr << "openEMS::SetupFDTD: Warning: Coordinate system found in the CSX file is not a cylindrical. Forcing to cylindrical coordinate system!" << endl;
			m_CSX->SetCoordInputType(CYLINDRICAL); //tell CSX to use cylinder-coords
		}

	if (m_debugCSX)
		m_CSX->Write2XML("debugCSX.xml");

	//*************** setup operator ************//
	if (SetupOperator()==false)
	{
		return 2;
	}

	// default material averaging is quarter cell averaging
	FDTD_Op->SetQuarterCellMaterialAvg();

	if (m_CellConstantMaterial)
	{
		FDTD_Op->SetCellConstantMaterial();
		if (g_settings.GetVerboseLevel()>0)
			cout << "Enabling constant cell material assumption." << endl;
	}

	if (m_Exc==NULL)
	{
		cerr << "openEMS::SetupFDTD: Error, excitation is not defined! Abort!" << endl;
		return 3;
	}

	FDTD_Op->SetExcitationSignal(m_Exc);
	FDTD_Op->AddExtension(new Operator_Ext_Excitation(FDTD_Op));
	if (!CylinderCoords)
		FDTD_Op->AddExtension(new Operator_Ext_TFSF(FDTD_Op));

	if (FDTD_Op->SetGeometryCSX(m_CSX)==false)
	{
		return(2);
	}
	// before the build, which can take long on a mesh too large by mistake
	if (g_settings.GetMemoryCheck() && !CheckMemory())
		return 2;

	SetupBoundaryConditions();

	FDTD_Op->SetTimeStepMethod(m_TS_method);

	if (m_TS>0)
		FDTD_Op->SetTimestep(m_TS);
	if (m_TS_fac<1)
		FDTD_Op->SetTimestepFactor(m_TS_fac);

	// Is a steady state detection requested
	Operator_Ext_SteadyState* Op_Ext_SSD = NULL;
	if (m_Exc->GetSignalPeriod()>0)
	{
		cout << "Create a steady state detection using a period of " << m_Exc->GetSignalPeriod() << " s" << endl;
		Op_Ext_SSD = new Operator_Ext_SteadyState(FDTD_Op, m_Exc->GetSignalPeriod());
		unsigned int pos[3];
		for (int p=0;p<3;++p)
			pos[p] = FDTD_Op->GetNumberOfLines(p)/2;
		Op_Ext_SSD->Add_E_Probe(pos, 0);
		Op_Ext_SSD->Add_E_Probe(pos, 1);
		Op_Ext_SSD->Add_E_Probe(pos, 2);

		for (int n=0;n<3;++n)
		{
			for (int p=0;p<3;++p)
				pos[p] = FDTD_Op->GetNumberOfLines(p)/2;

			pos[n] = FDTD_Op->GetNumberOfLines(n)/4;
			Op_Ext_SSD->Add_E_Probe(pos, 0);
			Op_Ext_SSD->Add_E_Probe(pos, 1);
			Op_Ext_SSD->Add_E_Probe(pos, 2);

			pos[n] = FDTD_Op->GetNumberOfLines(n)*3/4;
			Op_Ext_SSD->Add_E_Probe(pos, 0);
			Op_Ext_SSD->Add_E_Probe(pos, 1);
			Op_Ext_SSD->Add_E_Probe(pos, 2);
		}
		FDTD_Op->AddExtension(Op_Ext_SSD);
	}

	if (m_CSX->GetQtyPropertyType(CSProperties::LORENTZMATERIAL)>0)
		FDTD_Op->AddExtension(new Operator_Ext_LorentzMaterial(FDTD_Op));
	if (m_CSX->GetQtyPropertyType(CSProperties::DEBYEMATERIAL)>0)
		FDTD_Op->AddExtension(new Operator_Ext_DebyeMaterial(FDTD_Op));
	if (m_CSX->GetQtyPropertyType(CSProperties::CONDUCTINGSHEET)>0)
		FDTD_Op->AddExtension(new Operator_Ext_ConductingSheet(FDTD_Op, m_Exc->GetMaxFreq()));
	if (m_CSX->GetQtyPropertyType(CSProperties::LUMPED_ELEMENT)>0)
		FDTD_Op->AddExtension(new Operator_Ext_LumpedRLC(FDTD_Op));
	if (m_CSX->GetQtyPropertyType(CSProperties::ABSORBING_BC)>0)
		SetupAbsorbingSheets();


	//check all properties to request material storage during operator creation...
	SetupMaterialStorages();

	/*******************   create the EC-FDTD operator *****************************/
	Operator::DebugFlags debugFlags = Operator::None;
	if (DebugMat)
		debugFlags |= Operator::debugMaterial;
	if (DebugOp)
		debugFlags |= Operator::debugOperator;
	if (m_debugPEC)
		debugFlags |= Operator::debugPEC;

	FDTD_Op->CalcECOperator( debugFlags );
	/*******************************************************************************/

	//reset flags for material storage, if no dump-box resets it to true, it will be cleaned up...
	FDTD_Op->SetMaterialStoreFlags(0,false);
	FDTD_Op->SetMaterialStoreFlags(1,false);
	FDTD_Op->SetMaterialStoreFlags(2,false);
	FDTD_Op->SetMaterialStoreFlags(3,false);

	unsigned int maxTime_TS = (unsigned int)(m_maxTime/FDTD_Op->GetTimestep());
	if ((m_maxTime>0) && (maxTime_TS<NrTS))
		NrTS = maxTime_TS;

	if (!m_Exc->buildExcitationSignal(NrTS))
		return 2;
	m_SetupNrTS = NrTS;
	m_Exc->DumpVoltageExcite("et");
	m_Exc->DumpCurrentExcite("ht");

	timeval OpDoneTime;
	gettimeofday(&OpDoneTime,NULL);

	if (g_settings.GetVerboseLevel()>0)
	{
		FDTD_Op->ShowStat();
		FDTD_Op->ShowExtStat();
		cout << "Creation time for operator: " << CalcDiffTime(OpDoneTime,startTime) << " s" << endl;
	}
	cout << "FDTD simulation size: " << FDTD_Op->GetNumberOfLines(0) << "x" << FDTD_Op->GetNumberOfLines(1) << "x" << FDTD_Op->GetNumberOfLines(2) << " --> "  << FDTD_Op->GetNumberCells() << " FDTD cells " << endl;
	cout << "FDTD timestep is: " <<FDTD_Op->GetTimestep()  << " s; Nyquist rate: " <<  m_Exc->GetNyquistNum() << " timesteps @" << CalcNyquistFrequency(m_Exc->GetNyquistNum(),FDTD_Op->GetTimestep()) << " Hz" << endl;
	if (m_Exc->GetNyquistNum()>1000)
		cerr << "openEMS::SetupFDTD: Warning, the timestep seems to be very small --> long simulation. Check your mesh!?" << endl;

	if (m_Exc->GetSignalPeriod()==0)
	{
		cout << "Excitation signal length is: " <<  m_Exc->GetLength() << " timesteps (" <<  m_Exc->GetLength()*FDTD_Op->GetTimestep() << "s)" << endl;
		cout << "Max. number of timesteps: " << NrTS << " ( --> " << (double)NrTS/(double)(m_Exc->GetLength()) << " * Excitation signal length)" << endl;
		if ( ((double)NrTS/(double)m_Exc->GetLength() < 3) && (m_Exc->GetExciteType()==0))
			cerr << "openEMS::SetupFDTD: Warning, max. number of timesteps is smaller than three times the excitation. " << endl << \
					"\tYou may want to choose a higher number of max. timesteps... " << endl;
	}
	else
	{
		int p = m_Exc->GetSignalPeriodTS();
		cout << "Excitation signal period is: " <<  p << " timesteps (" <<  m_Exc->GetSignalPeriod() << "s)" << endl;
		cout << "Max. number of timesteps: " << NrTS << " ( --> " << (double)NrTS/(double)(m_Exc->GetLength()) << " * Excitation signal period)" << endl;
		if (NrTS/p < 3)
			cerr << "openEMS::SetupFDTD: Warning, max. number of timesteps is smaller than three times the excitation signal period. " << endl << \
					"\tYou may want to choose a higher number of max. timesteps... " << endl;
	}

	if (m_no_simulation)
	{
		// simulation was disabled (to generate debug output only)
		return 1;
	}

	//create FDTD engine
	try
	{
		FDTD_Eng = FDTD_Op->CreateEngine();
	}
	catch (const std::exception& e)
	{
		// e.g. the GPU engine without a device: do not run something else instead
		cerr << "openEMS::SetupFDTD: Error: creating the FDTD engine failed: " << e.what() << endl;
		return 4;
	}

	if (Op_Ext_SSD)
	{
		Eng_Ext_SSD = dynamic_cast<Engine_Ext_SteadyState*>(Op_Ext_SSD->GetEngineExtention());
		Eng_Ext_SSD->SetEngineInterface(this->NewEngineInterface());
	}

	//setup all processing classes
	if (SetupProcessing()==false)
	{
		return 2;
	}

	// Cleanup all unused material storages...
	FDTD_Op->CleanupMaterialStorage();

	//check and warn for unused properties and primitives
	m_CSX->WarnUnusedPrimitves(cerr);

	// dump all boxes (voltage, current, fields, ...)
	if (m_debugBox)
	{
		PA->DumpBoxes2File("box_dump_");
	}

	timeval setupDoneTime;
	gettimeofday(&setupDoneTime,NULL);
	cout << "Setup time: " << CalcDiffTime(setupDoneTime,startTime) << " s" << endl;

	return 0;
}

string FormatTime(int sec)
{
	stringstream ss;
	if (sec<60)
	{
		ss << setw(9) << sec << "s";
		return ss.str();
	}
	if (sec<3600)
	{
		ss << setw(6) << sec/60 << "m" << setw(2) << setfill('0') << sec%60 << "s";
		return ss.str();
	}
	ss << setw(3) << sec/3600 << "h" << setw(2) << setfill('0')  << (sec%3600)/60 << "m" << setw(2) << setfill('0')  << sec%60 << "s";
	return ss.str();
}

bool openEMS::CheckAbortCond()
{
	if (m_Abort) //abort was set externally
		return true;

	//check whether SIGINT is received
	if (Signal::ReceivedSIGINT())
	{
		cerr << "openEMS::CheckAbortCond(): Received SIGINT, aborting simulation gracefully..." << endl;
		return true;
	}

	//check whether the file "ABORT" exist in current working directory
	ifstream ifile("ABORT");
	if (ifile)
	{
		ifile.close();
		cerr << "openEMS::CheckAbortCond(): Found file \"ABORT\", aborting simulation gracefully..." << endl;
		return true;
	}

	return false;
}

void openEMS::WriteProbeRecords() const
{
	if (!m_StdioControl)
		return;
	for (size_t n=0; n<PA->GetNumberOfProcessings(); ++n)
	{
		ProcessIntegral* proc = dynamic_cast<ProcessIntegral*>(PA->GetProcessing(n));
		if ((proc==NULL) || !proc->GetEnable())
			continue;
		const char* quantity = "other";
		if (dynamic_cast<ProcessVoltage*>(proc))
			quantity = "voltage";
		else if (dynamic_cast<ProcessCurrent*>(proc))
			quantity = "current";
		else if (ProcessFieldProbe* fp = dynamic_cast<ProcessFieldProbe*>(proc))
			quantity = (fp->GetFieldType()==0) ? "E-field" : "H-field";
		else if (ProcessModeMatch* mm = dynamic_cast<ProcessModeMatch*>(proc))
			quantity = (mm->GetFieldType()==0) ? "voltage" : "current";
		std::vector<std::string> columns;
		for (int i=0; i<proc->GetNumberOfIntegrals(); ++i)
			columns.push_back(proc->GetIntegralName(i));
		// the file is named after the probe (ProcessIntegral::InitProcess), in the working directory
		WriteRecord(ControlRecord("probe").Add("name", proc->GetName()).Add("file", proc->GetName())
					.Add("quantity", quantity).Add("columns", columns)
					.Add("interval", proc->GetProcessInterval()));
	}
}

void openEMS::AddRunLimits(ControlRecord& rec) const
{
	rec.Add("max_timesteps", NrTS);
	if (endCrit>0)
		rec.Add("end_criteria_dB", 10.0*log10(endCrit));
	else
		rec.AddNull("end_criteria_dB");
}

void openEMS::WriteRecord(const ControlRecord& rec) const
{
	if (m_StdioControl)
		StdioControl::Write(rec);
}

bool openEMS::ApplyControlCommands(unsigned int currTS)
{
	static const string VALID = string("valid commands: ") + StdioControl::COMMANDS;
	bool status = false;
	for (const string& line : StdioControl::TakeCommands())
	{
		if (line.empty())
		{
			// the end of stdin: whoever runs openEMS is gone, end with the results so far
			if (!m_Abort)
				cout << "RunFDTD: the end of stdin (--stdio-control), stopping the simulation" << endl;
			m_Abort = true;
			continue;
		}
		auto fail = [&](const string& msg)
		{
			WriteRecord(ControlRecord("error").Add("kind", "command").Add("cmd", line).Add("message", msg));
		};
		istringstream in(line);
		in.imbue(std::locale::classic());
		string cmd, arg, extra;
		in >> cmd >> arg >> extra;
		const bool noValue = (cmd=="stop") || (cmd=="dump-fd") || (cmd=="status");
		if (!extra.empty() || (noValue && !arg.empty()))
		{
			fail(cmd + ": too many values; " + VALID);
			continue;
		}
		if (cmd=="stop")
		{
			cout << "RunFDTD: stop requested (--stdio-control)" << endl;
			m_Abort = true;
			WriteRecord(ControlRecord("ack").Add("cmd", cmd));
		}
		else if (cmd=="dump-fd")
		{
			m_FDDumpRequest = true;
			WriteRecord(ControlRecord("ack").Add("cmd", cmd));
		}
		else if (cmd=="status")
			status = true;
		else if (cmd=="end-criteria")
		{
			if (arg=="none")
			{
				endCrit = 0;
				cout << "RunFDTD: no end criteria, running all timesteps (--stdio-control)" << endl;
				WriteRecord(ControlRecord("ack").Add("cmd", cmd).AddNull("value"));
				continue;
			}
			istringstream val(arg);
			val.imbue(std::locale::classic());
			double dB = 0;
			if (arg.empty() || !(val >> dB) || !val.eof() || !std::isfinite(dB) || (dB>=0))
			{
				fail("end-criteria: a value in dB below 0, e.g. end-criteria -40, or none to run all timesteps");
				continue;
			}
			endCrit = pow(10.0, dB/10.0);
			cout << "RunFDTD: end criteria set to " << dB << " dB (--stdio-control)" << endl;
			WriteRecord(ControlRecord("ack").Add("cmd", cmd).Add("value", dB));
		}
		else if (cmd=="max-timesteps")
		{
			const string range = "max-timesteps: a number of timesteps above the current timestep "
				+ to_string(currTS) + ", at most " + to_string(INT_MAX) + " (stop ends the run now)";
			unsigned long long n = 0;
			if (arg.empty() || (arg.find_first_not_of("0123456789")!=string::npos) || (arg.size()>12))
			{
				fail(range);
				continue;
			}
			n = stoull(arg);
			if ((n<=currTS) || (n>(unsigned long long)INT_MAX))
			{
				fail(range);
				continue;
			}
			if ((n>m_SetupNrTS) && m_Exc && (m_Exc->GetExciteType()==Excitation::CustomExcite))
			{
				fail("max-timesteps: the custom excitation is sampled for the " + to_string(m_SetupNrTS)
					 + " timesteps of the setup, the max. number of timesteps can only be lowered");
				continue;
			}
			NrTS = (unsigned int)n;
			cout << "RunFDTD: max. number of timesteps set to " << NrTS << " (--stdio-control)" << endl;
			WriteRecord(ControlRecord("ack").Add("cmd", cmd).Add("value", NrTS));
		}
		else
			fail("unknown command '" + cmd + "'; " + VALID);
	}
	return status;
}

//! The file that asks a running simulation for its frequency domain dumps, see openEMS::RequestFDDump()
static const char FD_DUMP_FILE[] = "DUMP_FD";

void openEMS::DumpFDOnRequest()
{
	const bool file = m_FDDumpFile && ifstream(FD_DUMP_FILE).good();
	if (!file && !m_FDDumpRequest)
		return;
	cout << "RunFDTD: writing the frequency domain dumps at timestep " << FDTD_Eng->GetNumberOfTimesteps() << endl;
	PA->DumpFDNow();
	WriteRecord(ControlRecord("fd_dump").Add("ts", FDTD_Eng->GetNumberOfTimesteps()));
	PA->FlushNext();   // the probes at their next sample, not after the next progress report
	m_FDDumpRequest = false;
	if (file && (remove(FD_DUMP_FILE)!=0))
	{
		cerr << "openEMS: Error: can't remove the file \"" << FD_DUMP_FILE << "\", not looking for it any more" << endl;
		m_FDDumpFile = false;
	}
}

//! Wall-clock time of a run (s) during which the end criteria is evaluated every Nyquist period, see RunFDTD()
static const double EXACT_ENDCRIT_TIME = 60;

void openEMS::RunFDTD()
{
	try
	{
		RunSteps();
	}
	catch (const std::exception& e)
	{
		WriteRecord(ControlRecord("error").Add("kind", "exception").Add("message", e.what()));
		throw;
	}
}

void openEMS::RunSteps()
{
	if ((FDTD_Op==NULL) || (FDTD_Eng==NULL) || (PA==NULL))
	{
		cerr << "openEMS::RunFDTD: Error: no simulation is set up, run SetupFDTD() first!" << endl;
		WriteRecord(ControlRecord("error").Add("kind", "setup").Add("code", 3).Add("message", "no simulation is set up"));
		return;
	}
	WriteRecord(ControlRecord("phase").Add("phase", "run"));

	cout << "Running FDTD engine... this may take a while... grab a cup of coffee?!?" << endl;

	Signal::SetupHandlerForSIGINT(SIGNAL_EXIT_GRACEFUL);
	RestoreSIGINT restoreSIGINT;
	// every engine flushes denormals to zero (fast, and the same results for all engines), and
	// the caller gets its own setting back, e.g. Python for its post-processing
	Denormal::FlushToZero flushToZero;

	//special handling of a field processing, needed to realize the end criteria...
	ProcessFields* ProcField = new ProcessFields(NewEngineInterface());
	PA->AddProcessing(ProcField);
	double maxE=0,currE=0;

	//init processings
	PA->InitAll();
	// the time domain probe files are new from here on, a program may watch them grow
	WriteProbeRecords();

	//add all timesteps to end-crit field processing with max excite amplitude
	unsigned int maxExcite = FDTD_Op->GetExcitationSignal()->GetMaxExcitationTimestep();
	ProcField->AddStep(maxExcite);
	// The end criteria is evaluated on a fixed timestep schedule, every Nyquist period,
	// during the first EXACT_ENDCRIT_TIME seconds: a wall-clock schedule lets a short
	// simulation run several times longer than necessary, the more the faster the engine.
	// After that only with the wall-clock progress report, which then is a small overshoot
	// and saves the (full-domain) energy estimates -- unless --exact-endcriteria asks
	// for a machine-independent stopping point.
	bool exactEndCrit = (Eng_Ext_SSD==NULL);
	if (exactEndCrit)
	{
		unsigned int endCritInterval = FDTD_Op->GetExcitationSignal()->GetNyquistNum();
		if (m_exactEndCriteria)
			cout << "Exact-endcriteria: evaluating the end criteria every "
				 << endCritInterval << " timestep(s) (this excitation's Nyquist rate)" << endl;
		else if (g_settings.GetVerboseLevel()>0)
			cout << "Evaluating the end criteria every " << endCritInterval << " timestep(s) during the first "
				 << EXACT_ENDCRIT_TIME << " s, with the progress report after that" << endl;
		ProcField->SetProcessInterval(endCritInterval);
	}

	double change=1;
	int prevTS=0,currTS=0;
	double numCells = FDTD_Op->GetNumberCells();
	double speed = 0;
	double t_diff;
	double t_run;

	timeval currTime;
	gettimeofday(&currTime,NULL);
	timeval startTime = currTime;
	timeval prevTime= currTime;
	// --stdio-control: the last progress record, whether a new energy estimate came since, and
	// the decays of the estimates since (every Nyquist period at first: many more than records)
	timeval recTime = currTime;
	int recTS = 0;
	bool newEnergy = false;
	std::vector<std::pair<double, double>> decays;

	if (m_DumpStats)
		InitRunStatistics(OPENEMS_RUN_STAT_FILE);
	m_FDDumpFile = true;
	//*************** simulate ************//

	PA->PreProcess();
	int step=PA->Process();
	if ((step<0) || (step>(int)NrTS)) step=NrTS;
	bool aborted = false;
	while ((FDTD_Eng->GetNumberOfTimesteps()<NrTS) && (change>endCrit) && !(aborted = CheckAbortCond()))
	{
		FDTD_Eng->IterateTS(step);
		step=PA->Process();
		DumpFDOnRequest();

		if (Eng_Ext_SSD)
			change = Eng_Ext_SSD->GetLastDiff(); // cheap: extension keeps this up to date itself
		else if (ProcField->CheckTimestep())
		{
			currE = ProcField->CalcTotalEnergyEstimate();
			newEnergy = true;
			if (currE>maxE)
				maxE=currE;
			if (exactEndCrit && maxE)
				change = currE/maxE;
			if (m_StdioControl && (maxE>0) && (currE>0))
				decays.push_back(std::make_pair((double)FDTD_Eng->GetNumberOfTimesteps(), 10.0*log10(currE/maxE)));
		}

		currTS = FDTD_Eng->GetNumberOfTimesteps();
		// before the next step is limited: a command can change the max. number of timesteps
		bool statusAsked = false;
		if (m_StdioControl && StdioControl::HasCommands())
			statusAsked = ApplyControlCommands(currTS);
		if ((step<0) || (step>(int)(NrTS - currTS))) step=NrTS - currTS;

		gettimeofday(&currTime,NULL);

		t_diff = CalcDiffTime(currTime,prevTime);

		if (exactEndCrit && !m_exactEndCriteria && (CalcDiffTime(currTime,startTime)>EXACT_ENDCRIT_TIME))
		{
			// from here on with the progress report only
			exactEndCrit = false;
			if (g_settings.GetVerboseLevel()>0)
				cout << "Evaluating the end criteria with the progress report only from here on" << endl;
			ProcField->ClearProcessInterval();
		}

		if (t_diff>4)
		{
			t_run = CalcDiffTime(currTime,startTime);
			speed = numCells*(currTS-prevTS)/t_diff;
			// formatted on its own stream: fixed and setprecision on cout would stay set
			// for everything printed after, even for the next Run() in the same process
			ostringstream line;
			line << "[@" <<  FormatTime(t_run) <<  "] Timestep: " << setw(12)  << currTS ;
			// timesteps per second, three digits at least: below 1 for very large models
			const double ts_rate = (currTS-prevTS)/t_diff;
			line << " || Speed: " << setw(6) << setprecision(1) << std::fixed << speed*1e-6 << " MC/s ("
			     << setw(5) << setprecision((ts_rate<10) ? 2 : ((ts_rate<100) ? 1 : 0)) << ts_rate << " TS/s)";
			if (Eng_Ext_SSD==NULL)
			{
				if (!exactEndCrit) // otherwise already kept current above, every Nyquist period
				{
					currE = ProcField->CalcTotalEnergyEstimate();
					newEnergy = true;
					if (currE>maxE)
						maxE=currE;
					if (maxE)
						change = currE/maxE;
					if (m_StdioControl && (maxE>0) && (currE>0))
						decays.push_back(std::make_pair((double)currTS, 10.0*log10(currE/maxE)));
				}
				line << " || Energy: ~" << setw(6) << setprecision(2) << std::scientific << currE << " (-" << setw(5)  << setprecision(2) << std::fixed << fabs(10.0*log10(change)) << "dB)";
			}
			else
				line << " || SteadyState: " << setw(6) << setprecision(2) << std::fixed << 10.0*log10(change) << " dB";
			cout << line.str() << endl;
			prevTime=currTime;
			prevTS=currTS;

			PA->FlushNext();

			if (m_DumpStats)
				DumpRunStatistics(OPENEMS_RUN_STAT_FILE, t_run, currTS, speed, currE);
			FDTD_Eng->NextInterval(speed);
		}

		// at most 10 progress records per second, the clock is read above anyway
		const double t_rec = CalcDiffTime(currTime,recTime);
		if (m_StdioControl && (statusAsked || (t_rec>=0.1)))
		{
			ControlRecord rec("progress");
			rec.Add("t", CalcDiffTime(currTime,startTime));
			rec.Add("ts", currTS);
			const double ts_rate = (t_rec>0) ? (currTS-recTS)/t_rec : 0;
			rec.Add("ts_per_s", ts_rate);
			rec.Add("mcells_per_s", numCells*ts_rate*1e-6);
			AddRunLimits(rec);
			if (Eng_Ext_SSD)
			{
				if (change>0)
					rec.Add("steady_state_dB", 10.0*log10(change));
			}
			else if (newEnergy)
			{
				rec.Add("energy", currE);
				if ((maxE>0) && (currE>0))
					rec.Add("decay_dB", 10.0*log10(currE/maxE));
				else
					rec.AddNull("decay_dB");
				// every estimate since the last record, for the curve: at most 20, evenly picked, the last one too
				const size_t maxDecays = 20;
				if (decays.size()>maxDecays)
				{
					std::vector<std::pair<double, double>> picked;
					for (size_t n=0; n<maxDecays; ++n)
						picked.push_back(decays[(n+1)*decays.size()/maxDecays - 1]);
					decays.swap(picked);
				}
				if (!decays.empty())
					rec.Add("decay", decays);
				decays.clear();
			}
			WriteRecord(rec);
			recTime = currTime;
			recTS = currTS;
			newEnergy = false;
		}
	}
	// the decay reached, two decimals like the progress line
	ostringstream decay;
	decay << setprecision(2) << std::fixed << fabs(10.0*log10(change));
	if (aborted)
	{
		// not the timestep limit: say so, the advice below would be wrong
		cout << "RunFDTD: simulation aborted after " << FDTD_Eng->GetNumberOfTimesteps() << " timesteps";
		// the energy decay, once there is one: with a Gaussian pulse, after the first check
		if ((Eng_Ext_SSD==NULL) && (FDTD_Op->GetExcitationSignal()->GetExciteType()==0) && (change<1))
			cout << " (-" << decay.str() << "dB)";
		cout << endl;
	}
	else if (endCrit<=0) // none set, nothing to report
		;
	else if ((change>endCrit) && (FDTD_Op->GetExcitationSignal()->GetExciteType()==0))
		cerr << "RunFDTD: Warning: Max. number of timesteps was reached before the end-criteria of -" << fabs(10.0*log10(endCrit)) << "dB was reached... " << endl << \
				"\tYou may want to choose a higher number of max. timesteps... " << endl;
	else if (FDTD_Op->GetExcitationSignal()->GetExciteType()==0)
		cout << "RunFDTD: end-criteria of -" << fabs(10.0*log10(endCrit)) << "dB reached after " << FDTD_Eng->GetNumberOfTimesteps() << " timesteps (-" << decay.str() << "dB)" << endl;

	gettimeofday(&currTime,NULL);
	t_diff = CalcDiffTime(currTime,startTime);

	if (m_StdioControl)
	{
		ControlRecord end("end");
		// the end criteria first: the last timestep can reach it as well
		end.Add("reason", aborted ? "stopped" : ((change<=endCrit) ? "end_criteria" : "max_timesteps"));
		end.Add("ts", FDTD_Eng->GetNumberOfTimesteps());
		end.Add("t", t_diff);
		if (change>0)
			end.Add(Eng_Ext_SSD ? "steady_state_dB" : "decay_dB", 10.0*log10(change));
		AddRunLimits(end);
		WriteRecord(end);
	}

	cout << "Time for " << FDTD_Eng->GetNumberOfTimesteps() << " iterations with " << FDTD_Op->GetNumberCells() << " cells : " << t_diff << " sec" << endl;
	cout << "Speed: " << numCells*(double)FDTD_Eng->GetNumberOfTimesteps()/t_diff*1e-6 << " MCells/s " << endl;
	unsigned int trialsTS;
	double trialsSeconds;
	if ((g_settings.GetVerboseLevel()>0) && FDTD_Eng->GetTrialsEnd(trialsTS, trialsSeconds) && (FDTD_Eng->GetNumberOfTimesteps()>trialsTS))
	{
		// the variant the engine kept, without its trials at the start (Engine::MarkTrialsEnd())
		const unsigned int steps = FDTD_Eng->GetNumberOfTimesteps()-trialsTS;
		cout << "Speed after the trials: " << numCells*(double)steps/(std::max)(trialsSeconds, 1e-9)*1e-6 << " MCells/s ("
		     << steps << " timesteps in " << trialsSeconds << " sec)" << endl;
	}

	if (m_DumpStats)
		DumpStatistics(OPENEMS_STAT_FILE, t_diff);

	//*************** postproc ************//
	WriteRecord(ControlRecord("phase").Add("phase", "postprocess"));
	PA->PostProcess();
	// the final dumps answer a request still pending
	m_FDDumpRequest = false;
	if (m_FDDumpFile)
		remove(FD_DUMP_FILE);

	// the results are written: free the memory of the operator and the engine,
	// e.g. for a post-processing in the same process (NF2FF, SAR)
	FreeSimulation();

	if (m_StdioControl)
	{
		// commands too late for this run
		for (const std::string& cmd : StdioControl::TakeCommands())
			if (!cmd.empty())
				WriteRecord(ControlRecord("error").Add("kind", "command").Add("cmd", cmd).Add("message", "the time loop has ended"));
	}
	WriteRecord(ControlRecord("phase").Add("phase", "done"));
}

bool openEMS::DumpStatistics(const string& filename, double time)
{
	ofstream stat_file;
	stat_file.open(filename.c_str());

	if (!stat_file.is_open())
	{
		cerr << "openEMS::DumpStatistics: Error, opening file failed..." << endl;
		return false;
	}
	stat_file << std::setprecision( 16 );
	stat_file << FDTD_Op->GetNumberCells() << "\t% number of cells" << endl;
	stat_file << FDTD_Op->GetTimestep() << "\t% timestep (s)" << endl;
	stat_file << FDTD_Eng->GetNumberOfTimesteps() << "\t% number of iterations" << endl;
	stat_file << FDTD_Eng->GetNumberOfTimesteps()*FDTD_Op->GetTimestep() << "\t% total numerical time (s)" << endl;
	stat_file << time << "\t% simulation time (s)" << endl;
	stat_file << (double)FDTD_Op->GetNumberCells()*(double)FDTD_Eng->GetNumberOfTimesteps()/time << "\t% speed (cells/s)" << endl;

	stat_file.close();
	return true;
}

bool openEMS::InitRunStatistics(const string& filename)
{
	ofstream stat_file;
	stat_file.open(filename.c_str(), ios_base::out);

	if (!stat_file.is_open())
	{
		cerr << "openEMS::InitRunStatistics: Error, opening file failed..." << endl;
		return false;
	}
	stat_file << "%time\ttimestep\tspeed\tenergy" << endl;
	stat_file.close();
	return true;
}

bool openEMS::DumpRunStatistics(const string& filename, double time, unsigned int ts, double speed, double energy)
{
	ofstream stat_file;
	stat_file.open(filename.c_str(), ios_base::app);

	if (!stat_file.is_open())
	{
		cerr << "openEMS::DumpRunStatistics: Error, opening file failed..." << endl;
		return false;
	}
	stat_file << time << "\t" << ts << "\t" << speed << "\t" << energy << endl;
	stat_file.close();
	return true;
}
