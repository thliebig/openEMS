/*
*	Copyright (C) 2026 Roel Budé (roel.bude@proton.me)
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

#ifndef OPERATOR_EXT_SURFACEIMPEDANCE_H
#define OPERATOR_EXT_SURFACEIMPEDANCE_H

#include "FDTD/operator.h"
#include "operator_ext_lorentzmaterial.h"
#include "surface_impedance.h"
#include "tools/arraylib/array_nijk.h"

#include <array>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <utility>

struct ConductingSheetModels;
class CSPropConductingSheet;

/*!
  Model ConductingSheet bodies and rough 2D sheets with the existing Lorentz
  update. Each surface edge combines the admittances of its adjacent faces
  (see AddContributions). The body interior stays PEC.

  A body thinner than the mesh uses both faces and its geometric thickness.
  A 2D sheet uses the property thickness and half the node width at borders.
  As for smooth sheets, Ez on the cylindrical axis stays PEC.
  */
class Operator_Ext_SurfaceImpedance : public Operator_Ext_LorentzMaterial
{
public:
	Operator_Ext_SurfaceImpedance(Operator* op, double f_max, std::shared_ptr<const ConductingSheetModels> models);

	virtual Operator_Extension* Clone(Operator* op);

	virtual bool BuildExtension();

	virtual bool IsCylinderCoordsSave(bool closedAlpha, bool R0_included) const {UNUSED(closedAlpha); UNUSED(R0_included); return true;}
	virtual bool IsCylindricalMultiGridSave(bool child) const {UNUSED(child); return true;}

	virtual std::string GetExtensionName() const
	{
		return std::string("Conductor Surface Impedance Extension");
	}

	virtual void ShowStat(std::ostream &ostr) const;

	//! The H next to faces that share an edge (a sheet, the corner of a body), coupled through the compensation
	//! of their reference planes, see CompensateReferencePlanes(). Per group g, members start[g] to start[g+1]-1:
	//! after the main update, I += C*dI with the increments dI = I - ii*I_old of its members, C (row major) from cstart[g]
	struct CoupledH
	{
		std::vector<unsigned int> dir, pos[3];
		std::vector<FDTD_FLOAT> ii;
		std::vector<size_t> start, cstart;
		std::vector<FDTD_FLOAT> C;
	};
	CoupledH TakeCoupledH() {return std::move(m_CoupledH);}

protected:
	//! Copy constructor
	Operator_Ext_SurfaceImpedance(Operator* op, Operator_Ext_SurfaceImpedance* op_ext);

	//! A fit: the property and the face thickness, in 0.5% steps (-1: thick, no dependence on it)
	struct FitKey
	{
		CSPropConductingSheet* prop;
		long t_index;
		bool operator<(const FitKey& o) const
		{
			if (prop==o.prop)
				return t_index<o.t_index;
			return std::less<CSPropConductingSheet*>()(prop, o.prop);
		}
	};

	//! A piece of conductor face inside the dual face of an edge
	struct Contribution
	{
		FitKey fit;
		double weight; //!< (surface length inside the dual face) / (edge length)
		//! the H line across the face on the open side, whose cell is shortened along the face normal \a h_axis
		//! by the reference plane of the fit, -1: none
		int h_dir = -1;
		int h_axis = -1;
		unsigned int h_pos[3] = {0,0,0};
		int fit_index = -1;
		double d_ref = 0;
	};

	using Contributions = std::vector< std::array<std::vector<Contribution>,3> >;

	//! The surface edges of one x line, as the scan finds them
	struct LineScan
	{
		std::vector<unsigned int> pos[3];
		Contributions contrib;
		unsigned int numPEC[3] = {0,0,0};
		unsigned int numNoThickness = 0;
		//! the primitives of the edges found, marked as used after the scan
		std::set<CSPrimitives*> used;
	};

	//! What a build thread keeps between its lines
	struct ThreadScan
	{
		//! the priority sorted primitives per line, see LinePrimitives: the lines along x for all
		//! the x lines of the thread, those along y and z for the current one
		std::map<std::array<unsigned int,4>, std::vector<CSPrimitives*> > linePrimsX, linePrimsYZ;
	};

	enum class EdgeState : int8_t { Outside, PEC, Surface };
	using EdgeStates = ArrayLib::ArrayNIJK<EdgeState>;

	void AllocateBranches(const std::vector<unsigned int>* v_pos);
	void DisableInteriorCurrents(const EdgeStates& state, const unsigned int* numLines, unsigned int numThreads);

	//! Scan the x line \a x: PEC inside the bodies, the contributions of the surface edges
	void ScanLine(unsigned int x, bool pec_only, EdgeStates& state, ThreadScan& ts, LineScan& ls);

	struct ReferencePlane;
	//! Take the reference planes of the fits (see FitFace()) out of the H next to the faces: shorten their cells, or
	//! couple them where faces share an edge (m_CoupledH)
	void CompensateReferencePlanes(const std::vector<unsigned int>* v_pos, const Contributions& v_contrib, const EdgeStates& state);
	//! The H cell of a contribution: along \a d, across the face with normal \a e (the open side forward if \a open_forward)
	void SetHCell(Contribution& c, const unsigned int* pos, const double* coord, int d, int e, bool open_forward, const double h[3][2]) const;

	struct SurfaceEdge
	{
		int n; //!< Edge direction
		const unsigned int* pos;
		const double* coord;
		bool sheet;
		CSPropConductingSheet* prop;
		const std::vector<CSPrimitives*>& prims; //!< Priority-sorted primitives in the edge's mesh column
	};
	//! Collect the faces incident on this E edge. Interior edges have no contributions.
	bool AddContributions(const SurfaceEdge& edge, ThreadScan& ts, LineScan& ls, std::vector<Contribution>& contrib) const;

	struct FaceFit
	{
		SurfaceImpedance::Fits grids;
		double thickness;
		std::array<bool, SurfaceImpedance::NumGrids> used = {};
	};
	std::vector<FaceFit> FitFaces(const std::vector<FitKey>& keys, const Contributions& edges) const;
	void BuildCoefficients(const std::vector<unsigned int>* pos, Contributions& contributions,
	                       EdgeStates& state, std::vector<FaceFit>& faces);
	void ReportFits(const std::vector<FaceFit>& faces) const;

	//! A conductor of this extension at this point, among \a prims?
	bool IsConductor(const double* coord, const std::vector<CSPrimitives*>& prims) const;
	//! Any metal at this point, among \a prims?
	bool IsMetal(const double* coord, const std::vector<CSPrimitives*>& prims) const;
	//! Length (drawing units) of the conductor from \a coord along direction \a dir, sign \a s, at most \a max
	double InsideLength(const double* coord, int dir, int s, double max, const std::vector<CSPrimitives*>& prims) const;
	//! Extent (drawing units) of the conductor from the edge (n,pos) at \a coord along \a dir, sign \a s, following the mesh up to the end of the body
	double Extent(int n, const unsigned int* pos, const double* coord, int dir, int s, ThreadScan& ts) const;
	//! The priority sorted primitives along the line through \a coord in direction \a dir, cached per line
	const std::vector<CSPrimitives*>& LinePrimitives(int n, const unsigned int* pos, const double* coord, int dir, ThreadScan& ts) const;

	//! Convert angular steps to arc lengths at the edge radius.
	double Arc(int dir, const double* coord, double d) const {return (m_Cylindrical && (dir==1)) ? coord[0]*d : d;}

	//! The fit for this property and face thickness (m)
	FitKey GetFitKey(CSPropConductingSheet* prop, double thickness) const;
	//! The face thickness (m) of a fit, INFINITY for a thick one
	static double FitThickness(const FitKey& key);

	std::shared_ptr<const ConductingSheetModels> m_Models;
	double m_f_max;
	static constexpr int NumBranches = 8;
	bool m_Cylindrical;

	unsigned int m_numSurface, m_numFinite, m_numPEC, m_numH, m_numNoThickness;
	unsigned int m_numComp = 0, m_numCompLimited = 0, m_numCoupled = 0;
	CoupledH m_CoupledH;
};

//! Apply the current coupling computed by the surface impedance extension.
class Operator_Ext_SurfaceImpedanceH : public Operator_Extension
{
	friend class Engine_Ext_SurfaceImpedanceH;
public:
	Operator_Ext_SurfaceImpedanceH(Operator* op) : Operator_Extension(op) {}

	virtual Operator_Extension* Clone(Operator* op) {return new Operator_Ext_SurfaceImpedanceH(op);}

	virtual bool BuildExtension();

	virtual Engine_Extension* CreateEngineExtention();

	virtual bool IsCylinderCoordsSave(bool closedAlpha, bool R0_included) const {UNUSED(closedAlpha); UNUSED(R0_included); return true;}
	virtual bool IsCylindricalMultiGridSave(bool child) const {UNUSED(child); return true;}

	virtual std::string GetExtensionName() const {return std::string("Surface Impedance Coupled H Extension");}

	virtual void ShowStat(std::ostream &ostr) const;

	const Operator_Ext_SurfaceImpedance::CoupledH& GetCoupledH() const {return m_H;}

protected:
	Operator_Ext_SurfaceImpedance::CoupledH m_H;
};

#endif // OPERATOR_EXT_SURFACEIMPEDANCE_H
