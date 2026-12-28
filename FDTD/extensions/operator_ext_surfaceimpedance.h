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
#include "FDTD/surface_snap.h"
#include "operator_ext_lorentzmaterial.h"
#include "surface_impedance.h"

#include <array>
#include <functional>
#include <map>
#include <unordered_map>

class CSPropConductingSheet;

/*!
  The loss of conductors, by the impedance of their surface (SurfaceImpedance): ConductingSheet bodies, and sheets that
  Operator_Ext_ConductingSheet does not model, see IsHandled().

  The conductors are closed mesh faces (SurfaceSnap). An edge on their surface carries the current of the faces around
  it: it gets the sum of their admittances, R-L branches for the update of the Lorentz material. All other edges in the
  conductors are PEC, and the currents inside of them are off.
  */
class Operator_Ext_SurfaceImpedance : public Operator_Ext_LorentzMaterial
{
public:
	Operator_Ext_SurfaceImpedance(Operator* op, double f_max);

	//! A conductor of this extension: a body, or a sheet that is rough, seamless or not in a mesh plane
	static bool IsHandled(const Operator* op, CSPrimitives* prim);

	//! After BuildExtension(): this extension models the loss of the edge
	bool HasLoss(int n, const unsigned int pos[3]) const;

	virtual Operator_Extension* Clone(Operator* op);

	virtual bool BuildExtension();

	virtual bool IsCylinderCoordsSave(bool closedAlpha, bool R0_included) const {UNUSED(closedAlpha); UNUSED(R0_included); return true;}
	virtual bool IsCylindricalMultiGridSave(bool child) const {UNUSED(child); return true;}

	virtual std::string GetExtensionName() const
	{
		return std::string("Conductor Surface Impedance Extension");
	}

	virtual void ShowStat(std::ostream &ostr) const;

protected:
	//! Copy constructor
	Operator_Ext_SurfaceImpedance(Operator* op, Operator_Ext_SurfaceImpedance* op_ext);

	//! A fit: the property and the thickness of the metal, in 0.5% steps (-1: thick, no dependence on it)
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
	FitKey GetFitKey(CSPropConductingSheet* prop, double thickness) const;
	SurfaceImpedance::Fits FitFace(const FitKey& key) const;

	//! A piece of surface at an edge
	struct Contribution
	{
		FitKey fit;
		double weight;       //!< width over length of the edge
	};
	//! A node with at least one edge on the surface
	struct Node
	{
		unsigned int pos[3];
		std::array<std::vector<Contribution>,3> contrib;
	};

	typedef std::unordered_map<size_t, SurfaceSnap::Surface> Wires;
	//! The edges of the conductors that are only a line in this mesh, by 3*Operator::GetECIndex()+n
	Wires FindWires(const SurfaceSnap& snap) const;
	//! Whether a soft E-field source is drawn on the metal at the edge, or beside it with a higher priority: the edge is PEC
	bool IsFed(int n, const unsigned int pos[3], const std::vector<SurfaceSnap::Surface>& surfaces) const;
	//! What the edge gets: false if it is in no conductor, no contributions if it is PEC
	bool GetContributions(const SurfaceSnap& snap, const Wires& wires, int n, const unsigned int pos[3], std::vector<Contribution>& contrib) const;
	//! No loss there: in a PML, on a border of the mesh and on the axis of a cylindrical mesh
	bool IsBorder(int n, const unsigned int pos[3]) const;

	void AllocateBranches(const std::vector<Node>& nodes);
	void SetBranches(size_t i, int n, const unsigned int pos[3], const std::vector<Contribution>& contrib);

	double m_f_max;
	static constexpr int NumBranches = 8;
	static constexpr double MaxRoughness = 1e-4;          //!< in m; more than any surface has, i.e. a wrong unit

	std::map<FitKey, SurfaceImpedance::Fits> m_Fits;      //!< while BuildExtension() runs
	size_t m_numSurface, m_numPEC, m_numH;
};

#endif // OPERATOR_EXT_SURFACEIMPEDANCE_H
