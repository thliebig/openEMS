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

#include <array>
#include <map>

class CSPropConductingSheet;

/*!
  Surface impedance of ConductingSheet bodies, and of ConductingSheet sheets with a roughness.

  Which edges: those whose ConductingSheet primitive UsesSurfaceImpedance(); the others stay
  with Operator_Ext_ConductingSheet.

  The inside of a body stays PEC. Every E edge on its surface carries the surface admittance
  of the faces it touches, Ys*width/length, as a passive rational fit
  G + sum_k 1/(R_k + j w L_k) (SurfaceImpedance::FitFace, with the gradient roughness model
  for the Roughness of the property) on the Lorentz/ADE machinery, so all engines that run
  Operator_Ext_LorentzMaterial run this too.

  The width of an edge is the length of conductor surface inside its dual face (see
  AddContributions): a flat face gives the node width, a convex or concave corner the
  two half-widths on the two faces. A body thinner than the mesh (no cell centre inside)
  is a sheet with both faces open, with the thickness taken from the body, or from the
  property for a 2D primitive.

  Without a max. frequency, and on a cylindrical mesh, its edges are PEC.
  */
class Operator_Ext_SurfaceImpedance : public Operator_Ext_LorentzMaterial
{
public:
	Operator_Ext_SurfaceImpedance(Operator* op, double f_max);

	virtual Operator_Extension* Clone(Operator* op);

	virtual bool BuildExtension();

	// on a cylindrical mesh it only sets its edges to PEC
	virtual bool IsCylinderCoordsSave(bool closedAlpha, bool R0_included) const {UNUSED(closedAlpha); UNUSED(R0_included); return true;}
	virtual bool IsCylindricalMultiGridSave(bool child) const {UNUSED(child); return true;}

	virtual std::string GetExtensionName() const
	{
		return std::string("Conductor Surface Impedance Extension");
	}

	virtual void ShowStat(std::ostream &ostr) const;

	//! Whether the edges of the ConductingSheet primitive \a prim get the surface impedance of this extension, else the sheet model of Operator_Ext_ConductingSheet
	static bool UsesSurfaceImpedance(CSPropConductingSheet* prop, CSPrimitives* prim, bool cylindrical);

protected:
	//! Copy constructor
	Operator_Ext_SurfaceImpedance(Operator* op, Operator_Ext_SurfaceImpedance* op_ext);

	//! A piece of conductor face inside the dual face of an edge
	struct Contribution
	{
		int fit;	   //!< index into m_Fits
		double weight; //!< (surface length inside the dual face) / (edge length), times 2 for a sheet
	};

	//! Surface contributions of the E edge (n,pos) at \a coord, empty if it lies inside the conductor
	//! \a prims: the priority sorted primitives of the column of pos, see Operator::GetPrimitivesBoundBox
	bool AddContributions(int n, const unsigned int* pos, const double* coord, CSPropConductingSheet* prop, const std::vector<CSPrimitives*>& prims, std::vector<Contribution>& contrib);

	//! A conductor of this extension at this point, among \a prims?
	bool IsConductor(const double* coord, const std::vector<CSPrimitives*>& prims) const;
	//! Any metal at this point, among \a prims?
	bool IsMetal(const double* coord, const std::vector<CSPrimitives*>& prims) const;
	//! Length (drawing units) of the conductor from \a coord along direction \a dir, sign \a s, at most \a max
	double InsideLength(const double* coord, int dir, int s, double max, const std::vector<CSPrimitives*>& prims) const;
	//! Extent (drawing units) of the conductor from the edge (n,pos) at \a coord along \a dir, sign \a s, following the mesh up to the end of the body
	double Extent(int n, const unsigned int* pos, const double* coord, int dir, int s);
	//! The priority sorted primitives along the line through \a coord in direction \a dir, cached per line
	const std::vector<CSPrimitives*>& LinePrimitives(int n, const unsigned int* pos, const double* coord, int dir);
	std::map<std::array<unsigned int,4>, std::vector<CSPrimitives*> > m_LinePrims;

	//! Index of the fit for this property and face thickness (m)
	int GetFit(CSPropConductingSheet* prop, double thickness);

	double m_f_max;
	int m_NumBranches;
	bool m_Cylindrical;
	std::vector<double> m_w_k;

	struct FitKey
	{
		CSPropConductingSheet* prop;
		long t_index;
		bool operator<(const FitKey& o) const {return (prop<o.prop) || ((prop==o.prop) && (t_index<o.t_index));}
	};
	std::map<FitKey,int> m_FitIndex;
	std::vector<SurfaceImpedance::Fit> m_Fits;
	std::vector<double> m_FitThickness;

	unsigned int m_numSurface, m_numFinite, m_numPEC, m_numH, m_numNoThickness;
};

#endif // OPERATOR_EXT_SURFACEIMPEDANCE_H
