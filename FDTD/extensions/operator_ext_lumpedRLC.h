/*
*	Copyright (C) 2023 Gadi Lahav (gadi@rfwithcare.com)
*	Copyright (C) 2026 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#ifndef OPERATOR_EXT_LUMPEDRLC_H_
#define OPERATOR_EXT_LUMPEDRLC_H_

#include <vector>

#include "FDTD/operator.h"
#include "operator_extension.h"
#include "operator_ext_cylinder.h"

#include "engine_ext_lumpedRLC.h"

#define LUMPED_RLC_Z_FACT 20.0

class Operator_Ext_LumpedRLC : public Operator_Extension
{
	friend class Engine_Ext_LumpedRLC;
	friend class CellModel;   // its edges in fused dispersive materials
	friend class GPU_Ext_LumpedRLC;
public:
	Operator_Ext_LumpedRLC(Operator* op);

	virtual ~Operator_Ext_LumpedRLC();

	virtual Operator_Extension* Clone(Operator* op);

	virtual bool BuildExtension();

	virtual Engine_Extension* CreateEngineExtention();

	virtual bool IsCylinderCoordsSave(bool closedAlpha, bool R0_included) const {UNUSED(closedAlpha); UNUSED(R0_included); return true;}
	virtual bool IsCylindricalMultiGridSave(bool child) const {UNUSED(child); return true;}

	virtual std::string GetExtensionName() const
	{
		return std::string("Series/Parallel Lumped RLC load");
	}

	virtual void ShowStat(std::ostream &ostr) const;

	virtual bool IsLElumpedRLC(const CSPropLumpedElement* const p_prop);

protected:
	//! Copy constructor
	Operator_Ext_LumpedRLC(Operator* op, Operator_Ext_LumpedRLC* op_ext);

	// ADE update coefficients, array setup: coeff[mesh_pos_index]

	// Parallel circuit coefficients
	FDTD_FLOAT		*v_RLC_ilv;
	FDTD_FLOAT		*v_RLC_i2v;

	// Series circuit coefficients
	// The states are the voltage U of the capacitor and X = 2L/dT*J of the inductor. With the
	// engine's update V, D = Vd[n-1] - 2*U[n-1] and W = D + 2*X[n-1], the element
	// (b0 = 2L/dT + R + dT/2C) and its mesh cell (k = dT/2Cd) share the voltage V + W like two
	// resistors in series:
	//   q     = b0/(b0 + k)*(V + W) = Vd[n] + W,   V - Vd[n] = k/(b0 + k)*(V + W)
	//   U[n]  = U[n-1] + uq*q
	//   X[n]  = X[n-1] + d - xq*q,   d = Vd[n] + D = q - 2*X[n-1]
	// Only the smaller share is calculated with its factor: share is k/(b0 + k), or -b0/(b0 + k)
	// for b0 < k. As a difference of two large voltages it would be lost in a float.
	// 0 <= uq <= xq <= 1, after rounding, too: always the factors of a circuit without a source
	FDTD_FLOAT		*v_RLC_share;
	FDTD_FLOAT		*v_RLC_uq;
	FDTD_FLOAT		*v_RLC_xq;

	// Additional containers
	int				*v_RLC_dir;
	unsigned int			**v_RLC_pos;

	// Vector length indicator
	size_t					RLC_count;




};



#endif /* OPERATOR_EXT_LUMPEDRLC_H_ */
