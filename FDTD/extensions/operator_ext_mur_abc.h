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

// Boundary condition "MUR_ABC" implements an absorbing boundary condition
// first proposed by Gerrit Mur [1]. Better explanations are available in
// standard FDTD textbooks, so readers are recommended to use textbooks (see
// Learn More) on the openEMS website instead of Mur's original paper.
//
// G. Mur, "Absorbing Boundary Conditions for the Finite-Difference
// Approximation of the Time-Domain Electromagnetic-Field Equations," in
// IEEE Transactions on Electromagnetic Compatibility, vol. EMC-23, no. 4,
// pp. 377-382, Nov. 1981, doi: 10.1109/TEMC.1981.303970.

#ifndef OPERATOR_EXT_MUR_ABC_H
#define OPERATOR_EXT_MUR_ABC_H

#include "FDTD/operator.h"
#include "operator_ext_wall_abc.h"
#include "tools/arraylib/array_ij.h"

class Operator_Ext_Mur_ABC : public Operator_Ext_Wall_ABC
{
	friend class Engine_Ext_Mur_ABC;
	friend class GPU_Ext_Mur_ABC;
public:
	Operator_Ext_Mur_ABC(Operator* op);
	~Operator_Ext_Mur_ABC();

	virtual Operator_Extension* Clone(Operator* op);

	virtual void SetDirection(int ny, bool top_ny);

	//! Set (override) the expected phase velocity of the incoming wave
	void SetPhaseVelocity(double c_phase) {m_v_phase=c_phase;};

	virtual bool BuildExtension();

	virtual Engine_Extension* CreateEngineExtention();

	virtual std::string GetExtensionName() const
	{
		return std::string("Mur ABC Extension");
	}

	virtual void ShowStat(std::ostream &ostr) const;

protected:
	Operator_Ext_Mur_ABC(Operator* op, Operator_Ext_Mur_ABC* op_ext);

	double m_v_phase;
	ArrayLib::ArrayIJ<FDTD_FLOAT> m_Mur_Coeff_nyP;
	ArrayLib::ArrayIJ<FDTD_FLOAT> m_Mur_Coeff_nyPP;
};

#endif // OPERATOR_EXT_MUR_ABC_H
