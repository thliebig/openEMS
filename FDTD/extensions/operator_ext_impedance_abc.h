/*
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

// Boundary condition "IMP": an impedance matching absorbing boundary, the first order
// Silver-Mueller condition E_t = Z H x n. The tangential voltages of the wall are updated by
// Ampere's law over the half cell next to the wall, the tangential H outside the wall replaced
// by E_t/Z: a conductance on the wall. Z is the wave impedance of the material at the wall,
// sqrt(mu/eps), or a given one (e.g. of a waveguide mode).
//
// For a plane wave it is first order as Mur's ABC ("MUR"), with the same reflection. But the wall
// is only a conductance on the half cells of the operator's own circuit values: it takes energy
// from any field. Mur's scheme, dE_t/dt = c dE_t/dn, is by Faraday's law
// d/dt (E_t + Z H x n) = c grad_t E_n, and the fringe fields of a structure ending in front of
// it (a material interface, a metal edge) can make it grow (python/Tests/IMP_ABC_Stability.py).
//
// The wall keeps the normal H on its plane itself (by Faraday's law from its voltages), as the
// engines do not update the currents of the last line of an axis. All reads are those of the
// main updates: the same cell, one cell back for a voltage and one cell forward for a current,
// so the box hooks run on any part of the wall.

#ifndef OPERATOR_EXT_IMPEDANCE_ABC_H
#define OPERATOR_EXT_IMPEDANCE_ABC_H

#include "FDTD/operator.h"
#include "operator_ext_wall_abc.h"
#include "tools/arraylib/array_ij.h"

class Operator_Ext_Impedance_ABC : public Operator_Ext_Wall_ABC
{
	friend class Engine_Ext_Impedance_ABC;
	friend class GPU_Ext_Impedance_ABC;
public:
	Operator_Ext_Impedance_ABC(Operator* op);
	~Operator_Ext_Impedance_ABC();

	virtual Operator_Extension* Clone(Operator* op);

	virtual void SetDirection(int ny, bool top_ny);

	//! Set (override) the wave impedance (Ohm), else the one of the material at the wall
	void SetImpedance(double Z) {m_Z=Z;}

	virtual bool SetsBoundary(int n) const {return (m_ny>=0) && (n==2*m_ny+m_top);}
	virtual bool BuildExtension();

	virtual Engine_Extension* CreateEngineExtention();

	virtual std::string GetExtensionName() const
	{
		return std::string("Impedance ABC Extension");
	}

	virtual void ShowStat(std::ostream &ostr) const;

protected:
	Operator_Ext_Impedance_ABC(Operator* op, Operator_Ext_Impedance_ABC* op_ext);

	double m_Z = 0;   //!< the given wave impedance, or 0: the material's

	// Per point (i, j) of the wall (lines along nyP, nyPP) and tangential component c (0: nyP,
	// 1: nyPP): V' = m_vv[c]*V + m_vi[c]*I, I the currents into the half cell (the inner
	// tangential current and the wall's normal current); both 0 where the voltage stays 0
	// (no edge, an edge tangential to the adjacent wall too, length 0, metal).
	ArrayLib::ArrayIJ<FDTD_FLOAT> m_vv[2];
	ArrayLib::ArrayIJ<FDTD_FLOAT> m_vi[2];
	//! the normal current on the wall, over the half cell: Hn += m_iv * (circulation of the wall's voltages)
	ArrayLib::ArrayIJ<FDTD_FLOAT> m_iv;
	// In a PML beside the wall the resistor goes on: with metal there the cross-section would change at the edge of the
	// PML, and the fields can grow. The wall is stretched as the cells of the PML are (Operator_Ext_UPML, eq. (7.88) and
	// (7.90)): the update above yields the flux W, and the field is F' = m_pmlF*F + m_pmlW*W' - m_pmlWo*W.
	// Index 0, 1: the voltages, 2: the normal current. Set in the PML only.
	unsigned int m_Lo[2] = {0,0}, m_Hi[2] = {0,0};   //!< the lines m_Lo to m_Hi-1 along nyP, nyPP are not in a PML
	ArrayLib::ArrayIJ<FDTD_FLOAT> m_pmlF[3], m_pmlW[3], m_pmlWo[3];
	ArrayLib::ArrayIJ<FDTD_FLOAT> m_pmlII;           //!< the loss of the flux of the normal current: W' = m_pmlII*W + ...
	bool HasPML() const {return (m_Lo[0]>0) || (m_Lo[1]>0) || (m_Hi[0]<m_numLines[0]) || (m_Hi[1]<m_numLines[1]);}
	bool InPML(unsigned int i, unsigned int j) const {return (i<m_Lo[0]) || (i>=m_Hi[0]) || (j<m_Lo[1]) || (j>=m_Hi[1]);}

	//! the axis of the wall (0: nyP, 1: nyPP) that is a closed alpha axis, else -1: its line 0 is line N-2
	int m_WrapAxis = -1;

	// A z-wall of a cylindrical multi-grid is coupled at the split radius as the grids are: the sub-grid has its outer
	// voltages from the base grid, which needs the normal current of the last r cell of the sub-grid in turn, or the
	// wall is no resistor there. The sub-grid's wall leaves it in the field, SyncCurrents() interpolates it.
	unsigned int m_SplitLine = 0;     //!< base grid: its first own r line, 0: no sub-grid
	unsigned int m_SubGridLine = 0;   //!< sub-grid: the line of its last r cell, 0: not a sub-grid
	bool m_IsSubGrid = false;
};

#endif // OPERATOR_EXT_IMPEDANCE_ABC_H
