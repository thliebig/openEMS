/*
*	Copyright (C) 2010-2026 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

#ifndef OPERATOR_EXT_WALL_ABC_H
#define OPERATOR_EXT_WALL_ABC_H

#include "operator_extension.h"

//! Base of the absorbing boundary conditions that fill one of the six faces of the simulation box (Mur, impedance)
/*!
  It holds where the wall is. One extension per wall; the engine side is Engine_Ext_Wall_ABC.
  */
class Operator_Ext_Wall_ABC : public Operator_Extension
{
	friend class Engine_Ext_Wall_ABC;
public:
	//! Define the direction of this ABC: \a ny=0,1,2 -> x,y,z and if at bottom_ny -> e.g. x=0 or x=end
	virtual void SetDirection(int ny, bool top_ny);

	virtual bool IsCylinderCoordsSave(bool closedAlpha, bool R0_included) const;
	virtual bool IsCylindricalMultiGridSave(bool child) const;

	virtual void ShowStat(std::ostream &ostr) const;

protected:
	Operator_Ext_Wall_ABC(Operator* op);
	//! Copy constructor, the derived class has to call SetDirection()
	Operator_Ext_Wall_ABC(Operator* op, Operator_Ext_Wall_ABC* op_ext);
	void Initialize();

	//! Whether SetDirection() was called, with a warning if not
	bool HasDirection() const;

	// The simulation box contains 6 faces, m_ny gives the normal direction
	// of the surface on which the ABC is active, can be 0, 1, 2 for x, y, z.
	// If ABC is enabled on more than one face, multiple instances are created.
	int m_ny; // ny = axis (n) of the Yee (y) mesh

	// The next and second next orthogonal direction with respect to ABC's
	// normal direction m_ny. If the ABC's normal direction is Y (1),
	// m_nyP and m_nyPP would be 2 (Z) and 0 (X). This value wraps back to X.
	int m_nyP, m_nyPP; // P = Plus 1, PP = Plus 2.

	// Whether the current face is on the "top" (or leftmost, or front)
	// side of the simulation box.
	bool m_top;

	// Size of the ABC 2D surface controlled by us. The physical significance
	// is that the ABC is installed at a single face of the simulation box,
	// thus from our point of view, we only need to keep track of a 2D surface
	// m_numLines[2], not m_numLines[3]. m_numLines[0] and m_numLines[1] are the
	// number of Yee mesh lines on the direction m_nyP and m_nyPP.
	unsigned int m_numLines[2];

	// The line at which the ABC is active, with respect to m_ny: the first
	// line of the mesh (!m_top), or the last one (m_top).
	unsigned int m_LineNr;

	// The line inward of it: 1, or the second last line of the mesh.
	unsigned int m_LineNr_Shift;
};

#endif // OPERATOR_EXT_WALL_ABC_H
