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

#ifndef ENGINE_EXT_WALL_ABC_H
#define ENGINE_EXT_WALL_ABC_H

#include "engine_extension.h"

class Operator_Ext_Wall_ABC;

//! Base of the engine extensions of Operator_Ext_Wall_ABC: where the wall is, and its part in a thread or a box
class Engine_Ext_Wall_ABC : public Engine_Extension
{
public:
	virtual void SetNumberOfThreads(int nrThread);

	//! The box hooks need the boundary line and the line inward of it in one box, which the blocked plans guarantee
	virtual bool SupportsBoxes() const {return true;}

protected:
	Engine_Ext_Wall_ABC(Operator_Ext_Wall_ABC* op_ext);

	//! The cells [i0, i1) x [j0, j1) of the wall, mesh lines along nyP and nyPP
	struct Part
	{
		unsigned int i0, i1, j0, j1;
	};
	//! the lines of thread \a threadID
	Part ThreadPart(int threadID) const;
	//! the cells in \a box, none if it does not hold the wall
	Part BoxPart(const Engine_Box& box) const;

	// See detailed comments in operator_ext_wall_abc.h, not repeated here.
	int m_ny, m_nyP, m_nyPP;
	unsigned int m_LineNr;
	unsigned int m_LineNr_Shift;
	unsigned int m_numLines[2];

	std::vector<unsigned int> m_start;
	std::vector<unsigned int> m_numX;
};

#endif // ENGINE_EXT_WALL_ABC_H
