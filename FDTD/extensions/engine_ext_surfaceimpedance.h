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

#ifndef ENGINE_EXT_SURFACEIMPEDANCE_H
#define ENGINE_EXT_SURFACEIMPEDANCE_H

#include "engine_extension.h"
#include "engine_extension_dispatcher.h"
#include "engine_ext_cellindex.h"
#include "operator_ext_surfaceimpedance.h"

#include <vector>

//! The coupled H of Operator_Ext_SurfaceImpedanceH: the currents before the main update, then the coupling of their increments
class Engine_Ext_SurfaceImpedanceH : public Engine_Extension
{
public:
	Engine_Ext_SurfaceImpedanceH(Operator_Ext_SurfaceImpedanceH* op_ext);

	virtual void DoPreCurrentUpdates();
	virtual void DoPostCurrentUpdates();
	virtual bool SupportsBoxes() const {return true;}
	virtual void RestrictCurrentCuts(Engine_CurrentCuts& cuts) const;
	virtual void PrepareBoxes(const unsigned int numLines[3]) {m_Index.Build(numLines);}
	virtual void DoPreCurrentUpdatesBox(const Engine_Box& box, unsigned int);
	virtual void DoPostCurrentUpdatesBox(const Engine_Box& box, unsigned int);

	virtual std::string GetExtensionName() const {return std::string("Surface Impedance Coupled H Extension");}

protected:
	template <typename EngType>
	void DoPreCurrentUpdatesImpl(EngType* eng, const Engine_Box* box);
	template <typename EngType>
	void DoPostCurrentUpdatesImpl(EngType* eng, const Engine_Box* box);

	const Operator_Ext_SurfaceImpedance::CoupledH& m_H;
	std::vector<unsigned int> m_Pos[3];
	Engine_Ext_CellIndex m_Index;
	std::vector<FDTD_FLOAT> m_Old, m_Inc;
};

#endif // ENGINE_EXT_SURFACEIMPEDANCE_H
