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

#ifndef ENGINE_EXT_DISPERSIVE_H
#define ENGINE_EXT_DISPERSIVE_H

#include "engine_extension.h"
#include "engine_ext_cellindex.h"
#include "FDTD/engine.h"
#include "FDTD/operator.h"
#include "engine_extension_dispatcher.h"

class Operator_Ext_Dispersive;

class Engine_Ext_Dispersive : public Engine_Extension
{
public:
	Engine_Ext_Dispersive(Operator_Ext_Dispersive* op_ext_disp);
	virtual ~Engine_Ext_Dispersive();

	//! the lists of all orders split at the same cells: one thread does all updates of a cell
	virtual void SetNumberOfThreads(int nrThread);

	virtual void Apply2Voltages() {Engine_Ext_Dispersive::Apply2Voltages(0);}
	virtual void Apply2Voltages(int threadID);
	virtual void Apply2Current() {Engine_Ext_Dispersive::Apply2Current(0);}
	virtual void Apply2Current(int threadID);

	//! cell-local updates: per box the cells in it, found through m_Index
	virtual bool SupportsBoxes() const {return true;}
	virtual void PrepareBoxes(const unsigned int numLines[3]);
	virtual void Apply2VoltagesBox(const Engine_Box& box, unsigned int ts);
	virtual void Apply2CurrentBox(const Engine_Box& box, unsigned int ts);

protected:
	template <typename EngType, typename Cells>
	void Apply2VoltagesImpl(EngType* eng, Cells cells);

	template <typename EngType, typename Cells>
	void Apply2CurrentImpl(EngType* eng, Cells cells);

	Operator_Ext_Dispersive* m_Op_Ext_Disp;

	//! Dispersive order
	int m_Order;

	//! ADE currents
	// Array setup: curr_ADE[N_order][direction][mesh_pos]
	FDTD_FLOAT ***curr_ADE;

	//! ADE voltages
	// Array setup: volt_ADE[N_order][direction][mesh_pos]
	FDTD_FLOAT ***volt_ADE;

	//! per order the cells of m_Op_Ext_Disp->m_LM_pos, by box
	std::vector<Engine_Ext_CellIndex> m_Index;

	//! [order][thread] the thread's first cell in the list of the order; one entry more, the end
	std::vector<std::vector<size_t> > m_Start;

	//! f(i) for the cells of order \a o in \a box
	template <typename F>
	void ForEachCell(int o, const Engine_Box* box, F f) const {m_Index[o].ForEach(box, f);}
	//! f(i) for the cells of order \a o that thread \a threadID updates in the flat sweep
	template <typename F>
	void ForEachCell(int o, int threadID, F f) const
	{
		for (size_t i=m_Start[o][threadID]; i<m_Start[o][threadID+1]; ++i)
			f(i);
	}
};

#endif // ENGINE_EXT_DISPERSIVE_H
