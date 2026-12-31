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

#ifndef ENGINE_EXT_IMPEDANCE_ABC_H
#define ENGINE_EXT_IMPEDANCE_ABC_H

#include "engine_ext_wall_abc.h"
#include "FDTD/engine.h"
#include "FDTD/operator.h"
#include "engine_extension_dispatcher.h"
#include "tools/arraylib/array_ij.h"

class Operator_Ext_Impedance_ABC;

class Engine_Ext_Impedance_ABC : public Engine_Ext_Wall_ABC
{
public:
	Engine_Ext_Impedance_ABC(Operator_Ext_Impedance_ABC* op_ext);
	virtual ~Engine_Ext_Impedance_ABC();

	virtual void DoPreVoltageUpdates() {Engine_Ext_Impedance_ABC::DoPreVoltageUpdates(0);}
	virtual void DoPreVoltageUpdates(int threadID);
	virtual void Apply2Voltages() {Engine_Ext_Impedance_ABC::Apply2Voltages(0);}
	virtual void Apply2Voltages(int threadID);
	virtual void DoPostCurrentUpdates() {Engine_Ext_Impedance_ABC::DoPostCurrentUpdates(0);}
	virtual void DoPostCurrentUpdates(int threadID);

	virtual void DoPreVoltageUpdatesBox(const Engine_Box& box, unsigned int ts);
	virtual void Apply2VoltagesBox(const Engine_Box& box, unsigned int ts);
	virtual void DoPostCurrentUpdatesBox(const Engine_Box& box, unsigned int ts);

protected:
	//! the points \a part of the wall: hook 0 the new voltages (pre), 1 write them (apply), 2 the normal current (post currents)
	template <typename EngType>
	void PlaneImpl(EngType* eng, int hook, const Part& part);
	//! the field \a c (0, 1: voltage, 2: normal current) at a point in a PML from its last value and its new flux
	FDTD_FLOAT FromFlux(int c, unsigned int i, unsigned int j, FDTD_FLOAT field, FDTD_FLOAT flux);

	Operator_Ext_Impedance_ABC* m_Op_imp;

	ArrayLib::ArrayIJ<FDTD_FLOAT> m_volt[2];   //!< the new voltages (nyP, nyPP), between the hooks; in a PML kept for the next timestep
	ArrayLib::ArrayIJ<FDTD_FLOAT> m_Hn;        //!< the normal current on the wall, over the half cell
	ArrayLib::ArrayIJ<FDTD_FLOAT> m_W[3];      //!< in a PML: the fluxes of the voltages and the normal current
};

#endif // ENGINE_EXT_IMPEDANCE_ABC_H
