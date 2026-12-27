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

#ifndef ENGINE_EXT_DEBYEMATERIAL_H
#define ENGINE_EXT_DEBYEMATERIAL_H

#include "engine_ext_dispersive.h"
#include "FDTD/engine.h"
#include "FDTD/operator.h"
#include "engine_extension_dispatcher.h"

class Operator_Ext_DebyeMaterial;

//! Engine extension for an n-term Debye dispersive material
/*!
  The trapezoidal update of the pole capacitor voltage needs both the new and the
  old cell voltage, V^(n+1) + V^n. The main update overwrites the voltage in
  place, so V^n exists only before it and V^(n+1) only after it, and the update
  is split over the two hooks that straddle it:

    DoPreVoltageUpdates    (V is V^n, the only place it exists)
        h_k    = c1_k W_k + d_k V^n
        g     += h_k - W_k
        W_k    = h_k
    main voltage update    (V becomes V_raw)
    DoPostVoltageUpdates   (V_raw visible, V^n gone)
        Y = V_raw - g;  V^(n+1) = Y - share Y;  volt_ADE[0] = V_raw - V^(n+1)
        W_k   += d_k V^(n+1)
    Apply2Voltages          (inherited from Engine_Ext_Dispersive)
        V     -= volt_ADE[0]

  v_relax_ADE and v_drive_ADE play the roles v_int_ADE and v_ext_ADE play in
  Engine_Ext_LorentzMaterial: one multiplies the extension's own state, the other
  the cell voltage. This solves
  V^(n+1) = V_raw - sum_k (W_k^(n+1) - W_k^n) for V^(n+1) exactly,
  the implicit term being scalar per cell. W_k = r_k V_Ck is the voltage
  decrement pole k contributes, so the cell's total decrement is the plain sum
  of the W increments and no per pole r_k is needed at run time.
  */
class Engine_Ext_DebyeMaterial : public Engine_Ext_Dispersive
{
public:
	Engine_Ext_DebyeMaterial(Operator_Ext_DebyeMaterial* op_ext_debye);
	virtual ~Engine_Ext_DebyeMaterial();

	//! per cell: three components of three values per pole and three more, and the position
	virtual size_t BoxBytes() const;
	virtual void DoPreVoltageUpdates() {Engine_Ext_DebyeMaterial::DoPreVoltageUpdates(0);}
	virtual void DoPreVoltageUpdates(int threadID);
	virtual void DoPostVoltageUpdates() {Engine_Ext_DebyeMaterial::DoPostVoltageUpdates(0);}
	virtual void DoPostVoltageUpdates(int threadID);

	virtual void DoPreVoltageUpdatesBox(const Engine_Box& box, unsigned int ts);
	virtual void DoPostVoltageUpdatesBox(const Engine_Box& box, unsigned int ts);

protected:
	template <typename EngType, typename Cells>
	void DoPreVoltageUpdatesImpl(EngType* eng, Cells cells);

	template <typename EngType, typename Cells>
	void DoPostVoltageUpdatesImpl(EngType* eng, Cells cells);

	Operator_Ext_DebyeMaterial* m_Op_Ext_Deb;

	//! The one state per pole: W_k = r_k V_Ck, the voltage pole k currently takes
	//! off the cell. Array setup: volt_pole_ADE[N_poles][direction][index]
	FDTD_FLOAT ***volt_pole_ADE;

	//! The part of this step's correction that V^n already fixes, summed over the
	//! poles in DoPreVoltageUpdates() and consumed in DoPostVoltageUpdates(); it
	//! exists only because the main update destroys V^n.
	//! Array setup: volt_pre_ADE[direction][index]
	FDTD_FLOAT **volt_pre_ADE;
};

#endif // ENGINE_EXT_DEBYEMATERIAL_H
