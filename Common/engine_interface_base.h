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

#ifndef ENGINE_INTERFACE_BASE_H
#define ENGINE_INTERFACE_BASE_H

#include "tools/global.h"
#include <complex>
#include <vector>

#include "tools/arraylib/array_nijk.h"

class Operator_Base;

//! Evaluates the (interpolated) E or H field at the nodes of a dump, see Engine_Interface_Base::CreateFieldGather()
/*!
  The same values as Get?Field() for every node, with the node positions,
  edge lengths and interpolation weights computed once.
  */
class Engine_Field_Gather
{
public:
	virtual ~Engine_Field_Gather() {}
	//! Evaluate the (x,y) lines [line_start, line_stop) of the dump (line i*numLines[1]+j) into \a field, thread-safe
	/*!
	  \param src The voltages (E) or currents (H) to read in the engine layout, e.g. a snapshot (see Engine_Interface_Base::TakeFieldSnapshot()), NULL: the current fields
	  */
	virtual void Evaluate(size_t line_start, size_t line_stop, ArrayLib::ArrayNIJK<float> &field, const float* src=NULL) const = 0;
};

//! This is the abstract base for all Engine Interface classes.
/*!
	 This is the abstract base for all Engine Interface classes. It will provide unified access to the field information of the corresponding engine.
	 All processing methods should only access this base class.
*/
class Engine_Interface_Base
{
public:
	enum InterpolationType { NO_INTERPOLATION, NODE_INTERPOLATE, CELL_INTERPOLATE };

	virtual ~Engine_Interface_Base() {;} //!< provide a virtual destructor to correctly delete derived objects

	//! Set the operator used for this engine interface.
	virtual void SetOperator(Operator_Base* base_op) {m_Op_Base=base_op;}
	//! Get the operator used for this engine interface.
	virtual const Operator_Base* GetOperator() const {return m_Op_Base;}

	//! Set the current interpolation type \sa GetInterpolationType
	void SetInterpolationType(InterpolationType type) {m_InterpolType=type;}
	//! Set the current interpolation type \sa GetInterpolationType
	void SetInterpolationType(int type) {m_InterpolType=(InterpolationType)type;}
	//! Get the current interpolation type as string \sa SetInterpolationType GetInterpolationType GetInterpolationNameByType
	std::string GetInterpolationTypeString() {return GetInterpolationNameByType(m_InterpolType);}
	//! Get the current interpolation type \sa SetInterpolationType
	InterpolationType GetInterpolationType() {return m_InterpolType;}

	//! Called before several threads read the fields concurrently (Get*Field()), e.g. to copy device fields to the host
	virtual void PrepareFieldAccess() {}

	//! Copy the current fields into the snapshot for a later Engine_Field_Gather::Evaluate(), returns the voltages and currents (engine layout), or false if the engine has no snapshots
	/*!
	  The copy may still be running: WaitFieldSnapshot() before reading it.
	  */
	virtual bool TakeFieldSnapshot(const float* &volt, const float* &curr) {UNUSED(volt); UNUSED(curr); return false;}
	//! Wait until the snapshot can be read, may be called from another thread
	virtual void WaitFieldSnapshot() const {}
	//! Prepare \a gather to read snapshots (before the first one), e.g. to copy only the values it reads at every snapshot. Returns false if it cannot read them.
	virtual bool PrepareSnapshotGather(Engine_Field_Gather* gather) {UNUSED(gather); return true;}
	//! The engine the fields belong to, identifies the snapshots
	virtual const void* GetEngineID() const {return NULL;}

	//! Sums over timesteps of weighted fields at the nodes of \a gather, kept by the engine (e.g. on the device), for frequency domain dumps
	/*!
	  Each AccumulateFieldDFT() adds weights[n] times the current field to sum n (\a count sums).
	  Returns an id, or -1 if the engine has none (the caller then accumulates the fields itself).
	  */
	virtual int CreateFieldDFT(const Engine_Field_Gather* gather, unsigned int count) {UNUSED(gather); UNUSED(count); return -1;}
	//! Add \a weights[n] times the current field to the sums of \a id
	virtual void AccumulateFieldDFT(int id, const std::vector<std::complex<float>>& weights) {UNUSED(id); UNUSED(weights);}
	//! Copy the sums of \a id into \a fields (one per weight, the dump's numLines)
	virtual bool ReadFieldDFT(int id, std::vector<ArrayLib::ArrayNIJK<std::complex<float>>*>& fields) {UNUSED(id); UNUSED(fields); return false;}

	//! Fast repeated evaluation of GetEField() (\a h_field false) or GetHField() at fixed nodes, see Engine_Field_Gather
	/*!
	  Returns NULL if the interface has none for its engine. It's the responsibility of the caller to free it.
	  */
	virtual Engine_Field_Gather* CreateFieldGather(bool h_field, const unsigned int numLines[3], unsigned int* const posLines[3]) const
	{UNUSED(h_field); UNUSED(numLines); UNUSED(posLines); return NULL;}

	//! Get the (interpolated) electric field at \p pos. \sa SetInterpolationType
	virtual double* GetEField(const unsigned int* pos, double* out) const =0;
	//! Get the (interpolated) magnetic field at \p pos. \sa SetInterpolationType
	virtual double* GetHField(const unsigned int* pos, double* out) const =0;
	//! Get the (interpolated) electric current density field at \p pos. \sa SetInterpolationType
	virtual double* GetJField(const unsigned int* pos, double* out) const =0;
	//! Get the total current density field by rot(H) at \p pos. \sa SetInterpolationType
	virtual double* GetRotHField(const unsigned int* pos, double* out) const =0;
	//! Get the (interpolated) electric flux density field at \p pos. \sa SetInterpolationType
	virtual double* GetDField(const unsigned int* pos, double* out) const =0;
	//! Get the (interpolated) magnetic flux density field at \p pos. \sa SetInterpolationType
	virtual double* GetBField(const unsigned int* pos, double* out) const =0;

	//! Calculate the electric field integral along a given line
	virtual double CalcVoltageIntegral(const unsigned int* start, const unsigned int* stop) const =0;

	//! Convert the interpolation type into a string.
	static std::string GetInterpolationNameByType(InterpolationType mode);

	//! Get the current simulation time
	virtual double GetTime(bool dualTime=false) const =0;

	//! Get the current number of timesteps
	virtual unsigned int GetNumberOfTimesteps() const =0;

	//! Calc (roughly) the total energy
	/*!
	  This method only calculates a very rough estimate of the total energy in the simulation domain.
	  The result may even be roughly proportional to the real system energy only.
	  Primary goal is speed, not accuracy.
	  \param magnetic if given, gets the sum of the squared currents (the magnetic part without MUE0)
	  */
	virtual double CalcFastEnergy(double* magnetic=NULL) const =0;

protected:
	Engine_Interface_Base(Operator_Base* base_op);

	Operator_Base* m_Op_Base;

	InterpolationType m_InterpolType;
};

#endif // ENGINE_INTERFACE_BASE_H
