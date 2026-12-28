/*
*	Additional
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

#include "engine_ext_lumpedRLC.h"
#include "operator_ext_lumpedRLC.h"

#include "FDTD/engine_sse.h"

Engine_Ext_LumpedRLC::Engine_Ext_LumpedRLC(Operator_Ext_LumpedRLC* op_ext_RLC) : Engine_Extension(op_ext_RLC)
{
	// Local pointer of the operator.
	m_Op_Ext_RLC = op_ext_RLC;
	m_Index.SetList(op_ext_RLC->RLC_count, op_ext_RLC->v_RLC_pos);

	v_Vdn		= new FDTD_FLOAT*[2];
	v_Il		= NULL;
	v_U			= NULL;
	v_X			= NULL;

	// No additional allocations are required if there are no actual lumped elements.
	if (!(m_Op_Ext_RLC->RLC_count))
		return;

	// Initialize ADE containers for currents and voltages
	v_Il		= new FDTD_FLOAT[m_Op_Ext_RLC->RLC_count];
	v_U			= new FDTD_FLOAT[m_Op_Ext_RLC->RLC_count];
	v_X			= new FDTD_FLOAT[m_Op_Ext_RLC->RLC_count];
	v_Vdn[0]	= new FDTD_FLOAT[m_Op_Ext_RLC->RLC_count];
	v_Vdn[1]	= new FDTD_FLOAT[m_Op_Ext_RLC->RLC_count];

	for (size_t posIdx = 0 ; posIdx < m_Op_Ext_RLC->RLC_count ; ++posIdx)
		v_Il[posIdx] = v_U[posIdx] = v_X[posIdx] = v_Vdn[0][posIdx] = v_Vdn[1][posIdx] = 0.0;

}

Engine_Ext_LumpedRLC::~Engine_Ext_LumpedRLC()
{
	// Only delete if values were allocated in the first place
	if (m_Op_Ext_RLC->RLC_count)
	{
		delete[] v_Il;
		delete[] v_U;
		delete[] v_X;

		delete[] v_Vdn[0];
		delete[] v_Vdn[1];
	}

	delete[] v_Vdn;

	v_Il	= NULL;
	v_U		= NULL;
	v_X		= NULL;

	v_Vdn	= NULL;

	m_Op_Ext_RLC = NULL;


}

void Engine_Ext_LumpedRLC::PrepareBoxes(const unsigned int numLines[3])
{
	m_Index.Build(numLines);
}

// The ring holds timesteps ts and ts-1 at [ts%2] and [(ts+1)%2]: independent of the calls, so the
// elements can run per box of a blocked plan.
void Engine_Ext_LumpedRLC::DoPreVoltageUpdatesImpl(unsigned int ts, const Engine_Box* box)
{
	if (!m_Op_Ext_RLC->RLC_count)
		return;
	const FDTD_FLOAT* Vd1 = v_Vdn[(ts+1)%2];

	// In pre-process, only update the parallel inductor current:
	m_Index.ForEach(box, [&](size_t pIdx) {
		v_Il[pIdx] += (m_Op_Ext_RLC->v_RLC_i2v[pIdx])*(m_Op_Ext_RLC->v_RLC_ilv[pIdx])*Vd1[pIdx];
	});
}

void Engine_Ext_LumpedRLC::DoPreVoltageUpdates()
{
	DoPreVoltageUpdatesImpl(m_Eng->GetNumberOfTimesteps(), NULL);
}

void Engine_Ext_LumpedRLC::DoPreVoltageUpdatesBox(const Engine_Box& box, unsigned int ts)
{
	DoPreVoltageUpdatesImpl(ts, &box);
}

template <typename EngType>
void Engine_Ext_LumpedRLC::Apply2VoltagesImpl(EngType* eng, unsigned int ts, const Engine_Box* box)
{
	if (!m_Op_Ext_RLC->RLC_count)
		return;

	unsigned int **pos = m_Op_Ext_RLC->v_RLC_pos;
	int *dir = m_Op_Ext_RLC->v_RLC_dir;
	FDTD_FLOAT* Vd0 = v_Vdn[ts%2];
	const FDTD_FLOAT* Vd1 = v_Vdn[(ts+1)%2];
	const Operator_Ext_LumpedRLC* op = m_Op_Ext_RLC;

	// Read engine calculated node voltage
	m_Index.ForEach(box, [&](size_t pIdx) {
		Vd0[pIdx] = eng->EngType::GetVolt(dir[pIdx],pos[0][pIdx],pos[1][pIdx],pos[2][pIdx]);
	});

	// Post process: Calculate node voltage with respect to the lumped RLC auxilliary quantities, U and X
	m_Index.ForEach(box, [&](size_t pIdx)
	{
		const FDTD_FLOAT share = op->v_RLC_share[pIdx];
		const FDTD_FLOAT V = Vd0[pIdx] - v_Il[pIdx];				// Addition for Parallel inductor
		const FDTD_FLOAT D = Vd1[pIdx] - 2*v_U[pIdx];
		const FDTD_FLOAT W = D + 2*v_X[pIdx];
		FDTD_FLOAT d, q;

		// Calculate updated node voltage, from the smaller one of the two shares
		if (share < 0)
		{
			q = -share*(V + W);
			d = q - 2*v_X[pIdx];
			Vd0[pIdx] = q - W;
		}
		else
		{
			Vd0[pIdx] = V - share*(V + W);
			d = Vd0[pIdx] + D;
			q = d + 2*v_X[pIdx];
		}

		// Update the series capacitor and inductor
		v_U[pIdx] += (op->v_RLC_uq[pIdx])*q;
		v_X[pIdx] += d - (op->v_RLC_xq[pIdx])*q;
	});

	// Update node voltage
	m_Index.ForEach(box, [&](size_t pIdx) {
		eng->EngType::SetVolt(dir[pIdx],pos[0][pIdx],pos[1][pIdx],pos[2][pIdx],Vd0[pIdx]);
	});
}

void Engine_Ext_LumpedRLC::Apply2Voltages()
{
	ENG_DISPATCH_ARGS(Apply2VoltagesImpl, m_Eng->GetNumberOfTimesteps(), (const Engine_Box*)NULL);
}

void Engine_Ext_LumpedRLC::Apply2VoltagesBox(const Engine_Box& box, unsigned int ts)
{
	ENG_DISPATCH_ARGS(Apply2VoltagesImpl, ts, &box);
}
