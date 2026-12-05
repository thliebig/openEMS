/*
*	Copyright (C) 2026 Sean Mollet (sean@malmoset.com)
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

// Objective-C++ only: the Metal state of the backend

#ifndef METAL_INTERNAL_H
#define METAL_INTERNAL_H

#import <Metal/Metal.h>

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "gpu_backend_metal.h"
#include "FDTD/kernels/cell_update.h"

//! Grid size (number of mesh lines)
struct Metal_GridDim
{
	uint32_t nx, ny, nz;
};

//! Device, work stream and kernels, shared by the backends of all grids of a simulation (see NewSubGridBackend())
struct Metal_Context
{
	id<MTLDevice> device;
	id<MTLCommandQueue> queue;
	id<MTLCommandBuffer> cmd;
	id<MTLComputeCommandEncoder> enc;

	std::map<std::string, id<MTLComputePipelineState>> pipelines;
	id<MTLLibrary> library;   //!< all kernels, see Pipeline()

	//! the buffers the kernels reach through pointers in their arguments (the cell model, the device extensions):
	//! every encoder declares them resident (useResources), see Encoder()
	std::vector< id<MTLBuffer> > resources;
	//! the gpuAddress of every buffer of DeviceAlloc() and its buffer, for DeviceDownload()
	std::map<uint64_t, id<MTLBuffer>> addresses;

	//! The pipeline of kernel \a function, the kernels compiled at the first call (metal_cm_source.h, see FDTD/CMakeLists.txt)
	id<MTLComputePipelineState> Pipeline(const char* function);

	//! The encoder of the current batch, created on demand
	id<MTLComputeCommandEncoder> Encoder();

	//! Commit the current batch and wait for it to finish
	void Flush();

	//! Commit the current batch without waiting, returns its command buffer (nil if empty)
	id<MTLCommandBuffer> Commit();
};


//! State of one grid
/*!
  ARC owns the Metal objects below: they are released with the Impl, which the backend deletes.
  */
struct GPU_Backend_Metal::Impl
{
	std::shared_ptr<Metal_Context> ctx;   //!< shared with the sub-grid backends: one queue, so all grids run in order
	id<MTLDevice> device;

	Metal_GridDim dim;
	size_t numCells;    //!< nx*ny*nz, the field buffers hold 3*numCells values

	id<MTLBuffer> volt, curr;
	//! The main updates on the cell model (see Init()): per field the node index (16 or 32 bit) and the kernel arguments
	bool cm_index16 = true;
	id<MTLBuffer> cm_index[2];
	id<MTLBuffer> cm_state_buf[2];
	size_t cm_state_size[2] = {0, 0};
	unsigned int cm_slot_floats[2] = {0, 0};
	uint8_t cm_max_cf[2] = {0, 0};
	bool cm_has_disp = false;
	size_t base_mem_bytes = 0;
	CM_Field cm_field[2];

	struct WFTile
	{
		uint32_t xs, ys, zs;
		float mv0, mv1, mv2;
		float mi0, mi1, mi2;
	};
	struct WFBoxBlock
	{
		uint32_t x, y0, y1, z0, z1;
	};
	struct WFParams
	{
		uint32_t nx, ny, nz;
		uint32_t XC, num_tiles;
		uint32_t TZ, TY;
	};
	struct WFClassifyParams
	{
		uint32_t nx, ny, nz;
		uint32_t WZ, WY, XC;
		uint32_t nz_t, ny_t, nx_t;
	};
	struct WFCopyParams
	{
		uint32_t nx, ny, nz;
		uint32_t count;
		uint64_t v_ns, i_ns;
		uint32_t v_sf, i_sf;
		uint32_t has_vstate, has_istate;
	};
	struct Wavefront
	{
		unsigned int K = 0, TZ = 0, TY = 0, XC = 0;
		id<MTLBuffer> volt = nil;
		id<MTLBuffer> curr = nil;
		id<MTLBuffer> vstate = nil;
		id<MTLBuffer> istate = nil;
		float* vstate_ptr = NULL;
		float* istate_ptr = NULL;
		id<MTLBuffer> uniform_tiles = nil;
		id<MTLBuffer> stateless_tiles = nil;
		id<MTLBuffer> stateful_tiles = nil;
		uint32_t num_uniform = 0;
		uint32_t num_stateless = 0;
		uint32_t num_stateful = 0;
		uint8_t max_vf = 0;
		uint8_t max_if = 0;
		bool has_disp = false;
		std::vector<id<MTLBuffer>> pyr_v;
		std::vector<id<MTLBuffer>> pyr_i;
		std::vector<uint32_t> pyr_v_count;
		std::vector<uint32_t> pyr_i_count;
		id<MTLBuffer> pyr_copy = nil;
		uint32_t pyr_copy_count = 0;
	} wf;

	id<MTLBuffer> energy;           //!< per-line energy sums, see GPU_Backend_Metal::CalcFastEnergy()
	id<MTLBuffer> snap_volt, snap_curr;         //!< the field snapshot, see GPU_Backend_Metal::SnapshotFields()
	id<MTLCommandBuffer> snap_cmd;              //!< the command buffer copying it
	bool snap_failed;                           //!< not enough memory for the snapshots: the dumps read the fields


	id<MTLComputePipelineState> Pipeline(const char* function) {return ctx->Pipeline(function);}
	id<MTLComputeCommandEncoder> Encoder() {return ctx->Encoder();}
	void Flush() {ctx->Flush();}

	//! Buffer of \a bytes in shared storage (host and device see the same memory), initialized with \a data or zero
	id<MTLBuffer> NewBuffer(size_t bytes, const void* data=NULL);
	//! Non-throwing variant of NewBuffer() for optional optimizations; returns nil on OOM
	id<MTLBuffer> TryNewBuffer(size_t bytes, const void* data=NULL);
	//! NewBuffer() that the kernels reach through a pointer: resident in every encoder, its gpuAddress returned
	uint64_t NewResource(size_t bytes, const void* data=NULL);
	//! Register an existing buffer in ctx->resources and ctx->addresses
	uint64_t RegisterResource(id<MTLBuffer> buf);
	//! Remove \a buf from ctx->resources and ctx->addresses (caller must have flushed)
	void ReleaseResource(id<MTLBuffer> buf);

	//! Dispatch \a pso with one thread per (i,j,k), i fastest; the pipeline and its arguments must be set on Encoder()
	/*!
	  A dispatch sees the results of all previous dispatches (a barrier before it).
	  */
	void Dispatch(id<MTLComputePipelineState> pso, size_t ni, size_t nj=1, size_t nk=1);

};

#endif // METAL_INTERNAL_H
