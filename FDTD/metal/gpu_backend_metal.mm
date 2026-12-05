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

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <unordered_map>

#include "metal_internal.h"
#include "metal_cm_source.h"
#include "FDTD/operator.h"
#include "FDTD/engine_plan.h"
#include "FDTD/gpu_cell_model.h"
#include "FDTD/kernels/ext_ops.h"

/***************************** Impl *****************************/

id<MTLComputePipelineState> Metal_Context::Pipeline(const char* function)
{
	std::map<std::string, id<MTLComputePipelineState>>::iterator it = pipelines.find(function);
	if (it!=pipelines.end())
		return it->second;

	@autoreleasepool
	{
		MTLCompileOptions* options = [MTLCompileOptions new];
		// keep IEEE float semantics, the engines must agree with the CPU
#if __MAC_OS_X_VERSION_MAX_ALLOWED >= 150000
		if (@available(macOS 15.0, *))
			options.mathMode = MTLMathModeSafe;
		else
#endif
		{
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
			options.fastMathEnabled = NO;
#pragma clang diagnostic pop
		}

		// all kernels in one library, compiled once
		NSError* error = nil;
		if (!library)
		{
			library = [device newLibraryWithSource:[NSString stringWithUTF8String:METAL_CM_SOURCE] options:options error:&error];
			if (!library)
				throw std::runtime_error(std::string("GPU_Backend_Metal: kernel compilation failed: ") + [[error localizedDescription] UTF8String]);
		}
		id<MTLFunction> fn = [library newFunctionWithName:[NSString stringWithUTF8String:function]];
		if (!fn)
			throw std::runtime_error(std::string("GPU_Backend_Metal: kernel not found: ") + function);
		id<MTLComputePipelineState> pso = [device newComputePipelineStateWithFunction:fn error:&error];
		if (!pso)
			throw std::runtime_error(std::string("GPU_Backend_Metal: pipeline creation failed: ") + [[error localizedDescription] UTF8String]);
		pipelines[function] = pso;
		return pso;
	}
}

id<MTLComputeCommandEncoder> Metal_Context::Encoder()
{
	if (enc)
		return enc;
	// command buffer and encoder are autoreleased: without a pool they would pile up for a run
	@autoreleasepool
	{
		cmd = [queue commandBuffer];
		// concurrent dispatch with explicit barriers, see GPU_Backend_Metal::Impl::Dispatch()
		enc = [cmd computeCommandEncoderWithDispatchType:MTLDispatchTypeConcurrent];
		// the buffers the kernels reach through pointers in their arguments, in one call
		if (!resources.empty())
		{
			std::vector<__unsafe_unretained id<MTLResource>> list(resources.begin(), resources.end());
			[enc useResources:list.data() count:list.size() usage:(MTLResourceUsageRead | MTLResourceUsageWrite)];
		}
	}
	return enc;
}

id<MTLCommandBuffer> Metal_Context::Commit()
{
	if (!cmd)
		return nil;
	id<MTLCommandBuffer> committed = cmd;
	@autoreleasepool
	{
		[enc endEncoding];
		[cmd commit];
		enc = nil;
		cmd = nil;
	}
	return committed;
}

void Metal_Context::Flush()
{
	if (!cmd)
		return;
	@autoreleasepool
	{
		[enc endEncoding];
		[cmd commit];
		[cmd waitUntilCompleted];
		// done with this batch either way: a failed one must not be ended or committed again
		const bool failed = (cmd.status==MTLCommandBufferStatusError);
		const std::string what = failed ? [[cmd.error localizedDescription] UTF8String] : "";
		enc = nil;
		cmd = nil;
		if (failed)
			throw std::runtime_error("GPU_Backend_Metal: command buffer failed: " + what);
	}
}

id<MTLBuffer> GPU_Backend_Metal::Impl::TryNewBuffer(size_t bytes, const void* data)
{
	id<MTLBuffer> buf = [device newBufferWithLength:std::max(bytes, (size_t)4) options:MTLResourceStorageModeShared];
	if (!buf)
		return nil;
	std::memset([buf contents], 0, [buf length]);
	if (data && bytes)
		std::memcpy([buf contents], data, bytes);
	return buf;
}

id<MTLBuffer> GPU_Backend_Metal::Impl::NewBuffer(size_t bytes, const void* data)
{
	// shared storage: the host and the kernels work on the same pages, so the fields never
	// have to be transferred. Metal rejects a zero length buffer, empty arrays get the minimum.
	id<MTLBuffer> buf = TryNewBuffer(bytes, data);
	if (!buf)
		throw std::runtime_error("GPU_Backend_Metal: buffer allocation failed");
	return buf;
}

static_assert(sizeof(GPU_Backend_Metal::Impl::WFTile) == 36, "WF_Tile MSL layout mismatch");
static_assert(sizeof(GPU_Backend_Metal::Impl::WFBoxBlock) == 20, "WF_BoxBlock MSL layout mismatch");
static_assert(sizeof(GPU_Backend_Metal::Impl::WFParams) == 28, "WF_Params MSL layout mismatch");
static_assert(sizeof(GPU_Backend_Metal::Impl::WFClassifyParams) == 36, "WF_ClassifyParams MSL layout mismatch");
static_assert(sizeof(GPU_Backend_Metal::Impl::WFCopyParams) == 48, "WF_CopyParams MSL layout mismatch");

uint64_t GPU_Backend_Metal::Impl::RegisterResource(id<MTLBuffer> buf)
{
	ctx->resources.push_back(buf);
	if (ctx->enc)   // an encoder already open declares it too
		[ctx->enc useResource:buf usage:(MTLResourceUsageRead | MTLResourceUsageWrite)];
	uint64_t address = 0;
	if (@available(macOS 13.0, *))
		address = buf.gpuAddress;
	ctx->addresses[address] = buf;
	return address;
}

uint64_t GPU_Backend_Metal::Impl::NewResource(size_t bytes, const void* data)
{
	return RegisterResource(NewBuffer(bytes, data));
}

void GPU_Backend_Metal::Impl::ReleaseResource(id<MTLBuffer> buf)
{
	if (!buf)
		return;
	ctx->resources.erase(std::remove(ctx->resources.begin(), ctx->resources.end(), buf), ctx->resources.end());
	if (@available(macOS 13.0, *))
		ctx->addresses.erase(buf.gpuAddress);
}

void GPU_Backend_Metal::Impl::Dispatch(id<MTLComputePipelineState> pso, size_t ni, size_t nj, size_t nk)
{
	if (ni==0 || nj==0 || nk==0)
		return;
	id<MTLComputeCommandEncoder> enc = Encoder();
	[enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
	// wide in the first dimension: the callers pass z first, which is contiguous in ArrayNIJK
	NSUInteger w = pso.threadExecutionWidth;
	NSUInteger h = std::max<NSUInteger>(1, std::min<NSUInteger>(4, pso.maxTotalThreadsPerThreadgroup / w));
	MTLSize size = (nj>1) ? MTLSizeMake(w, h, 1) : MTLSizeMake(std::min<NSUInteger>(pso.maxTotalThreadsPerThreadgroup, 256), 1, 1);
	[enc dispatchThreads:MTLSizeMake(ni, nj, nk) threadsPerThreadgroup:size];
}

/***************************** GPU_Backend_Metal *****************************/

namespace
{
int MetalDeviceCount()
{
	@autoreleasepool
	{
		return MTLCreateSystemDefaultDevice() ? 1 : 0;
	}
}

bool MetalDeviceInfo(int n, GPU_DeviceInfo* info)
{
	@autoreleasepool
	{
		id<MTLDevice> device = MTLCreateSystemDefaultDevice();
		if ((n!=0) || !device)
			return false;
		snprintf(info->name, sizeof(info->name), "%s", [[device name] UTF8String]);
		info->memory = [device recommendedMaxWorkingSetSize];
		info->integrated = [device hasUnifiedMemory];
		return true;
	}
}

GPU_Backend* NewMetalBackend(int n)
{
	return n==0 ? GPU_Backend_Metal::New() : NULL;
}
}

const GPU_Plugin* GPU_Backend_Metal::Plugin()
{
	// built into libopenEMS, never loaded as a plugin: no build id to check
	static const GPU_Plugin plugin = {"", "metal", MetalDeviceCount, MetalDeviceInfo, NewMetalBackend};
	return &plugin;
}

GPU_Backend_Metal* GPU_Backend_Metal::New()
{
	id<MTLDevice> device = MTLCreateSystemDefaultDevice();
	if (!device)
		return NULL;
	Impl* impl = new Impl();
	impl->ctx = std::make_shared<Metal_Context>();
	impl->ctx->device = device;
	impl->ctx->queue = [device newCommandQueue];
	impl->device = device;
	impl->numCells = 0;
	return new GPU_Backend_Metal(impl);
}

GPU_Backend* GPU_Backend_Metal::NewSubGridBackend()
{
	Impl* impl = new Impl();
	impl->ctx = d->ctx;
	impl->device = d->device;
	impl->numCells = 0;
	return new GPU_Backend_Metal(impl);
}

GPU_Backend_Metal::GPU_Backend_Metal(Impl* impl)
{
	d = impl;
}

GPU_Backend_Metal::~GPU_Backend_Metal()
{
	// run out the encoded batch: its encoder must be ended, and the device must be done
	// before ARC releases the buffers; a device error was reported already, do not throw here
	try
	{
		ReleaseWavefront();
		d->Flush();
	}
	catch (const std::exception& e)
	{
		std::cerr << e.what() << std::endl;
	}
	delete d;
}

std::string GPU_Backend_Metal::GetName() const
{
	return std::string("Metal (") + [[d->device name] UTF8String] + ")";
}

size_t GPU_Backend_Metal::SharedMemBytes() const
{
	return (size_t)[d->device maxThreadgroupMemoryLength];
}

static void Metal_HostScanState(const GPU_CellModel::Field& src, uint8_t& max_cf, bool& has_disp)
{
	uint8_t m = 0;
	for (const CM_Combo& cb : src.combos)
	{
		if (!(cb.state & CM_STATE))
			continue;
		for (int n=0; n<3; ++n)
		{
			const uint8_t cls = cb.cls[n];
			if ((cls==CM_UPML) || (cls==CM_UPML_PROFILE))
			{
				if (m<1u) m = 1u;
			}
			else if (cls==CM_DISP)
			{
				has_disp = true;
				const CM_Comp& c = cb.c[n];
				unsigned int f = c.nd;
				const CM_Pole* P = src.poles.data() + c.p0;
				for (unsigned int p=0; p<c.nl; ++p)
					f += (P[p].k_lor!=0.0f) ? 2u : 1u;
				if (f>m) m = (uint8_t)std::min(f, 255u);
			}
		}
	}
	max_cf = m;
}

bool GPU_Backend_Metal::Init(const Operator* op, const GPU_CellModel& m)
{
	// the kernels reach the model through the gpuAddress of its buffers
	if (@available(macOS 13.0, *)) {}
	else
	{
		std::cerr << "GPU_Backend_Metal::Init: Error: the Metal backend needs macOS 13 or newer" << std::endl;
		return false;
	}
	unsigned int numLines[3];
	for (int n=0; n<3; ++n)
		numLines[n] = op->GetNumberOfLines(n, true);
	if ((m.numLines[0]!=numLines[0]) || (m.numLines[1]!=numLines[1]) || (m.numLines[2]!=numLines[2]))
		return false;
	d->dim.nx = numLines[0];
	d->dim.ny = numLines[1];
	d->dim.nz = numLines[2];
	d->numCells = (size_t)numLines[0]*numLines[1]*numLines[2];

	// the fields: bound to the main kernels, reached through pointers by the extensions
	const size_t bytes = 3*d->numCells*sizeof(float);
	d->volt = d->NewBuffer(bytes);
	d->curr = d->NewBuffer(bytes);
	for (id<MTLBuffer> f : {d->volt, d->curr})
	{
		d->ctx->resources.push_back(f);
		if (@available(macOS 13.0, *))
			d->ctx->addresses[f.gpuAddress] = f;
	}

	d->cm_index16 = m.Index16();
	d->cm_has_disp = false;
	size_t total = 0;
	for (int f=0; f<2; ++f)
	{
		const GPU_CellModel::Field& src = m.field[f];
		Metal_HostScanState(src, d->cm_max_cf[f], d->cm_has_disp);
		CM_Field& F = d->cm_field[f];
		std::memset(&F, 0, sizeof(F));
		if (d->cm_index16)
		{
			// converted straight into the shared buffer, no host copy of the whole index
			d->cm_index[f] = d->NewBuffer(src.index.size()*sizeof(uint16_t));
			std::copy(src.index.begin(), src.index.end(), static_cast<uint16_t*>([d->cm_index[f] contents]));
		}
		else
			d->cm_index[f] = d->NewBuffer(src.index.size()*sizeof(uint32_t), src.index.data());
		auto res = [&](const auto& v) {total += v.size()*sizeof(v[0]); return d->NewResource(v.size()*sizeof(v[0]), v.empty() ? NULL : v.data());};
		F.combos = (const CM_Combo*)res(src.combos);
		F.slot = (const uint32_t*)res(src.slot);
		F.numSlots = src.numSlots;
		d->cm_state_size[f] = src.numSlots*src.slotFloats;
		d->cm_slot_floats[f] = src.slotFloats;
		d->cm_state_buf[f] = d->NewBuffer(d->cm_state_size[f]*sizeof(float));   // zero
		F.state = (float*)d->RegisterResource(d->cm_state_buf[f]);
		total += d->cm_state_size[f]*sizeof(float);
		F.poles = (const CM_Pole*)res(src.poles);
		for (int q=0; q<5; ++q)
			F.profile[q] = (const float*)res(src.profile[q]);
		for (int n=0; n<3; ++n)
		{
			F.gxy[n] = (const float*)res(src.gxy[n]);
			F.gz[n] = (const float*)res(src.gz[n]);
		}
		if (g_settings.GetVerboseLevel()>0)
			std::cout << "GPU_Backend_Metal: cell model, " << (f ? "currents" : "voltages") << ": " << src.combos.size() << " combinations, "
			          << src.numSlots << " state slots of " << src.slotFloats << " floats, " << src.poles.size() << " poles" << std::endl;
	}
	d->base_mem_bytes = 2*bytes + total + 2*d->numCells*(d->cm_index16 ? 2 : 4);
	if (g_settings.GetVerboseLevel()>0)
		std::cout << "GPU_Backend_Metal: cell model on the device, " << (total + 2*d->numCells*(d->cm_index16 ? 2 : 4))/1048576
		          << " MiB, " << (d->cm_index16 ? 16 : 32) << " bit node index" << std::endl;

	// compile the kernels now, not in the first timestep
	d->Pipeline(d->cm_index16 ? "cm_voltages16" : "cm_voltages32");
	d->Pipeline(d->cm_index16 ? "cm_currents16" : "cm_currents32");
	return true;
}

void GPU_Backend_Metal::Update(bool voltages, const Engine_Box& box)
{
	CM_Box b;
	if (!GPU_UpdateBox(box, d->dim.nx, d->dim.ny, d->dim.nz, b))
		return;
	const char* name = voltages ? (d->cm_index16 ? "cm_voltages16" : "cm_voltages32") : (d->cm_index16 ? "cm_currents16" : "cm_currents32");
	id<MTLComputePipelineState> pso = d->Pipeline(name);
	id<MTLComputeCommandEncoder> enc = d->Encoder();
	[enc setComputePipelineState:pso];
	[enc setBuffer:(voltages ? d->volt : d->curr) offset:0 atIndex:0];
	[enc setBuffer:(voltages ? d->curr : d->volt) offset:0 atIndex:1];
	[enc setBuffer:d->cm_index[voltages ? 0 : 1] offset:0 atIndex:2];
	[enc setBytes:&d->cm_field[voltages ? 0 : 1] length:sizeof(CM_Field) atIndex:3];
	const uint32_t grid[3] = {d->dim.nx, d->dim.ny, d->dim.nz};   // CM_Grid
	[enc setBytes:grid length:sizeof(grid) atIndex:4];
	[enc setBytes:&b length:sizeof(CM_Box) atIndex:5];
	d->Dispatch(pso, b.z1-b.z0, b.y1-b.y0, b.x1-b.x0);
}

void GPU_Backend_Metal::UpdateVoltages(const Engine_Box& box) {Update(true, box);}
void GPU_Backend_Metal::UpdateCurrents(const Engine_Box& box) {Update(false, box);}

static size_t MetalWF2SharedBytes(unsigned int TZ, unsigned int TY)
{
	const unsigned int s0 = ((TZ & 31u)==0u) ? (TZ + 1u) : TZ;
	const unsigned int sI_st = (((TZ - 1u) & 31u)==0u) ? TZ : (TZ - 1u);
	const unsigned int s1 = (((TZ - 2u) & 31u)==0u) ? (TZ - 1u) : (TZ - 2u);
	const size_t bytes = (size_t)3u*(TY*s0 + (TY - 1u)*sI_st + (TY - 2u)*s1)*sizeof(float);
	// Metal requires setThreadgroupMemoryLength: to be a multiple of 16 bytes
	return (bytes + 15u) & ~size_t(15);
}

static std::vector<GPU_Backend_Metal::Impl::WFBoxBlock> MetalBuildBoxBlocks(const std::vector<Engine_Box>& boxes, unsigned int nx, unsigned int ny, unsigned int nz)
{
	std::vector<GPU_Backend_Metal::Impl::WFBoxBlock> out;
	for (const Engine_Box& eb : boxes)
	{
		CM_Box b;
		if (!GPU_UpdateBox(eb, nx, ny, nz, b))
			continue;
		for (uint32_t x=b.x0; x<b.x1; ++x)
			for (uint32_t y0=b.y0; y0<b.y1; y0+=8u)
				for (uint32_t z0=b.z0; z0<b.z1; z0+=32u)
					out.push_back({x, y0, std::min(y0 + 8u, b.y1), z0, std::min(z0 + 32u, b.z1)});
	}
	return out;
}

static const char* MetalWF2StatefulKernelName(bool index16, bool has_disp, uint8_t max_vf, uint8_t max_if)
{
	if (!has_disp && (max_vf==1) && (max_if==1))
		return index16 ? "cm_wf2_upml16" : "cm_wf2_upml32";
	if ((max_vf==1) && (max_if==1))
		return index16 ? "cm_wf2_disp1_16" : "cm_wf2_disp1_32";
	if ((max_vf==2) && (max_if==0))
		return index16 ? "cm_wf2_disp2v_16" : "cm_wf2_disp2v_32";
	return index16 ? "cm_wf2_disp2vi_16" : "cm_wf2_disp2vi_32";
}

bool GPU_Backend_Metal::PrepareWavefront(const GPU_WavefrontPlan& plan)
{
	Impl::Wavefront& w = d->wf;
	ReleaseWavefront();
	if ((plan.k!=1) && (plan.k!=2))
		return false;
	if ((plan.k==2) && ((d->cm_max_cf[0]>2u) || (d->cm_max_cf[1]>2u)))
	{
		if (g_settings.GetVerboseLevel()>0)
			std::cout << "GPU_Backend_Metal: no wavefront K=2: multi-pole dispersive component needs "
			          << (unsigned int)std::max(d->cm_max_cf[0], d->cm_max_cf[1]) << " state floats (>2)" << std::endl;
		return false;
	}
	uint8_t norm_vf = d->cm_max_cf[0], norm_if = d->cm_max_cf[1];
	if ((norm_vf>0) || (norm_if>0))
	{
		if ((norm_vf<=1) && (norm_if<=1))      { norm_vf = 1; norm_if = 1; }
		else if ((norm_vf<=2) && (norm_if==0)) { norm_vf = 2; norm_if = 0; }
		else                                   { norm_vf = 2; norm_if = 2; }
	}
	const bool has_state = (norm_vf>0) || (norm_if>0);
	const bool heavy_state = (norm_vf>=2) || (norm_if>=2);
	const size_t smem_limit = SharedMemBytes() ? SharedMemBytes() : (size_t)32*1024;
	// Metal exposes no public GPU core-count API; default to 16 for balanced tile occupancy
	const unsigned int cu = ComputeUnits() ? ComputeUnits() : 16u;
	int split_mode = -1;
	if (plan.k==2)
	{
		if (const char* env = getenv("OPENEMS_GPU_WAVEFRONT_SPLIT"))
		{
			if (env[0]!='\0')
			{
				if (std::string(env)=="0")
					split_mode = 0;
				else if (std::string(env)=="1")
					split_mode = 1;
				else
					throw std::invalid_argument("GPU_Backend_Metal: OPENEMS_GPU_WAVEFRONT_SPLIT must be 0 or 1");
			}
		}
	}

	auto pso_max_threads = [&](const char* fn) -> unsigned int {
		id<MTLComputePipelineState> pso = d->Pipeline(fn);
		return (unsigned int)[pso maxTotalThreadsPerThreadgroup];
	};
	if (pso_max_threads(d->cm_index16 ? "cm_wf1_fused16" : "cm_wf1_fused32") < 32u*8u)
		return false;
	if ((plan.k==2) && (pso_max_threads(d->cm_index16 ? "cm_wf2_classify16" : "cm_wf2_classify32") < 256u))
		return false;
	if (!plan.pyramids.empty() || !plan.extraVolt0.empty())
	{
		if (pso_max_threads(d->cm_index16 ? "cm_voltages_boxes16" : "cm_voltages_boxes32") < 32u*8u)
			return false;
	}
	if (!plan.pyramids.empty())
	{
		if ((pso_max_threads(d->cm_index16 ? "cm_currents_boxes16" : "cm_currents_boxes32") < 32u*8u) ||
		    (pso_max_threads("cm_copy_boxes") < 32u*8u))
			return false;
	}

	w.K = plan.k;
	w.max_vf = norm_vf;
	w.max_if = norm_if;
	w.has_disp = d->cm_has_disp;
	if (plan.k==1)
	{
		w.TZ = 32;
		w.TY = 8;
		w.XC = 8;
		if ((((size_t)3u*w.TY*w.TZ*sizeof(float) + 15u) & ~size_t(15)) > smem_limit)
		{
			ReleaseWavefront();
			return false;
		}
	}
	else
	{
		// Query K=2 pipeline threadgroup limits upfront so w.TY and w.XC clamp cleanly before allocation/classification
		unsigned int max_th = std::min(
			pso_max_threads(d->cm_index16 ? "cm_wf2_uniform16" : "cm_wf2_uniform32"),
			pso_max_threads(d->cm_index16 ? "cm_wf2_stateless16" : "cm_wf2_stateless32"));
		if (has_state)
			max_th = std::min(max_th, pso_max_threads(MetalWF2StatefulKernelName(d->cm_index16, w.has_disp, norm_vf, norm_if)));
		w.TZ = 32;
		// 32x14 (14.3 KiB) fits 2 threadgroups in Metal's 32 KiB threadgroup memory limit; 32x12 for 2-float dispersive
		w.TY = heavy_state ? 12u : ((smem_limit <= 32768u || has_state) ? 14u : 16u);
		w.XC = 25;
		const char* env = getenv("OPENEMS_GPU_WAVEFRONT_TILE");
		if (env && (env[0]!='\0'))
		{
			unsigned int v[3] = {0, 0, 0};
			int consumed = 0;
			if ((sscanf(env, "%u:%u:%u%n", &v[0], &v[1], &v[2], &consumed)!=3) || (env[consumed]!='\0') || (v[0]<4) || (v[1]<4) || (v[0]*v[1]>512) || (v[2]<1))
				throw std::invalid_argument("GPU_Backend_Metal: OPENEMS_GPU_WAVEFRONT_TILE must be TZ:TY:XC (TZ,TY>=4, TZ*TY<=512, XC>=1)");
			w.TZ = v[0];
			w.TY = v[1];
			w.XC = v[2];
		}
		else
		{
			if (w.TZ*w.TY > max_th)
				w.TY = max_th / w.TZ;
			while ((w.TY>=4u) && (MetalWF2SharedBytes(w.TZ, w.TY) > smem_limit))
				--w.TY;
			if (w.TY>=4u)
			{
				const unsigned int nz_t = (d->dim.nz + (w.TZ - 3u) - 1u)/(w.TZ - 3u);
				const unsigned int ny_t = (d->dim.ny + (w.TY - 3u) - 1u)/(w.TY - 3u);
				const unsigned int yz_t = nz_t*ny_t;
				const unsigned int target_nx = std::max(1u, (16u*cu + yz_t - 1u)/yz_t);
				const unsigned int min_nx = (d->dim.nx + 28u - 1u)/28u;
				const unsigned int max_nx = std::max(1u, d->dim.nx/8u);
				unsigned int nx_t = std::min(max_nx, std::max(target_nx, min_nx));
				w.XC = (d->dim.nx + nx_t - 1u)/nx_t;
				if ((d->dim.nx > w.XC) && ((d->dim.nx % w.XC)!=0u) && ((d->dim.nx % w.XC) < w.XC/2u))
				{
					nx_t = std::max(1u, d->dim.nx/w.XC);
					w.XC = (d->dim.nx + nx_t - 1u)/nx_t;
				}
			}
		}
		if ((w.TY<4u) || (w.TZ*w.TY > max_th) || (MetalWF2SharedBytes(w.TZ, w.TY) > smem_limit))
		{
			if (g_settings.GetVerboseLevel()>0)
				std::cout << "GPU_Backend_Metal: no wavefront K=2: tile " << w.TZ << "x" << w.TY
				          << " exceeds limit (" << max_th << " threads, " << smem_limit << " B smem)" << std::endl;
			ReleaseWavefront();
			return false;
		}
	}

	const size_t field_bytes = 3*d->numCells*sizeof(float);
	const size_t need = 2*field_bytes + (d->cm_state_size[0] + d->cm_state_size[1])*sizeof(float);
	const size_t rec = (size_t)[d->device recommendedMaxWorkingSetSize];
	if ((rec>0) && (d->base_mem_bytes + need > (rec*3)/4))
	{
		ReleaseWavefront();
		return false;
	}
	w.volt = d->TryNewBuffer(field_bytes);
	w.curr = w.volt ? d->TryNewBuffer(field_bytes) : nil;
	if (w.curr && (d->cm_state_size[0]>0))
		w.vstate = d->TryNewBuffer(d->cm_state_size[0]*sizeof(float));
	if (w.curr && (d->cm_state_size[1]>0))
		w.istate = d->TryNewBuffer(d->cm_state_size[1]*sizeof(float));
	if (!w.curr || ((d->cm_state_size[0]>0) && !w.vstate) || ((d->cm_state_size[1]>0) && !w.istate))
	{
		ReleaseWavefront();
		return false;
	}
	d->RegisterResource(w.volt);
	d->RegisterResource(w.curr);
	if (w.vstate)
		w.vstate_ptr = (float*)d->RegisterResource(w.vstate);
	if (w.istate)
		w.istate_ptr = (float*)d->RegisterResource(w.istate);

	uint32_t total_tiles = 0;
	unsigned int WZ = 0, WY = 0;
	if (plan.k==2)
	{
		WZ = w.TZ - 3u;
		WY = w.TY - 3u;
		const unsigned int nz_t = (d->dim.nz + WZ - 1u)/WZ;
		const unsigned int ny_t = (d->dim.ny + WY - 1u)/WY;
		const unsigned int nx_t = (d->dim.nx + w.XC - 1u)/w.XC;
		total_tiles = nx_t*ny_t*nz_t;

		id<MTLBuffer> cls_buf = d->TryNewBuffer(total_tiles*sizeof(uint8_t));
		id<MTLBuffer> all_buf = cls_buf ? d->TryNewBuffer(total_tiles*sizeof(Impl::WFTile)) : nil;
		if (!all_buf)
		{
			ReleaseWavefront();
			return false;
		}
		Impl::WFClassifyParams cp = { d->dim.nx, d->dim.ny, d->dim.nz, WZ, WY, w.XC, nz_t, ny_t, nx_t };
		id<MTLComputePipelineState> pso_cls = d->Pipeline(d->cm_index16 ? "cm_wf2_classify16" : "cm_wf2_classify32");
		id<MTLComputeCommandEncoder> enc = d->Encoder();
		[enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
		[enc setComputePipelineState:pso_cls];
		[enc setBuffer:d->cm_index[0] offset:0 atIndex:0];
		[enc setBuffer:d->cm_index[1] offset:0 atIndex:1];
		[enc setBytes:&d->cm_field[0] length:sizeof(CM_Field) atIndex:2];
		[enc setBytes:&d->cm_field[1] length:sizeof(CM_Field) atIndex:3];
		[enc setBytes:&cp length:sizeof(cp) atIndex:4];
		[enc setBuffer:cls_buf offset:0 atIndex:5];
		[enc setBuffer:all_buf offset:0 atIndex:6];
		[enc dispatchThreadgroups:MTLSizeMake(total_tiles, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
		d->Flush();

		const uint8_t* h_cls = static_cast<const uint8_t*>([cls_buf contents]);
		const Impl::WFTile* h_all = static_cast<const Impl::WFTile*>([all_buf contents]);
		uint32_t n_unif_raw = 0, n_stat_raw = 0, n_state_raw = 0;
		for (uint32_t i=0; i<total_tiles; ++i)
		{
			if (h_cls[i]==0) ++n_unif_raw;
			else if (h_cls[i]==1) ++n_stat_raw;
			else ++n_state_raw;
		}
		const uint32_t min_blk = 2u*cu;
		std::vector<Impl::WFTile> unif, stat, state;
		if (n_state_raw>0)
		{
			const bool split_unif = (split_mode==1) ? (n_unif_raw>0)
			                      : ((split_mode!=0) && (n_unif_raw>=min_blk) && (n_unif_raw*10u>=total_tiles));
			const uint32_t n_stat_eff = n_stat_raw + (split_unif ? 0u : n_unif_raw);
			const bool split_stat = (split_mode==1) ? (n_stat_eff>0)
			                      : ((split_mode!=0) && (n_stat_eff>=min_blk) && (n_stat_eff*10u>=total_tiles));
			for (uint32_t i=0; i<total_tiles; ++i)
			{
				if ((h_cls[i]==0) && split_unif)
					unif.push_back(h_all[i]);
				else if ((h_cls[i]!=2) && split_stat)
					stat.push_back(h_all[i]);
				else
					state.push_back(h_all[i]);
			}
		}
		else
		{
			const bool split_unif = (split_mode==1) ? (n_unif_raw>0)
			                      : ((split_mode!=0) && (n_unif_raw>0) && (n_stat_raw>0) && (n_unif_raw>=min_blk) && (n_stat_raw>=min_blk) && (n_unif_raw*5u>=total_tiles));
			for (uint32_t i=0; i<total_tiles; ++i)
				((split_unif && (h_cls[i]==0)) ? unif : stat).push_back(h_all[i]);
		}
		if (!unif.empty())
		{
			w.uniform_tiles = d->TryNewBuffer(unif.size()*sizeof(Impl::WFTile), unif.data());
			if (!w.uniform_tiles) { ReleaseWavefront(); return false; }
			w.num_uniform = (uint32_t)unif.size();
		}
		if (!stat.empty())
		{
			w.stateless_tiles = d->TryNewBuffer(stat.size()*sizeof(Impl::WFTile), stat.data());
			if (!w.stateless_tiles) { ReleaseWavefront(); return false; }
			w.num_stateless = (uint32_t)stat.size();
		}
		if (!state.empty())
		{
			w.stateful_tiles = d->TryNewBuffer(state.size()*sizeof(Impl::WFTile), state.data());
			if (!w.stateful_tiles) { ReleaseWavefront(); return false; }
			w.num_stateful = (uint32_t)state.size();
		}
	}

	w.pyr_v.assign(w.K, nil);
	w.pyr_i.assign(w.K, nil);
	w.pyr_v_count.assign(w.K, 0);
	w.pyr_i_count.assign(w.K, 0);
	if (!plan.pyramids.empty() || !plan.extraVolt0.empty())
	{
		const unsigned int lim[3] = {d->dim.nx, d->dim.ny, d->dim.nz};
		for (unsigned int t=0; t<w.K; ++t)
		{
			std::vector<Engine_Box> bv_list, bi_list;
			bv_list.reserve(plan.pyramids.size() + ((t==0) ? plan.extraVolt0.size() : 0));
			bi_list.reserve(plan.pyramids.size());
			for (const Engine_Box& core : plan.pyramids)
			{
				const Engine_Box bv = Engine_WavefrontPlan::SubstepBox(core, lim, w.K, t, false);
				const Engine_Box bi = Engine_WavefrontPlan::SubstepBox(core, lim, w.K, t, true);
				if (!bv.Empty()) bv_list.push_back(bv);
				if (!bi.Empty()) bi_list.push_back(bi);
			}
			if ((t==0) && !plan.extraVolt0.empty())
				bv_list.insert(bv_list.end(), plan.extraVolt0.begin(), plan.extraVolt0.end());
			std::vector<Impl::WFBoxBlock> vb = MetalBuildBoxBlocks(bv_list, d->dim.nx, d->dim.ny, d->dim.nz);
			std::vector<Impl::WFBoxBlock> ib = MetalBuildBoxBlocks(bi_list, d->dim.nx, d->dim.ny, d->dim.nz);
			if (!vb.empty())
			{
				w.pyr_v[t] = d->TryNewBuffer(vb.size()*sizeof(Impl::WFBoxBlock), vb.data());
				if (!w.pyr_v[t]) { ReleaseWavefront(); return false; }
				w.pyr_v_count[t] = (uint32_t)vb.size();
			}
			if (!ib.empty())
			{
				w.pyr_i[t] = d->TryNewBuffer(ib.size()*sizeof(Impl::WFBoxBlock), ib.data());
				if (!w.pyr_i[t]) { ReleaseWavefront(); return false; }
				w.pyr_i_count[t] = (uint32_t)ib.size();
			}
		}
		if (!plan.pyramids.empty())
		{
			std::vector<Impl::WFBoxBlock> cb = MetalBuildBoxBlocks(plan.pyramids, d->dim.nx, d->dim.ny, d->dim.nz);
			if (!cb.empty())
			{
				w.pyr_copy = d->TryNewBuffer(cb.size()*sizeof(Impl::WFBoxBlock), cb.data());
				if (!w.pyr_copy) { ReleaseWavefront(); return false; }
				w.pyr_copy_count = (uint32_t)cb.size();
			}
		}
	}
	if (g_settings.GetVerboseLevel()>0)
	{
		if (plan.k==1)
			std::cout << "GPU_Backend_Metal: wavefront K=1, block 32x8 (owned 31x7x8)" << std::endl;
		else
			std::cout << "GPU_Backend_Metal: wavefront K=2, block " << w.TZ << "x" << w.TY << " (owned " << WZ << "x" << WY << "x" << w.XC
			          << "), " << total_tiles << " tiles (" << w.num_uniform << " unif + " << w.num_stateless << " stat + " << w.num_stateful << " state), state=("
			          << (int)w.max_vf << "," << (int)w.max_if << (w.has_disp ? ",disp" : "") << "), "
			          << MetalWF2SharedBytes(w.TZ, w.TY) << " B smem" << std::endl;
	}
	return true;
}

void GPU_Backend_Metal::ReleaseWavefront()
{
	Impl::Wavefront& w = d->wf;
	if (w.volt || w.curr || w.vstate || w.istate || w.uniform_tiles || w.stateless_tiles || w.stateful_tiles || w.pyr_copy || !w.pyr_v.empty() || !w.pyr_i.empty())
		d->Flush();
	d->ReleaseResource(w.volt);
	d->ReleaseResource(w.curr);
	d->ReleaseResource(w.vstate);
	d->ReleaseResource(w.istate);
	w = Impl::Wavefront();
}

void GPU_Backend_Metal::WavefrontStep(unsigned int k)
{
	Impl::Wavefront& w = d->wf;
	id<MTLComputeCommandEncoder> enc = d->Encoder();
	Impl::WFParams P;
	P.nx = d->dim.nx; P.ny = d->dim.ny; P.nz = d->dim.nz;
	if (k==1)
	{
		P.TZ = 32; P.TY = 8; P.XC = 8; P.num_tiles = 0;
		id<MTLComputePipelineState> pso = d->Pipeline(d->cm_index16 ? "cm_wf1_fused16" : "cm_wf1_fused32");
		[enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
		[enc setComputePipelineState:pso];
		[enc setBuffer:d->volt offset:0 atIndex:0];
		[enc setBuffer:d->curr offset:0 atIndex:1];
		[enc setBuffer:w.volt offset:0 atIndex:2];
		[enc setBuffer:w.curr offset:0 atIndex:3];
		[enc setBuffer:d->cm_index[0] offset:0 atIndex:4];
		[enc setBuffer:d->cm_index[1] offset:0 atIndex:5];
		[enc setBytes:&d->cm_field[0] length:sizeof(CM_Field) atIndex:6];
		[enc setBytes:&d->cm_field[1] length:sizeof(CM_Field) atIndex:7];
		[enc setBuffer:(w.vstate ? w.vstate : d->cm_state_buf[0]) offset:0 atIndex:8];
		[enc setBuffer:(w.istate ? w.istate : d->cm_state_buf[1]) offset:0 atIndex:9];
		[enc setBytes:&P length:sizeof(P) atIndex:10];
		[enc setThreadgroupMemoryLength:(((size_t)3u*P.TY*P.TZ*sizeof(float) + 15u) & ~size_t(15)) atIndex:0];
		MTLSize grid = MTLSizeMake((P.nz + P.TZ - 2u)/(P.TZ - 1u), (P.ny + P.TY - 2u)/(P.TY - 1u), (P.nx + P.XC - 1u)/P.XC);
		[enc dispatchThreadgroups:grid threadsPerThreadgroup:MTLSizeMake(P.TZ, P.TY, 1)];
		return;
	}
	P.TZ = w.TZ; P.TY = w.TY; P.XC = w.XC;
	const size_t smem = MetalWF2SharedBytes(w.TZ, w.TY);
	// One barrier before the three disjoint tile-bucket dispatches so MTLDispatchTypeConcurrent overlaps them
	if ((w.num_uniform>0) || (w.num_stateless>0) || (w.num_stateful>0))
		[enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
	if (w.num_uniform>0)
	{
		P.num_tiles = w.num_uniform;
		id<MTLComputePipelineState> pso = d->Pipeline(d->cm_index16 ? "cm_wf2_uniform16" : "cm_wf2_uniform32");
		[enc setComputePipelineState:pso];
		[enc setBuffer:d->volt offset:0 atIndex:0];
		[enc setBuffer:d->curr offset:0 atIndex:1];
		[enc setBuffer:w.volt offset:0 atIndex:2];
		[enc setBuffer:w.curr offset:0 atIndex:3];
		[enc setBuffer:d->cm_index[0] offset:0 atIndex:4];
		[enc setBuffer:d->cm_index[1] offset:0 atIndex:5];
		[enc setBytes:&d->cm_field[0] length:sizeof(CM_Field) atIndex:6];
		[enc setBytes:&d->cm_field[1] length:sizeof(CM_Field) atIndex:7];
		[enc setBytes:&P length:sizeof(P) atIndex:8];
		[enc setBuffer:w.uniform_tiles offset:0 atIndex:9];
		[enc setThreadgroupMemoryLength:smem atIndex:0];
		[enc dispatchThreadgroups:MTLSizeMake(w.num_uniform, 1, 1) threadsPerThreadgroup:MTLSizeMake(w.TZ, w.TY, 1)];
	}
	if (w.num_stateless>0)
	{
		P.num_tiles = w.num_stateless;
		id<MTLComputePipelineState> pso = d->Pipeline(d->cm_index16 ? "cm_wf2_stateless16" : "cm_wf2_stateless32");
		[enc setComputePipelineState:pso];
		[enc setBuffer:d->volt offset:0 atIndex:0];
		[enc setBuffer:d->curr offset:0 atIndex:1];
		[enc setBuffer:w.volt offset:0 atIndex:2];
		[enc setBuffer:w.curr offset:0 atIndex:3];
		[enc setBuffer:d->cm_index[0] offset:0 atIndex:4];
		[enc setBuffer:d->cm_index[1] offset:0 atIndex:5];
		[enc setBytes:&d->cm_field[0] length:sizeof(CM_Field) atIndex:6];
		[enc setBytes:&d->cm_field[1] length:sizeof(CM_Field) atIndex:7];
		[enc setBytes:&P length:sizeof(P) atIndex:8];
		[enc setBuffer:w.stateless_tiles offset:0 atIndex:9];
		[enc setThreadgroupMemoryLength:smem atIndex:0];
		[enc dispatchThreadgroups:MTLSizeMake(w.num_stateless, 1, 1) threadsPerThreadgroup:MTLSizeMake(w.TZ, w.TY, 1)];
	}
	if (w.num_stateful>0)
	{
		P.num_tiles = w.num_stateful;
		const char* name = MetalWF2StatefulKernelName(d->cm_index16, w.has_disp, w.max_vf, w.max_if);
		id<MTLComputePipelineState> pso = d->Pipeline(name);
		[enc setComputePipelineState:pso];
		[enc setBuffer:d->volt offset:0 atIndex:0];
		[enc setBuffer:d->curr offset:0 atIndex:1];
		[enc setBuffer:w.volt offset:0 atIndex:2];
		[enc setBuffer:w.curr offset:0 atIndex:3];
		[enc setBuffer:d->cm_index[0] offset:0 atIndex:4];
		[enc setBuffer:d->cm_index[1] offset:0 atIndex:5];
		[enc setBytes:&d->cm_field[0] length:sizeof(CM_Field) atIndex:6];
		[enc setBytes:&d->cm_field[1] length:sizeof(CM_Field) atIndex:7];
		[enc setBuffer:(w.vstate ? w.vstate : d->cm_state_buf[0]) offset:0 atIndex:8];
		[enc setBuffer:(w.istate ? w.istate : d->cm_state_buf[1]) offset:0 atIndex:9];
		[enc setBytes:&P length:sizeof(P) atIndex:10];
		[enc setBuffer:w.stateful_tiles offset:0 atIndex:11];
		[enc setThreadgroupMemoryLength:smem atIndex:0];
		[enc dispatchThreadgroups:MTLSizeMake(w.num_stateful, 1, 1) threadsPerThreadgroup:MTLSizeMake(w.TZ, w.TY, 1)];
	}
}

void GPU_Backend_Metal::WavefrontPyramidUpdate(bool currents, unsigned int substep)
{
	const Impl::Wavefront& w = d->wf;
	const uint32_t count = currents ? w.pyr_i_count[substep] : w.pyr_v_count[substep];
	if (!count)
		return;
	const char* name = currents ? (d->cm_index16 ? "cm_currents_boxes16" : "cm_currents_boxes32")
	                            : (d->cm_index16 ? "cm_voltages_boxes16" : "cm_voltages_boxes32");
	id<MTLComputePipelineState> pso = d->Pipeline(name);
	id<MTLComputeCommandEncoder> enc = d->Encoder();
	[enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
	[enc setComputePipelineState:pso];
	[enc setBuffer:(currents ? d->curr : d->volt) offset:0 atIndex:0];
	[enc setBuffer:(currents ? d->volt : d->curr) offset:0 atIndex:1];
	[enc setBuffer:d->cm_index[currents ? 1 : 0] offset:0 atIndex:2];
	[enc setBytes:&d->cm_field[currents ? 1 : 0] length:sizeof(CM_Field) atIndex:3];
	const uint32_t grid[3] = {d->dim.nx, d->dim.ny, d->dim.nz};
	[enc setBytes:grid length:sizeof(grid) atIndex:4];
	[enc setBuffer:(currents ? w.pyr_i[substep] : w.pyr_v[substep]) offset:0 atIndex:5];
	[enc setBytes:&count length:sizeof(count) atIndex:6];
	[enc dispatchThreadgroups:MTLSizeMake(count, 1, 1) threadsPerThreadgroup:MTLSizeMake(32, 8, 1)];
}

void GPU_Backend_Metal::CopyWavefrontPyramids()
{
	const Impl::Wavefront& w = d->wf;
	if (!w.pyr_copy_count)
		return;
	Impl::WFCopyParams P = {
		d->dim.nx, d->dim.ny, d->dim.nz, w.pyr_copy_count,
		d->cm_field[0].numSlots, d->cm_field[1].numSlots,
		d->cm_slot_floats[0], d->cm_slot_floats[1],
		w.vstate ? 1u : 0u, w.istate ? 1u : 0u
	};
	id<MTLComputePipelineState> pso = d->Pipeline("cm_copy_boxes");
	id<MTLComputeCommandEncoder> enc = d->Encoder();
	[enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
	[enc setComputePipelineState:pso];
	[enc setBuffer:d->volt offset:0 atIndex:0];
	[enc setBuffer:d->curr offset:0 atIndex:1];
	[enc setBuffer:w.volt offset:0 atIndex:2];
	[enc setBuffer:w.curr offset:0 atIndex:3];
	[enc setBytes:&d->cm_field[0] length:sizeof(CM_Field) atIndex:4];
	[enc setBytes:&d->cm_field[1] length:sizeof(CM_Field) atIndex:5];
	[enc setBuffer:(w.vstate ? w.vstate : d->cm_state_buf[0]) offset:0 atIndex:6];
	[enc setBuffer:(w.istate ? w.istate : d->cm_state_buf[1]) offset:0 atIndex:7];
	[enc setBytes:&P length:sizeof(P) atIndex:8];
	[enc setBuffer:w.pyr_copy offset:0 atIndex:9];
	[enc dispatchThreadgroups:MTLSizeMake(w.pyr_copy_count, 1, 1) threadsPerThreadgroup:MTLSizeMake(32, 8, 1)];
}

void GPU_Backend_Metal::SwapWavefrontBuffers()
{
	Impl::Wavefront& w = d->wf;
	std::swap(d->volt, w.volt);
	std::swap(d->curr, w.curr);
	if (w.vstate)
	{
		std::swap(d->cm_state_buf[0], w.vstate);
		std::swap(d->cm_field[0].state, w.vstate_ptr);
	}
	if (w.istate)
	{
		std::swap(d->cm_state_buf[1], w.istate);
		std::swap(d->cm_field[1].state, w.istate_ptr);
	}
}

void* GPU_Backend_Metal::DeviceAlloc(size_t bytes, const void* host)
{
	void* p = (void*)d->NewResource(bytes, host);
	d->base_mem_bytes += bytes;
	return p;
}

//! the buffer of DeviceAlloc() that holds the device address \a dev, and the offset in it
static id<MTLBuffer> BufferOf(const std::map<uint64_t, id<MTLBuffer>>& addresses, const void* dev, size_t& offset)
{
	const uint64_t a = (uint64_t)dev;
	std::map<uint64_t, id<MTLBuffer>>::const_iterator it = addresses.upper_bound(a);
	if (it==addresses.begin())
		throw std::logic_error("GPU_Backend_Metal: not a device address of the backend");
	--it;
	offset = a - it->first;
	if (offset>=[it->second length])
		throw std::logic_error("GPU_Backend_Metal: not a device address of the backend");
	return it->second;
}

void GPU_Backend_Metal::DeviceDownload(void* host, const void* dev, size_t bytes)
{
	size_t offset;
	id<MTLBuffer> buf = BufferOf(d->ctx->addresses, dev, offset);
	d->Flush();
	std::memcpy(host, (const char*)[buf contents] + offset, bytes);
}

float* GPU_Backend_Metal::DeviceField(bool currents)
{
	uint64_t address = 0;
	if (@available(macOS 13.0, *))
		address = (currents ? d->curr : d->volt).gpuAddress;
	return (float*)address;
}

void GPU_Backend_Metal::RunPoints(GPU_PointOp kind, const void* op, uint64_t begin, uint64_t end, bool serial, const CM_PointFilter& filter)
{
	if (end<=begin)
		return;
	const char* name = NULL;
	size_t size = 0;
	switch (kind)
	{
#define OP(K, T, n) case K: name = serial ? #n "_serial" : #n; size = sizeof(T); break;
	CM_POINT_OPS(OP)
#undef OP
	}
	if (name==NULL)
		throw std::logic_error("GPU_Backend_Metal: unknown point operation");
	id<MTLComputePipelineState> pso = d->Pipeline(name);
	id<MTLComputeCommandEncoder> enc = d->Encoder();
	[enc setComputePipelineState:pso];
	[enc setBytes:op length:size atIndex:0];
	const uint64_t range[2] = {begin, end};   // ulong2
	[enc setBytes:range length:sizeof(range) atIndex:1];
	[enc setBytes:&filter length:sizeof(CM_PointFilter) atIndex:2];
	d->Dispatch(pso, serial ? 1 : end-begin);
}

static void CopyField(const void* src, void* dst, size_t src_bytes, size_t dst_bytes)
{
	if (src_bytes!=dst_bytes)
		throw std::runtime_error("GPU_Backend_Metal: host and device field size mismatch");
	if (src!=dst)   // nothing to do if the host mirror is the shared buffer
		std::memcpy(dst, src, src_bytes);
}

// unified memory: Engine_GPU maps its host mirror onto these buffers, so the fields never
// travel and Download() only has to wait for the device
FDTD_FLOAT* GPU_Backend_Metal::GetShared(bool currents) const
{
	return static_cast<FDTD_FLOAT*>([(currents ? d->curr : d->volt) contents]);
}

// the host reads the shared buffers directly, so it has to wait for the encoded batch
void GPU_Backend_Metal::Synchronize()
{
	d->Flush();
}

// The dump thread reads the fields (and sums the frequency domain dumps) while the engine keeps
// stepping, so the device copies them into buffers of their own instead of sharing the field buffers.
bool GPU_Backend_Metal::SnapshotFields(const FDTD_FLOAT* &volt, const FDTD_FLOAT* &curr)
{
	if (d->snap_failed)
		return false;
	const size_t bytes = 3*d->numCells*sizeof(float);
	if (!d->snap_volt)
	{
		// optional, allocated during the run: without them the dumps read the shared field buffers
		d->snap_volt = [d->device newBufferWithLength:bytes options:MTLResourceStorageModeShared];
		d->snap_curr = [d->device newBufferWithLength:bytes options:MTLResourceStorageModeShared];
		if (!d->snap_volt || !d->snap_curr)
		{
			d->snap_volt = nil;
			d->snap_curr = nil;
			d->snap_failed = true;
			std::cout << "GPU_Backend_Metal: not enough memory for field snapshots, the dumps read the fields" << std::endl;
			return false;
		}
		d->base_mem_bytes += 2*bytes;
	}
	id<MTLComputePipelineState> pso = d->Pipeline("copy_fields");
	id<MTLComputeCommandEncoder> enc = d->Encoder();
	[enc setComputePipelineState:pso];
	[enc setBuffer:d->volt offset:0 atIndex:0];
	[enc setBuffer:d->curr offset:0 atIndex:1];
	[enc setBuffer:d->snap_volt offset:0 atIndex:2];
	[enc setBuffer:d->snap_curr offset:0 atIndex:3];
	const uint32_t grid[3] = {d->dim.nx, d->dim.ny, d->dim.nz};   // CM_Grid
	[enc setBytes:grid length:sizeof(grid) atIndex:4];
	d->Dispatch(pso, d->dim.nz, d->dim.ny, 3*(size_t)d->dim.nx);
	// commit without waiting: the next timesteps are encoded into a new command buffer,
	// which the device executes after this one
	d->snap_cmd = d->ctx->Commit();
	volt = static_cast<const FDTD_FLOAT*>([d->snap_volt contents]);
	curr = static_cast<const FDTD_FLOAT*>([d->snap_curr contents]);
	return true;
}

// called from the dump thread, while the main thread encodes the next timesteps
void GPU_Backend_Metal::WaitSnapshot()
{
	id<MTLCommandBuffer> cmd = d->snap_cmd;
	if (cmd)
		[cmd waitUntilCompleted];
}

bool GPU_Backend_Metal::CalcFastEnergy(const unsigned int numNodes[3], double& E_energy, double& H_energy)
{
	E_energy = H_energy = 0;
	Metal_GridDim L = {numNodes[0], numNodes[1], numNodes[2]};
	if ((L.nx>d->dim.nx) || (L.ny>d->dim.ny) || (L.nz>d->dim.nz))
		return false;
	const size_t count = (size_t)L.ny*L.nz;
	if (L.nx==0 || count==0)
		return true;
	if (!d->energy || ([d->energy length] < count*2*sizeof(float)))
		d->energy = d->NewBuffer(count*2*sizeof(float));

	id<MTLComputePipelineState> pso = d->Pipeline("energy_lines");
	id<MTLComputeCommandEncoder> enc = d->Encoder();
	[enc setComputePipelineState:pso];
	[enc setBuffer:d->volt offset:0 atIndex:0];
	[enc setBuffer:d->curr offset:0 atIndex:1];
	[enc setBuffer:d->energy offset:0 atIndex:2];
	const uint32_t grid[3] = {d->dim.nx, d->dim.ny, d->dim.nz}, lines[3] = {L.nx, L.ny, L.nz};   // CM_Grid
	[enc setBytes:grid length:sizeof(grid) atIndex:3];
	[enc setBytes:lines length:sizeof(lines) atIndex:4];
	d->Dispatch(pso, L.nz, L.ny);
	d->Flush();

	const float* partial = static_cast<const float*>([d->energy contents]);
	for (size_t k=0; k<count; ++k)
	{
		E_energy += partial[2*k];
		H_energy += partial[2*k+1];
	}
	return true;
}

void GPU_Backend_Metal::Download(bool currents, ArrayLib::ArrayNIJK<FDTD_FLOAT>& field)
{
	d->Flush();
	CopyField([(currents ? d->curr : d->volt) contents], field.data(), 3*d->numCells*sizeof(float), field.size()*sizeof(FDTD_FLOAT));
}
