# License texts of the bundled HIP runtime

openEMS-rocm-runtime carries the HIP runtime of ROCm in `openEMS_rocm/lib`
(../bundle_rocm.py). These are the license texts that AMD's Python wheels do not
bring along; the others are copied from there.

| Library | License | Source |
|---|---|---|
| HIP runtime (libamdhip64, librocm_kpack) | MIT | https://github.com/ROCm/rocm-systems |
| HSA runtime, rocprofiler-register | NCSA, MIT | https://github.com/ROCm/rocm-systems |
| comgr, LLVM, Clang | Apache 2.0 with LLVM exceptions | https://github.com/ROCm/llvm-project |
| device libraries | NCSA | https://github.com/ROCm/llvm-project |
| libnuma (numactl) | LGPL 2.1 | https://github.com/numactl/numactl |
| libelf (elfutils) | LGPL 3 or later, or GPL 2 or later | https://sourceware.org/elfutils/ |
| libdrm | MIT | https://gitlab.freedesktop.org/mesa/drm |
| zlib | zlib | https://github.com/madler/zlib |
| zstd | BSD | https://github.com/facebook/zstd |
| bzip2 | bzip2 (BSD style) | https://sourceware.org/bzip2/ |
| liblzma (xz) | 0BSD | https://github.com/tukaani-project/xz |

The libraries are unchanged apart from removed symbol tables (`strip`).
