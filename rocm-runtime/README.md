# openEMS ROCm runtime

AMD's HIP runtime, as a package of its own for the AMD GPU engine of
[openEMS](https://pypi.org/project/openEMS/). You do not install it yourself:
`pip install openEMS` does on Linux x86_64.

The libraries are those of AMD's
[ROCm](https://github.com/ROCm) Python packages, unchanged apart from removed
symbol tables. A machine with an AMD GPU needs the `amdgpu` kernel driver, not
an installed ROCm. The version of this package is the ROCm version.

The license texts are in `openEMS_rocm/lib/licenses`.
