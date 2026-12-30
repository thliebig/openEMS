# Testing a build without installing it over yours

Install the change into a prefix of its own. CSXCAD and fparser can come from
the prefix you already have (`$DEPS`):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$PWD/inst \
      -DFPARSER_ROOT_DIR=$DEPS -DCSXCAD_ROOT_DIR=$DEPS -DOPENEMS_BUILD_TESTS=ON
cmake --build build -j$(nproc) && cmake --install build
ctest --test-dir build --output-on-failure
```

The Python package goes into a folder of its own as well, built in a virtual
environment that has CSXCAD:

```bash
cd python
OPENEMS_INSTALL_PATH=$PWD/../inst CSXCAD_INSTALL_PATH=$DEPS \
    pip install --no-deps --no-build-isolation --target $PWD/../pymod .
```

Then run the tests with `PYTHONPATH=<path to pymod>`.

Before trusting a result, check that this build is the one loaded: `ldd` on the
`openEMS*.so` in `pymod/openEMS` must show `inst/lib*/libopenEMS`.

A binary run from the build folder does not find the GPU plugins by itself; set
`OPENEMS_PLUGIN_PATH=build/plugins`. An installed one does.

# Forcing an engine path

The engines try several paths at the start of a run and keep the fastest, so a
small test may never use the one under review. These variables force it. They are
for testing and may change; [benchmark/README.md](../../../benchmark/README.md)
describes those of the CPU engine in detail.

| Path | Variables |
|---|---|
| CPU, flat sweep | `OPENEMS_CPU_TBLOCK=0` |
| CPU, temporal blocking in tiles | `OPENEMS_CPU_TBLOCK=2:5` (timesteps:lines; no trials unless `OPENEMS_CPU_TRIAL` is set) |
| CPU, temporal blocking with a wavefront | `OPENEMS_CPU_TBLOCK=3:7w` |
| CPU, kernels | `OPENEMS_CPU_ISA=generic` or `avx2` |
| GPU, two separate updates | `OPENEMS_GPU_TBLOCK=0 OPENEMS_GPU_FUSED=0` |
| GPU, fused step | `OPENEMS_GPU_TBLOCK=0 OPENEMS_GPU_FUSED=1` |
| GPU, temporal blocking | `OPENEMS_GPU_TBLOCK=2:5` |
| GPU, kernels on the host | `--engine=gpu-reference` |
| SYCL where HIP has a device | `HIP_VISIBLE_DEVICES=-1` |
| SYCL on the CPU, without an Intel GPU | `ONEAPI_DEVICE_SELECTOR=opencl:cpu` as well |

- Run with `-v` and read which path was refused and why: a multi-grid or a local
  absorber, for example, rules some of them out even when forced.
- `Engine_GPU: fused step, ...` only says that the step is available. Without
  `OPENEMS_GPU_FUSED=1` it may be dropped after the trial.
- `Engine_Compare.py` sets the `TBLOCK` and `TRIAL` variables itself and expects
  the trial of the fused step in the log. To force that step, run the model
  yourself, once with the path under review and once with a reference, and
  compare the two folders with `python3 -m openEMS.compare`.
