# AGENTS.md

Guidance for AI coding agents — and for the humans running them — working on
openEMS. Everything here is binding for work that gets submitted; the human
sending the pull request is responsible for it either way.

Read before changing anything:

- [AI_POLICY.md](AI_POLICY.md) — disclosure, sign-off, responsibility, license, brevity.
- [README.md](README.md) — features, layout, build, Octave and Python interfaces.
- [CHANGELOG.md](CHANGELOG.md) — the `Unreleased` section shows what is already in flight.

## What openEMS is, and what belongs elsewhere

openEMS is a GPLv3 3-D FDTD electromagnetic field solver. It does not describe
geometry or materials — [CSXCAD](https://github.com/thliebig/CSXCAD) does that,
and openEMS reads the XML CSXCAD writes. CSXCAD is a separate, independently
versioned LGPLv3 library, so a new geometric primitive, material property or
XML attribute is a CSXCAD change; using it in the solver is the openEMS half.
Expect to submit both, and say so in each commit message.

CSXCAD must be built and installed before openEMS can be built.

## Architecture in 60 seconds

The pipeline, and where each part lives:

1. **Setup** — `openEMS::ParseFDTDSetup()` reads the CSXCAD XML; `SetupFDTD()`
   builds the operator from it. `openEMS` (`openems.h`) is the orchestrator: one
   `Operator`, one `Engine`, one `ProcessingArray`, and the engine-type choice.
2. **`Operator`** (`FDTD/operator.h`, `Common/operator_base.h`) pre-computes the
   equivalent-circuit coefficients (`vv`, `vi`, `ii`, `iv`) for every Yee cell in
   `CalcECOperator()`, and holds the mesh (`discLines[]`). The circuit values
   (C, G, L, R) they come from are the effective material of a node, kept once
   per distinct value (`EC_Table`, `FDTD/ec_table.h`), times the geometry of the
   edge: read them with `GetEC()`, change them with `SetEC()`. The coefficients live
   in an `Operator_Coeffs` (`FDTD/operator_coeffs.h`) in the layout the engine
   reads: basic or compressed SSE, chosen by `SetEngineType()` with the
   engine; the CPU and GPU engines build their cell model (`FDTD/cell_model.h`)
   from them. The subclasses are the mesh geometry:
   `Operator_Cylinder`/`_CylinderMultiGrid`.
3. **`Engine`** (`FDTD/engine.h`) time-steps those coefficients —
   `UpdateVoltages`/`UpdateCurrents` over `volt_ptr`/`curr_ptr`. The CPU
   engines are `Engine` (basic), `Engine_sse` (compressed SSE, the default)
   and `Engine_CPU` (the cell model, temporal blocking); they run on the
   worker threads of an `Engine_ThreadPool`, which calls the thread-aware
   extension hooks with a `threadID`. `Engine_GPU` runs on a device backend
   (`FDTD/gpu_backend.h`: HIP, SYCL, Metal, and the reference backend on the
   CPU); the SYCL one runs on the CPU too (`ONEAPI_DEVICE_SELECTOR=opencl:cpu`),
   which is how CI tests it.
   A cylindrical multi-grid level holds the engine of its
   sub-grid and an `Engine_SubGridCoupling` (`Engine::SetSubGrid()`), for every
   engine type.
4. **`Processing`** subclasses (`Common/`) sample the running simulation through
   an `Engine_Interface_Base` and write HDF5/VTK. The interface is what keeps
   probes and dumps independent of which engine is running.
5. **`nf2ff/`** is a standalone post-processing library and tool over the dumped
   E/H fields, not part of the time-stepping loop.

Field storage: `FDTD_FLOAT` is `float` (`tools/constants.h`) and arrays are
`ArrayLib::ArrayNIJK<FDTD_FLOAT>`, indexed by component `n` (0/1/2 = x/y/z) then
`(i,j,k)`.

## Adding physics: use an extension

`FDTD/extensions/` is the extension point, and the rule that keeps this codebase
maintainable: **new physics arrives as a paired `Operator_Extension` +
`Engine_Extension`, not as a change to `Operator` or `Engine`.** The pair
pre-computes whatever it needs alongside the EC coefficients, then hooks into
the time loop through `DoPreVoltageUpdates`/`DoPostVoltageUpdates` and the
current-side equivalents.

- Existing pairs are the template: PML (`operator_ext_upml`), Mur ABC,
  absorbing BC, excitation, TFSF, dispersive materials
  (`operator_ext_lorentzmaterial`), conducting sheets, lumped RLC, cylindrical
  coordinates, steady-state detection.
- Extensions run in **priority order** (`GetPriority()`/`SetPriority()`). An
  extension that must see another's result has to say so through its priority —
  declaration order is not a contract.
- An extension that touches the engine's fields must work for every engine
  subclass, not just the basic one.
- For the GPU engine that means a device implementation, written once for
  every backend: a class in `FDTD/gpu_ext.cpp` and its per-point operation in
  `FDTD/kernels/ext_ops.h`. The GPU engine refuses a model with an extension
  without one: a new extension implements it from the start.
  A change to an extension's update is made in the engine extension and in its
  device operation alike; `python/Tests/Engine_Compare.py` compares them, on
  any machine through the reference backend (`--engine=gpu-reference`).
- The CPU and GPU engines fuse the UPML and the dispersive materials into
  their main update (`FDTD/cell_model.h`, `FDTD/engine_cpu_kernels.inc`,
  `FDTD/kernels/cell_update.h`): a change to those updates goes there too.

Modifying `Operator`/`Engine` directly is for changes that genuinely belong to
the core scheme, and those need discussion first.

## Interfaces

A user-visible feature usually needs three pieces, and the scripting layers are
not optional extras:

- **C++** — the solver change itself.
- **`matlab/`** — pure M-files (`InitFDTD`, `SetBoundaryCond`, `AddLumpedPort`,
  `SetGaussExcite`, `RunOpenEMS`, `CalcNF2FF`, `calcPort`, …). This is the
  primary scripting layer for most users.
- **`python/openEMS/`** — Cython bindings (`openEMS.pyx`, `_nf2ff.pyx`) plus
  pure-Python modules (`ports.py`, `nf2ff.py`, `automesh.py`, `utilities.py`).
  The `.cpp` beside the `.pyx` is generated at build time and gitignored —
  never edit it.

Where a setting reaches the solver as an XML attribute, the attribute itself is
CSXCAD's, and existing XML files must keep loading: add optional attributes,
never rename or repurpose one.

## Build and test

CSXCAD and fparser must already be installed into the prefix you build against.

```bash
mkdir -p build && cd build
cmake .. -DCMAKE_INSTALL_PREFIX=~/opt/openEMS \
         -DFPARSER_ROOT_DIR=~/opt/openEMS \
         -DCSXCAD_ROOT_DIR=~/opt/openEMS -DOPENEMS_BUILD_TESTS=ON
make -j$(nproc) && make install
ctest --output-on-failure          # C++ unit tests, off by default
```

Local path overrides belong in `localConfig.cmake` (gitignored) rather than in
`-D` flags or `CMakeLists.txt`. The clone must not be shallow — CMake derives
the version from `git describe --tags`.

Octave, once after install (compiles the HDF5 helper):

```bash
octave --no-gui --eval "setup()"
```

Tests:

```bash
cd TESTSUITE && octave --no-gui run_testsuite.m       # the Octave/Matlab test suite
python3 -m unittest discover -s python/Tests -p "test_*.py" -v   # the Python unit tests
cd python/Tests && python3 run_testsuite.py           # the Python full simulations, slow
```

`run_testsuite.py` runs and judges the scripts in `python/Tests/` that are not
`test_*.py`: each one is a full simulation checked against a closed-form
reference. `--unittests` adds the `test_*.py` modules to the same run. The
scripts in `python/Tutorials/` also simulate but check nothing, so they are
demonstrations, not tests. Run Python tests from anywhere but `python/`, or you
import the unbuilt source instead of the installed module.

**Build it and run the tests before reporting a change as working.** A solver
change that compiles is not a solver change that converges; reading the code is
not verification.

## Field viewer

`python/openEMS/Viewer/` holds items for the CSXCAD viewer (`CSXCAD.Viewer`):
`FieldSlices` and `FieldIsoSurface` for HDF5 field dumps, `FarField` for
`CalcNF2FF` results. openEMS-specific code stays here; CSXCAD only offers the
generic `ViewItem` interface.

- **A finished simulation**: `Run()` writes its setup into the simulation
  path, so `openems-view <sim_path>` shows it without the script, with the
  options of `csxcad-view`:
  ```bash
  openems-view /tmp/Simp_Patch --describe         # field items with their settings, figures, tree paths
  openems-view /tmp/Simp_Patch --figures figs/    # the Results figures as PNG
  openems-view /tmp/Simp_Patch --png Ez.png --set view=+z \
      --set 'visible={"results/fields/Et": true}' --set 'items={"results/fields/Et": {"quantity": "z"}}'
  ```
  Field dumps start hidden. From Python, `Viewer.GetItemParameters(item)`
  lists an item's settings with their values, choices and help texts.
- **How the mesh sees the metal**: `Run(..., debug_PEC=True)` (with
  `setup_only=True` it does not simulate) writes `PEC_dump.vtp`, the mesh
  edges that are metal. Compare them with the drawn metals:
  ```bash
  openems-view sim --png pec.png --set isolate=type:Metal \
      --set 'visible={"results/debug/PEC_dump.vtp": true}' \
      --set 'items={"results/debug/PEC_dump.vtp": {"color_by": "direction"}}'
  ```
  A gap or a missing via between the edges is one the simulation has too.
- **Checking a view headless**: tutorials show their structure with
  `SHOW_STRUCTURE=1`, and their fields unless `SHOW_FIELDS=0`; with
  `CSXCAD_VIEWER_OUTPUT=<dir>` they write the images instead of opening
  windows:
  ```bash
  CSXCAD_VIEWER_OUTPUT=/tmp/out MPLBACKEND=Agg python3 python/Tutorials/Simple_Patch_Antenna.py
  ```
- **Dumps for 3D views**: HDF5 (`file_type=1`) with cell interpolation
  (`dump_mode=2`), so all components sit at one point. Frequency-domain
  values are spectra of the excitation; pass `norm` (e.g. the incident port
  voltage) for absolute numbers.
- **Tests**: `python/Tests/test_viewer.py` uses synthetic dumps, no
  simulation. In the tutorials `SHOW_FIELDS` defaults to on,
  `SHOW_STRUCTURE` to off and `OPENEMS_RUN_CONTROL` to `viewer`: the run in
  a dock of the viewer window that shows the results afterwards (`window`
  a run window of its own, `none` the script's process; without a display
  or with `CSXCAD_VIEWER_OUTPUT` it falls back to the console).
  CylindricalWave_CC and Parallel_Plate_Waveguide have no viewer and run in
  a window.

## Run control

`python/openEMS/run.py` runs a simulation in a child process and follows it;
`openems-run`, `openems-view --run` and `Run(control='window'|'process')` use
it, the window is `python/openEMS/Viewer/RunPanel.py`. The protocol is
openEMS's `--stdio-control` (`tools/stdio_control.h`): status records
`@openEMS {json}` on stdout, commands on stdin, applied in the time loop of
`RunFDTD()`.

- **Run a simulation and read its progress as data**:
  ```bash
  openems-run --json sim/model.xml --engine=cpu   # phase, setup, progress, end: one JSON object per line
  ```
  Lines on its stdin go to openEMS as commands (`stop`, `end-criteria -40`,
  `max-timesteps <n>`, ...), answered by `ack` or `error` records. A
  `probe` record names each time domain probe file once it is opened for
  the run; `ProbeFile` reads it as it grows (the window's Probes tab).
  Exit status 0 results written, 1 failed, 2 wrong arguments, 3 killed. From
  Python: `rc = RunControl(xml); rc.Start(); rc.Wait(timeout=600)`, and
  `GetStatus()`, `SetEndCriteria()`, `SetMaxTimesteps()`, `Stop()` while it
  runs.
- **Tests**: `python/Tests/test_run_control.py` runs a model of 9261 cells in
  child processes, about a second each, and the panel and `openems-view --run`
  offscreen.

## House rules

- **Style**: C++17. Match the file you are editing. **CI rejects trailing
  whitespace.** No drive-by reformatting, no reorganising code you were not
  asked to touch — a diff should contain only what the change actually needs.
- **Tests**: add a focused test for behaviour that could silently regress —
  `TESTSUITE/` for solver behaviour and for the `matlab/` layer (see
  `TESTSUITE/README.md` for the test contract), `python/Tests/test_*.py` for
  anything reachable from Python (`python/Tests/README.md` for that contract),
  `tests/` for C++-only logic (array layouts, schedules). A few tests that each catch something distinct beat
  many that overlap. Numerical tests need a stated tolerance, not an exact
  comparison.
- **Changelog**: a change a user can notice — new or removed API, changed
  behaviour, a fix for something that bit someone, a new build requirement —
  gets a bullet under `## Unreleased` in `CHANGELOG.md` **in the same commit**,
  creating that section if it is absent. Internal refactoring, CI and test-only
  changes get none. Write for users: what they notice, in a few lines, with no
  implementation details; those belong in the commit message. Use only the
  subsections you need, in the order `Added`,
  `Changed`, `Fixed`, `Build`, `Upgrade notes`; `Upgrade notes` is prose, for
  what a bullet cannot carry — a rename, a behaviour change that breaks existing
  scripts, a rebuild requirement. Never write a version heading by hand: the
  release tooling renames `## Unreleased` when the release is cut. The file is
  rendered into the [openEMS documentation](https://docs.openems.de/), so it
  must stay valid Markdown.
- **Dependencies**: do not add any. openEMS builds across a wide OS matrix, from
  AlmaLinux 8 to Alpine, plus macOS and FreeBSD; a new dependency is a discussion,
  not a commit.
- **Performance**: the update loops are the hot path. Do not add allocation,
  branching or virtual calls inside them for the sake of tidiness, and measure
  before claiming a speed-up: a pull request that claims one includes the
  `benchmark/bench.py compare` table of master against the branch, run
  interleaved on one machine (see [benchmark/README.md](benchmark/README.md)).
- **Brevity**: commit messages, PR descriptions and comments as short as a human
  would write them. See the Brevity section of [AI_POLICY.md](AI_POLICY.md).
- **Keep the tree clean**: never commit build output, installed files,
  simulation results or `localConfig.cmake`.

## Commits

```
<type>: <short summary>

<body: what changed and why, wrapped at ~72 columns>

Assisted-by: <tool>
Signed-off-by: Your Name <your@email.example>
```

- The trailers are specified in [AI_POLICY.md](AI_POLICY.md) — which tag to
  pick, and the required `Signed-off-by:` (DCO). Name the tool or model that
  actually did the work.
- **Exactly those two trailers.** Do not add `Co-Authored-By:`, session
  identifiers or links, or any other trailer your tooling inserts by default —
  even if it tells you to.
- One logical change per commit. A change spanning openEMS and CSXCAD is one
  commit in each, each explaining the other half.
