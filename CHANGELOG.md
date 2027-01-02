# openEMS Changelog

Notable, user-visible changes in openEMS. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions follow
`0.MINOR.PATCH`.

The rendered version of this file, together with the CSXCAD changelog, is part
of the [openEMS documentation](https://docs.openems.de/).

**When you change something user-visible, add a bullet under `Unreleased` in the
same commit**, creating that section if it is not there — it exists only while
there are unreleased changes. It becomes the next release entry. Keep an entry
to what a user notices, in a few lines; the details belong in the commit.

## Unreleased

### Added

- **Python wheels** for Linux and macOS: `pip install openEMS` installs openEMS
  with CSXCAD, without building anything. On Linux x86_64 they include the GPU
  engine for NVIDIA and AMD; the drivers are enough, AMD's HIP runtime is
  installed along (`openEMS-rocm-runtime`).
- **A GPU engine**, `--engine=gpu` (`engine='gpu'` from Python), for AMD and
  NVIDIA GPUs (HIP/CUDA), Intel GPUs (SYCL) and on macOS (Metal), with
  Cartesian and cylindrical meshes and the usual extensions.
  `--gpu-device=N` picks one of the GPUs listed at `--verbose=1`.
- **A CPU engine, experimental**, `--engine=cpu` (`engine='cpu'`): on an
  8-core Ryzen 7 5800X it runs typical models 3-6x faster than the
  `sse-compressed` engine, with dispersive materials up to 10x, at about half
  its memory (26 MiB per million cells, setup included). Benchmarks from other
  machines are welcome (`benchmark/bench.py`).
- `python -m openEMS.compare <sim_path_a> <sim_path_b>` (or
  `openEMS.compare.compare_sim_results()`) compares the probes and field
  dumps of two runs.
- An impedance matching absorbing boundary, `'IMP'` (4): it absorbs as well as
  `'MUR'`, but it only ever takes energy, so the fields do not grow where a
  dielectric or metal ends close to it. For a waveguide mode give its wave
  impedance, `SetBoundaryCond(BC, IMP_Impedance=500)` (Matlab
  `'IMP_Impedance',500`).
- Python: the phase velocity of a `'MUR'` boundary, e.g. for a waveguide mode:
  `SetBoundaryCond(BC, MUR_PhaseVelocity=4e8)`, as in Matlab.
- A DC-free Gaussian pulse, `SetGaussExcite(f0, fc, dc_free=True)` (Matlab
  `'DCFree',1`): it leaves no static charge behind, e.g. in a structure
  closed by PEC.
- The setup stops right away if the free memory cannot hold what the engine
  needs at least for the mesh, instead of failing after a long build, e.g. on
  a mesh far finer than intended. `--no-memory-check` (`no_memory_check=True`)
  sets up anyway.
- A running simulation writes its frequency domain field dumps on request,
  e.g. for a look at the far field long before the end: create the file
  `DUMP_FD` in the simulation folder (removed once they are written), or call
  `RequestFDDump()` in Python from another thread. They are written again at
  the end.
- HDF5 files have a `data_id`, a random ID (UUID) that changes with every write:
  a script can tell whether the fields it used have changed since.
- Metal can be meshed without gaps, all of it with
  `openEMS(SeamlessMetal=True)` (Matlab `InitFDTD('SeamlessMetal',1)`) or one
  property with `AddMetal('horn', seamless=True)` (Matlab
  `AddMetal(CSX,'horn','Seamless',1)`): a body becomes a closed staircase of
  mesh faces, without the stray edges of curved, rotated or imported bodies,
  and metal thinner than a cell (a trace between two mesh planes, a tilted
  sheet) a surface without gaps on the nearest mesh planes. A soft source next
  to such metal can lose edges to it, unless the source has the higher
  priority. Needs the CSXCAD of this release.
- `ConductingSheet` models the loss of solid conductors too, and with
  `Roughness` (Python `roughness`, the rms height in m, below 0.1 mm) that of
  a rough surface, also on a flat trace. The `Thickness` counts for a conductor
  that does not fill a cell, so a trace can be flat or drawn up to half a cell
  thick; draw a rough body up to the top of its roughness, four times the rms
  height above the mean surface.

### Changed

- `ConductingSheet` bodies, and tilted or curved sheets, were metal without
  loss. They have the loss of their surface now and are meshed like seamless
  metal: the results of such models change.
- The Python bindings need Python 3.6 or newer (was 3.4).
- Python: the keyword arguments are named in the signatures. A misspelled or
  unused one, e.g. `AddMSLPort(..., FeedShfit=10)`, raises a `TypeError`
  instead of being ignored, and `openEMS()` takes keywords only. So does a
  keyword that `CreateNF2FFBox()` handed on to its dumps, e.g. `color`.
- Python: type hints for editors and type checkers. Reading a port result
  before `CalcPort()` says so. The package ships the type information
  (`py.typed`).
- Python: the docstrings give units, defaults, allowed values and examples,
  and `help(openEMS)` explains how a script is put together.
- Python: printing the solver, a port or a far field object shows its settings.
- Python: wrong arguments raise `ValueError`, `TypeError` or `RuntimeError` with
  the argument and value named, instead of a plain `Exception`. A negative
  resistance of a port is rejected.
- Building the Python bindings needs Cython 3.0 or newer, like CSXCAD.
- The Python module refuses to import next to a self-contained CSXCAD (the
  wheel from PyPI) and says how to install CSXCAD instead: openEMS is built
  against an installed CSXCAD library, and the two would not mix.
- matplotlib no longer comes with the Python module (it came with CSXCAD),
  but the tutorials need it: `pip install matplotlib`.
  `update_openEMS.sh --python` installs it.
- Field dumps slow the simulation down less: they are evaluated on several
  threads, and time-domain HDF5 dumps are written in the background.
- A short simulation stops where the end criteria is met, at the same
  timestep on every machine, instead of running on until the first progress
  report.
- The memory of a simulation is freed when it ends, so a post-processing in
  the same script (NF2FF, SAR) has it available.
- Reading a time-domain field dump with many timesteps is much faster, e.g.
  an NF2FF from 3200 timesteps takes 2.4 instead of 79 s per frequency.
- An unknown `--engine` value is an error instead of running the default
  engine.
- A mesh line within 1/1000 of the smallest mesh step of a primitive's
  surface counts as lying on it, e.g. for STL files or rounded coordinates;
  a few more edges can become metal.
- The CPU engines use all threads (`--numThreads`); `sse`, `sse-compressed`
  and `multithreaded` are one engine now. Small models run up to twice as
  fast, cylindrical multi-grid meshes 12-25 % faster.
- Dispersive materials (Drude, Lorentz, Debye) and conducting sheets run on
  all threads as well. This makes the default engine faster, and
  `--engine=cpu` if a material reaches into a PML, e.g. a PCB laminate, or
  on a closed cylindrical mesh.
- The setup is 5-10x faster on large models and on those with many primitives,
  most of it runs on all threads now, and openEMS prints how long it took.
- The setup needs less memory: per million cells the peak drops from 93 to
  51 MiB with `sse-compressed`, from 92 to 69 MiB with `basic`.
- D-, B- and J-field dumps hold their material in 4 bytes per cell during
  the run, instead of 12 per dump type.
- D- and J-field dumps show lumped elements and conducting sheets, e.g. the
  current through a lumped resistor, instead of the material around them.
- The progress line shows timesteps per second (`TS/s`) instead of seconds
  per timestep.
- The NF2FF far-field calculation is much faster.
- A forced `TimeStep` that is too large is reduced to the largest stable one,
  with a warning. Before, the simulation ran with it and was unstable.
- Python: `Run()` raises a `RuntimeError` with the reason if the setup fails,
  e.g. without an excitation or with too few mesh lines. Before, it printed
  the reason and returned a number, and the script went on.
- C++: `openEMS::SetupFDTD()` throws a `std::runtime_error` with the reason if
  the setup fails, instead of returning a number.
- Python: `SetBoundaryCond()` rejects numbers that are not a boundary
  condition, and its error names the entry and the valid values.
- Python: `AddEdges2Grid()` supports polygons and linear polygons (axis-aligned
  edges and bounding box) and warns about primitives it adds no mesh lines for,
  i.e. everything but boxes, points and polygons, and those with a transform.
- Python: `Run()` rejects abbreviated option names, e.g. `verbos=1`.
- Python: `Run()` creates `sim_path` with its missing parent folders.
- Python: solver, far field and SAR settings that were silently ignored or
  replaced, e.g. `TimeStepFactor=2`, `EndCriteria=-40` or an unknown SAR
  `method`, raise a `ValueError`. An over sampling of 0 and a sine of 0 Hz
  ended the interpreter.

### Fixed

- Models with more than 2^32 cells got the materials of their cells mixed up.
- Python: `CalcPort()` with both `ref_impedance` and `ref_plane_shift` moved the
  reference plane with the wrong line impedance, which gave wrong S-parameters,
  e.g. in the CRLH extraction tutorial.
- Moving the reference plane (`ref_plane_shift`, Matlab `'RefPlaneShift'`) of a
  transmission line port left out the attenuation of the line, which gave wrong
  S-parameters of a lossy one.
- An over sampling of 0, from Octave/Matlab, a model file or `AddDump()` and
  `AddProbe()` (`over_sampling=0`), crashed the setup. It sets nothing now.
- Python: a numpy number as port resistance or reference impedance left the
  port without `ut_inc`, `ut_ref`, `it_inc` and `it_ref`.
- Python: coaxial, stripline and CPW ports had no `u_time` and `i_time`, unlike
  the other ports.
- Matlab/Octave: `'RefPlaneShift'` of a waveguide port ended in an error.
- Matlab/Octave: `AddLumpedPort` with a column vector as `start` or `stop` and a
  row vector as the other one put the voltage probe in the wrong place.
- Python: a second `CalcPort()` with a complex reference impedance kept
  `ut_inc`, `ut_ref`, `it_inc` and `it_ref` of the call before.
- Python: a curve port ignored `ref_plane_shift` without the warning it meant to
  give.
- `SetCustomExcite()` ignored `fmax`: probes and dumps were sampled for `f0`.
- A Dirac or step excitation lost its maximum frequency in the setup: a second
  `Run()` of the same object fitted conducting sheets for 0 Hz.
- Python: `HDF5Dump` called every frequency domain field dump `(TD)`.
- Python: `automesh.mesh_combine()`, also behind the `mesh` argument of the
  mesh hints, added mesh lines given as numpy arrays element by element, and
  sorted with `sort=False`.
- The PML absorbed a Debye material as if it had no poles: a circuit board
  laminate running into it reflected about -35 dB, a stronger pole up to
  -20 dB. It now reflects as little as a material without dispersion.
- Conducting sheets inside the sub-grid of a cylindrical multi-grid could be
  without loss, by chance.
- The grids of a cylindrical multi-grid used different timesteps with a
  `TimeStepFactor`, and with a sinusoidal excitation of some frequencies. The
  fields were wrong.
- A cylindrical multi-grid whose outer grid has the smallest timestep could
  leave out poles of a Debye material that this timestep allows, and conducting
  sheets that become metal, e.g. inside a PML or with zero conductivity.
- A conducting sheet across the first alpha line of a closed cylindrical mesh
  had no loss there.
- A conducting sheet on the axis of a closed cylindrical mesh, e.g. a thin wire,
  had no effect there. It is metal now, without loss.
- A conducting sheet or a lumped RLC element (series, or parallel with an L) at
  a PMC wall, mostly at the upper end of the mesh, gave wrong fields, up to more
  than 100 % off: the wall did not work next to them. The same for a hard
  magnetic source (`exc_type=3`) next to one.
- A conducting sheet was metal without loss in its first cell at a lower wall of
  the mesh, beside a Mur boundary, and where a PML was left out because the mesh
  has too few lines.
- A conducting sheet had too much resistance in r near the axis of a
  cylindrical mesh.
- A conducting sheet with other metal on it had too much resistance in the
  cells beside that metal.
- Lumped elements inside a lossy or dispersive material or on a conducting
  sheet replace the material of their mesh edges, as they do on metal. Before,
  the fields could grow without bound, or the sheet shorted the element (#266).
- A lumped C smaller than the capacitance of its mesh cells made the fields
  explode in a dielectric. It is now raised to that capacitance, with a warning.
- Lumped elements and lumped ports on the first alpha line of a closed
  cylindrical mesh were ignored, wider ones lost at least their part there.
- The metal caps of a lumped element, and an element with R=0, had no effect on
  the axis r=0 of a closed cylindrical mesh.
- Any field dump made the setup store the permittivity and permeability of
  every cell, about 24 bytes per cell more peak memory than needed; only D-
  and B-field dumps need them.
- More than 2^31 timesteps made the setup fail; the number is now limited to
  that.
- Python: numpy lost denormal values after `Run()`.
- Python: `Write2XML()` left out the `TimeStepFactor`, so a run from the
  written file used the full timestep.
- Python: `Write2XML()` wrote the frequencies, the timestep and other settings
  with only 6 digits, so a run from the written file differed slightly from
  `Run()`. A Mur phase velocity above 2^31 m/s was lost.
- An end criteria of 0 (none, run all timesteps) read from an XML file, e.g.
  from Matlab/Octave, became the default -60 dB.
- Python: an option passed as `False` to `Run()`, e.g. `debug_PEC=False`,
  silently disabled all options after it.
- A node-interpolated B-field dump of a closed cylindrical mesh was zero on
  its first alpha line.
- A cylindrical mesh with uneven alpha steps gave wrong fields next to each
  change of the step, and resonance frequencies off by up to about 1 %.
- An aborted simulation reports the abort, not the max. number of timesteps.
- The magnetic field beside the line where two Mur boundaries meet increased
  forever, and with it the energy: the end criteria could stay out of reach.
- A simulation that overflows ends with an error: it is unstable. Before, it
  reported that the end criterion was reached, with `(-nandB)`.
- An error during the setup or the run, e.g. out of memory or an unknown
  `--engine`, no longer terminates the process: openEMS ends with an error
  message, Python raises a `RuntimeError`.
- Frequency-domain dumps, probes, SAR and far-field boxes could have a wrong
  amplitude and phase, from somewhat below the highest excited frequency on: at
  the frequency of a sine between 0 and 2 times the field, depending on the
  place. They are sampled more often now, so the results of other
  frequency-domain boxes can change slightly, too.
- `--no-simulation` made `RunOpenEMS()` end in an error, although the setup had
  worked: openEMS now exits with 0.
- Simulations with more than about 1.4 billion mesh nodes corrupted memory,
  and several counts and dumps were wrong above 2 to 4 billion nodes.
- A SAR dump needs 24 bytes per dumped cell and frequency less memory.
- The cell volumes of a SAR dump on a cylindrical mesh were too small, those at
  r=0 by a factor of 4, and with them its total mass and power.
- `Write2XML()` crashed when no excitation or no structure was set.
- A delayed excitation injected its first sample before the delay.
- `ReadUI`, and with it `calcPort`, failed in MATLAB to read the probe files.
- Lumped RLC elements (series, or parallel with an L and no C) could turn the
  fields into NaN at random with any excitation but the Gaussian pulse (#255).
- A series lumped RLC element in small mesh cells, e.g. a decoupling capacitor on
  a finely meshed board, had a wrong impedance or made the fields grow.
- A sine excitation could miss its frequency slightly and never reach the
  steady state.
- Python: a second `Run()` in the same script printed the timestep and other
  numbers of its setup with two decimals, e.g. `Timestep (s): 0.00` (#256).
- A plane wave with `SetFrequency` along y or z leaked out of its box if the
  cells were not cubic.
- `--disable-dumps` (`disable_dumps=True`) made a run with a frequency domain
  field dump fail at its end.
- A lumped RLC element (series, or parallel with an L) that touches the PML
  made the fields explode. It is skipped with a warning.
- A series lumped RL element (no C) made the fields grow again late in a
  simulation, with any R exponentially until they exploded (#241).
- On a closed cylindrical mesh including r=0, E_z on the axis took one alpha
  current twice: a field that has no E_z there, e.g. of two opposite sources,
  put up to about 0.5 % of its source voltage on the axis.
- Of a source drawn with several curves only some excited, or the setup never
  ended.
- On a closed cylindrical mesh a metal curve (a thin wire) on the first alpha
  line or on the axis r=0 had no effect, and one through the axis or across the
  first alpha line could be torn; with a multi-grid also one across the split
  radius. The same for a source along a curve.
- On a Cartesian mesh a metal curve (a thin wire) or a source along a curve could
  have a gap, mostly where the cells differ in size, e.g. on a graded mesh. Such
  a source could also excite the same edge twice, at its end or at a corner.
- A source along a curve was also excited if it was disabled.
- The far field (NF2FF) of a box around the whole axis of a closed cylindrical
  mesh missed one alpha cell: with 32 alpha lines the radiated power was up to
  5 % and the directivity 0.15 dB too low. Fields recorded by an older version
  still give the old result.
- The far field (NF2FF) of a box with its sides between the mesh lines was
  wrong, the directivity of a short dipole up to 1.8 dB too high with cells of
  1/15 wavelength: the faces of the box did not meet at its edges. A flat field
  dump on the nodes of the mesh now ends at the mesh lines closest to its sides.
- A field dump with `sub_sampling` ended before the last mesh line of its box if
  the number of cells is not a multiple of the step. The far field of such a
  NF2FF box was wrong, e.g. by 1 dB with every 4th line.
- `CalcNF2FF` failed for a box with a face on the first mesh line recorded with
  `opt_resolution`: a flat field dump there had this line twice.
- A waveguide port around the whole axis of a closed cylindrical mesh missed two
  alpha lines: its power was too low, with 32 alpha lines by about 6 %.
- A current probe around the whole axis of a closed cylindrical mesh missed one
  alpha cell: with 32 alpha lines the current was 3 % too low. If it began at
  r=0, the current of a thin wire on the axis was missing.
- A field dump in a plane of constant alpha was up to one cell off between the
  last and the first alpha line of a closed cylindrical mesh.
- A probe or field dump from alpha = 0 to 360 degrees covered only half of the
  circle on a closed mesh from -180 to 180 degrees. A smaller field dump that
  crosses the first alpha line is still cut off there, now with a warning.
- Voltage and current probes, also those of a lumped port, were wrong at the
  first alpha line of a closed cylindrical mesh: zero, cut off or integrated
  the other way round the axis.
- A lumped element or port that begins exactly in the middle between two mesh
  lines took one line too many: a port of one cell width and 50 Ohm acted like
  99 Ohm. The current probe of a port narrower than a cell could be zero.
- Inside the sub-grid of a closed cylindrical multi-grid mesh, probes and field
  dumps got a wrong alpha component of the E-field in the first alpha cell.
- A local absorbing sheet at the edge of the mesh that faces outwards read
  outside the fields, often with a crash. It is skipped with a warning.
- A local absorbing sheet with `NormalSignPositive=False` took the size of the
  cell behind it: on a graded mesh it reflected too much. So did a `MUR_1ST_SA`
  sheet if the first two cells in front of it differ in size.
- A dispersive material (Drude, Lorentz, Debye) across the first alpha line of
  a closed cylindrical mesh was missing there: the fields were wrong, and with
  a Drude or Lorentz material they could grow without bound.
- A conducting sheet with a zero conductivity or thickness reports its fallback
  to PEC once, not once for every mesh edge.
- A conducting sheet on a flat open polyhedron in a mesh plane, e.g. from an
  STL file, gets the sheet model instead of PEC.
- A cylindrical simulation with a multi-grid changed the mesh of the script:
  on a closed mesh a second `Run()` failed, and after a failed setup the next
  one simulated only the inner part.
- `MaxTime` lowered the number of timesteps for good: after a refinement of the
  mesh, the next `Run()` of the same object simulated a shorter time.
- An option of `Run()` stayed on for later runs in the same Python script: after
  `Run(..., no_simulation=True)` the same object never simulated anything, and
  `legacyHDF5Dumps=True` even applied to all other simulations.
- `CalcNF2FF()` (Python and Matlab/Octave) returned the stored far field also
  after another simulation in the same folder or for other settings, e.g. the
  phase center. It is calculated again unless settings and recorded fields are
  unchanged, and a failure is an error, as is deleting or switching off only
  some of the recorded faces. A Python recording box with a single face works.
- Python: `CalcPort()` of a waveguide port takes a list of frequencies, like
  the other ports.
- An `OverSampling` of 1 in a model file, e.g. from
  `InitFDTD(..., 'OverSampling', 1)`, was ignored and 4 was used. Probes and
  dumps of such a model have four times fewer samples now.

### Build

- Boost's `date_time`, `serialization` and `chrono` libraries are no longer
  needed, only `thread` and `program_options`.
- `ENABLE_HIP` and `ENABLE_METAL` CMake options for the GPU backends, on when
  their compiler is found; `OPENEMS_HIP_AS_CUDA` builds the HIP backend with
  a CUDA compiler for NVIDIA GPUs. A missing dependency switches a backend
  off with a warning. The HIP backend is a plugin loaded at runtime from
  `openEMS/plugins` next to `libopenEMS` (`OPENEMS_GPU_PLUGINS=OFF` links it
  in), so `libopenEMS` needs no GPU runtime.
- `ENABLE_SYCL` for the SYCL backend (Intel GPUs), on when the Intel oneAPI
  DPC++/C++ compiler 2026 or newer is found (`OPENEMS_ICPX`; with another
  compiler for openEMS itself, the plugin is built in a sub-build). Always a
  plugin. `OPENEMS_SYCL_AOT_DEVICES` (e.g. `bmg-g21`) compiles it for those
  GPUs ahead of time; otherwise the first run on a GPU compiles it. A model
  larger than the GPU's free memory (less 5 %, at least 256 MiB) is refused
  before the first timestep: an Intel driver spills it to host memory, which
  can stall the run or lose the device. `--no-memory-check` runs it anyway.
- C++17 is now required (was C++11), e.g. GCC 8 or newer.
- VTK is no longer needed; zlib is needed instead, which HDF5 usually brings
  along.
- With vcpkg (Windows), only the Boost libraries openEMS uses are built
  instead of all of Boost, which is much faster.
- Builds without warnings with GCC, Clang and MSVC.

### Upgrade notes

- **Rebuild the Python bindings** together with openEMS.
- `basic`, `sse` and `sse-compressed` use all threads now; for one thread
  pass `--numThreads=1` (`numThreads=1`). The uncompressed SSE engine is
  gone.

## 0.37.0 — 2026-10-09

The version scheme changed with this release: the previous release was v0.0.36,
this one is v0.37.0. The leading `0.0.` was never going anywhere, so the minor
number moved up and patch releases now have somewhere to go.

### Added

- **SAR calculation reworked**, following IEEE/IEC 62704-1: averaging is done
  once for all frequencies instead of per frequency, and is multi-threaded,
  together giving a large speedup. The new `--autorange` option restricts the
  calculation to the cells near the peak, a further speedup that does not
  guarantee finding the global peak. Available from Python
  (`sar_calculation`) and from Octave (`CalcSAR.m`, with `autoRange`,
  `numThreads` and `progress`), with a new SAR averaging tutorial.
- **Waveguide mode excitation and probe from an HDF5 mode file**, complementing
  the analytic mode functions. `WaveguidePort`/`RectWGPort` accept a
  `mode_file` argument, the `Add*WaveGuidePort` methods accept a `local_origin`,
  and `matlab/h5writemode.m` (with an Octave oct-file) writes the mode files.
  Requires the matching CSXCAD support.
- **New Python port classes**: `CircWGPort`, `CoaxialPort`, `StripLinePort`,
  `CPWPort` and `CurvePort`, with matching `Add*Port` convenience methods on
  the `openEMS` class following the existing `AddLumpedPort`/`AddMSLPort`
  pattern, plus a `check_mode_purity()` utility. Ports also store their time
  base, which makes plotting easier.
- **`CreateNF2FFBox()` (Python) accepts `directions` and `mirror`**, which
  overrule the settings derived from the boundary conditions, e.g. to leave
  the face an antenna feed passes through out of the Huygens surface.
- **`DelayFidelity()` (Python)**, the time delay from the source port to the
  antenna phase centre and the fidelity of the radiated pulse, for any
  polarisation via complex weights on E_theta and E_phi.
- **Localized Mur and SA-Mur absorbers** as stand-alone engine extensions, so an
  absorbing boundary can be placed inside the simulation domain rather than only
  at its edge.
- **Lumped RLC elements**: series and parallel R/L/C, implemented with an
  auxiliary differential equation.
- **`HDF5Dump` (Python)** for reading field dumps: a dump can be inspected
  before any field data is read, `SetPlane`/`SetLine`/`SetRange`/`SetSampling`
  push the selection down into HDF5 so only the requested part is read, and
  `GetFieldAtFrequency()` runs an on-the-fly DFT so time-domain and
  frequency-domain dumps are post-processed the same way.
- **`SetLibraryArguments()`**, which accepts almost every option of the
  `openEMS` executable as a string. The Python binding uses it, so engine
  selection and the debugging options are now reachable from Python.
- **Graceful abort on Ctrl-C.** SIGINT is handled explicitly, so a run can be
  stopped and its data written out instead of being killed. This also restores
  Ctrl-C when openEMS runs as a Python module, where it previously did nothing.
- FDTD setup and the CSX structure can be read from and written to XML.
- The FDTD object can be reset from Python, and an excitation can be enabled and
  disabled.
- Bundled head and body phantoms in `resources/phantoms/`, reachable from every
  language interface, installed to `share/openEMS/` and shipped inside the
  python wheel. `openEMS_resource_path()` (Octave) and
  `openEMS.utilities.get_resource_path()` (Python) return the path of such a
  file, so a tutorial keeps working from wherever it was copied to. The MRI
  tutorials fall back to the phantoms when the IT'IS Virtual Family dataset is
  not installed.
- New tutorials and examples: Python `Horn_Antenna` (coaxial pin feed with
  backshort), `StripLine2MSL`, `Dipole_SAR`, `MRI_Loop_Coil`, a rectangular
  resonant cavity example, and a SAR averaging tutorial. Ported from Octave:
  `Parallel_Plate_Waveguide`, `Circ_Waveguide`, `Conical_Horn_Antenna`,
  `CylindricalWave_CC` and `RadarUWBTutorial`.
- Python unit and integration tests, run in CI after each smoke test.
- **Optional oversampling for frequency-domain dumps and probes**, to avoid
  the aliasing onto the upper band edge that sampling the DFT accumulation at
  exactly the Nyquist rate causes. A box opts in through CSXCAD's new
  `OverSampling` property; the default is unchanged, so existing simulations
  and their performance are unaffected.
- **`--verbose`/`-vv` now reports the actual TD/FD sampling interval** for
  each probe and dump box during `SetupProcessing`.
- **`--exact-endcriteria`**, which evaluates the energy end-criteria every
  Nyquist period instead of every few seconds of wall-clock time. The run
  then stops at the same timestep regardless of machine speed and load, at
  the cost of performance — mainly useful for engine or code verification.

### Changed

- **The MPI engine was removed.** It had not compiled for years, as it used
  the C++ MPI bindings that MPI-3 dropped, it had no tests, and several
  extensions never supported it (#260). The multithreaded engine is
  unaffected. `WITH_MPI`, `--engine=MPI`, `openEMS_MPI.sh`, `RunOpenEMS_MPI`
  and `SetupMPI` are gone. See *Upgrade notes*.
- **nf2ff result format.** The far field is written as one compound complex
  dataset per frequency, `/nf2ff/E_theta/FD/f{n}` in (theta, phi) order — the
  format every other frequency-domain dump has used since HDF5 version 0.3 —
  instead of a split `f{n}_real`/`f{n}_imag` pair in (phi, theta) order.
  Octave cannot read compound complex datasets, so the Octave/Matlab interface
  keeps the old layout, requested by `CalcNF2FF` through the new `LegacyHDF5`
  attribute of the nf2ff XML file. See *Upgrade notes*.
- **Simulation directory cleanup no longer deletes the directory.**
  `CleanupSimPath()` (Octave/Matlab) and `cleanup=True` in Python's `FDTD.Run()`
  now remove only known openEMS output files. Pointing `Sim_Path` at `$HOME`, or
  any other directory that matters, no longer destroys its contents. Generic
  `*.h5` files are only removed when they carry the `openEMS_HDF5_version` root
  attribute, so user-supplied HDF5 files such as mode files survive.
- Command-line argument parsing was rewritten. Options are declared by the
  module that uses them rather than in `openems.cpp`, which is what makes
  `SetLibraryArguments()` possible.
- The Gaussian excitation now ends at exactly zero, and the excitation types
  were renamed more descriptively.
- Frequency-domain dump files get more readable names, and HDF5 dumps carry more
  metadata attributes.
- `boost/program_options.hpp` was removed from the public `openems.h`.
- The `INVALID` lumped-element type was removed, following the same change in
  CSXCAD.
- Octave/Matlab docstrings were reformatted as Markdown so that the online
  function reference can be generated from them.
- **Python packaging modernised**: `pyproject.toml`, installable with `pip`,
  dynamic versioning via `setuptools_scm`, and more robust detection of an
  installed CSXCAD.
- Internally, the multi-dimensional field arrays were replaced by a new
  `ArrayLib`, and the engine, operator and their extensions converted to it.
- Default thread counts (multithreaded engine, nf2ff, SAR) now respect CPU
  affinity and cgroup CPU quotas (Linux only) instead of always using every
  CPU of the host, so a container or systemd unit with a CPU limit no longer
  oversubscribes it. They also follow the `numThreads` option of a run: the
  field dumps, and the NF2FF and SAR calculations of the same Python process.
- Python `CalcNF2FF()` reads an existing result file by default
  (`read_cached=True`), as its docstring already stated and as the Octave
  `CalcNF2FF` (`'Mode', 0`) always did. Pass `read_cached=False` to force
  recalculation.

### Fixed

- **`DebyeMaterial` diverged** once `sum(eps_delta)` approached `epsilon`, and did
  so silently -- the NaN energy satisfied the end criteria, so the run reported a
  normal finish. Its branch carries no inductance, so integrating it like the
  Drude/Lorentz branch put the update's root on -1. It now integrates the pole's
  capacitor voltage, in its own extension pair; `eps_delta` is no longer limited,
  and a pole shorter than three timesteps is refused with a warning (#229).
- Python: a `ContinuousStructure` handed to `SetCSX()` is no longer destroyed
  twice. `SetCSX()` takes ownership, which the binding now states, and
  `GetCSX()` no longer leaks a fresh structure per call. Requires a CSXCAD
  providing `CSObject`. See *Upgrade notes*.
- Python: `GetCSX()` returned an empty list after the structure had been read
  with `ReadFromXML()`, and a wrapper could dangle after `Reset()`.
- UPML: copy-paste errors in the update coefficients (#221).
- Tutorial `CRLH_LeakyWaveAnt.m`: the ground plane was added at the same
  priority as the substrate that spans z=0 as well, so it lost the tie and
  never made it into the operator.
- Modes higher than 0 in the parallel-plate direction were not excited
  correctly.
- The mode-match probe coordinates now match the excitation coordinates.
- nf2ff: `m_maxDir` was wrong for a radius other than 1.
- A steady-state engine extension could be freed twice on shutdown, and an
  operator extension that was never initialised could be freed invalidly. An
  extension that finds nothing to do — a conducting sheet without a primitive,
  for example — is now dropped instead of being kept and run empty.
- `Dmax` is a linear power quantity and was added to a dB value without
  conversion in the patch-antenna tutorials.
- Lumped RLC: the auxiliary-differential-equation update had several bugs, and
  `C = 0` was not handled.
- Python: `Run()` failed on a relative `sim_path`, and on one containing
  symlinks, with an assertion; both work now.
- Octave: an oct-file left over from an older Octave version is rebuilt
  instead of failing the run with "failed to load" or, on Windows, "the
  specified module could not be found" (#318).
- Octave/Matlab: paths containing spaces are quoted for the binary and the log
  file, and HDF5 detection in `setup.m` was improved and is now tested in CI.
- Python: `SetCustomExcite` encoding, and argument parsing with several
  `openEMS()` instances in one process.
- The excitation amplitude was ignored by `AddCoaxialPort` (`'ExciteAmp'`) in
  Octave/Matlab and by the waveguide ports (`excite`) in Python: any non-zero
  value excited with amplitude 1.
- Python: a port with the number of an existing port now raises `ValueError`.
  Both ports wrote their probes to the same files and corrupted them.
  Octave/Matlab already rejected this.
- Octave: `plotRefl` died with "vertical dimensions mismatch" instead of
  drawing the Smith chart, because it added the trace after the legend and
  Octave's legend autoupdate could not append it (#172).
- B-field dumps (`DumpType` 5/15) were not placed on the dual time/mesh like
  H-field dumps, despite reading the same dual-grid values: values were
  labelled half a cell and half a timestep off.
- Six of the nine steady-state detection probes sat on the first mesh line of
  their direction (usually a field-free boundary) instead of a quarter/three
  quarters across, due to an integer-division bug.

### Build

- C++11 is now required, and CMake 3.1 or newer.
- VTK 9 and newer are supported without deprecated names.
- Windows: builds via vcpkg manifest with MSVC and clang-cl under Visual
  Studio 2022; the `openEMS` and `nf2ff` import libraries are installed to
  `lib/`.
- Builds on ppc64le.
- Two knobs for comparing the output of two builds bit by bit, both off the
  default path: debug builds compile with `-ffp-contract=off` on GCC and
  Clang, and the new `ENABLE_FLUSH_TO_ZERO` CMake option can be set to `OFF`
  to keep denormals in the engines.
- The `WITH_MPI` CMake option and the `--with-MPI` option of
  `update_openEMS.sh` were removed.
- CI covers Linux, macOS, FreeBSD and Windows, and compiles with warnings
  enabled.

### Upgrade notes

- **Rebuild all components together.** The CSXCAD `CSObject` change alters the
  layout of every class deriving from it. The soname is unchanged and will not
  catch a partial rebuild. This release needs a CSXCAD that provides `CSObject`.
- A Python script that used a CSXCAD wrapper after its C++ object had been
  destroyed now stops with a `RuntimeError` instead of reading freed memory.
- Scripts that relied on `cleanup` wiping the whole simulation directory now
  keep any file that is not recognised openEMS output. This is deliberate.
- The bundled phantoms moved from `matlab/Tutorials/phantoms/` to
  `resources/phantoms/`, installed under `share/openEMS/`.
- A tool that reads nf2ff result files directly has to handle the compound
  complex datasets described above; `nf2ff_results` (Python) and `ReadNF2FF`
  (Matlab) read both formats, `ReadNF2FF` under Octave only the legacy one.
  Files written by the Octave/Matlab interface are unchanged.
- Octave/Matlab scripts calling `SetupMPI` fail, as the function is gone; drop
  the call. `RunOpenEMS` warns about a `Settings.MPI` field and runs the
  multithreaded engine instead.

## Older releases

Releases v0.0.32 (2013-11-27) through v0.0.36 (2023-10-22) were not recorded
here. See the [commit history](https://github.com/thliebig/openEMS/commits/master)
or compare two tags, for example
[`v0.0.35...v0.0.36`](https://github.com/thliebig/openEMS/compare/v0.0.35...v0.0.36).

The entries below are the original `NEWS` file, kept verbatim.

### v0.0.31

- nf2ff: calculate circular polarization
- improvements to calcPort
- allow 1D and 2D lumped ports
- improvements to SAR calculations
- curve primitives and port fixes & improvements
- FDTD operator now supports different material averaging methods
- support for full multi-polar Lorentz/Drude/Debye dispersive material types
- new ports for waveguides (rectangular and circular waveguides)
- improved PEC debugging
- improvements/simplifications in plotting far-fields (thanks to Stefan)
- new tutorials and examples
- many fixes and updates

### v0.0.30

- meshing improved with new detect edges and new smoothing capabilities
- new calcPort function for simplified port analysis
- cylindrical mesh improvement by considering 360° rotation symmetry
- support for harminv on all platforms
- update to auto-regressive model for voltage/current probes
- new SAR calculation options, incl. 1g/10g averaging
- support for a new primitive: polyhedron
- CAD import: STL/PLY surface solids supported (matlab: ImportSTL / ImportPLY)
- CAD export: STL/PLY export (using AppCSXCAD)
- lot of minor fixes and updates

### v0.0.29

- Cylindrical sub-grids now fully support alpha-graded meshes
- Property Electrode has been renamed to Excitation
    This doesn't have any effect on the Matlab/Octave interface,
    but old *.xml files cannot be run with a current openEMS/CSXCAD version.
- Overall memory usage reduced during pre-processing
- New excitation: Total-field/scattered field (TFSF)
- New tutorial on radar cross section on a metallic sphere using the TFSF excitation
- official support for 64-bit windows version
- check for engine extensions MPI compatibility
- CSXCAD: support for new CSXGeomPlot export options (see help for more infos)
