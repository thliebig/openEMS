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
- Python: ports and NF2FF boxes can be recreated after `ReadFromXML()`, for
  post-processing without rerunning the setup script. `Write2XML()` writes
  how they were created into a JSON file next to the XML, `model.json` for
  `model.xml` (also `WriteSetup()`; a file of that name that openEMS did not
  write stays as it is, with a warning); `ReadSetup()` creates them again from it, using the probes
  and excitations of the loaded structure and adding nothing to it (calling
  `Add*Port` again failed on the duplicate probe check, openEMS#234).
  `GetPorts()`, `GetPort()` and `GetNF2FFBoxes()` return them. Ports and
  boxes created directly from their classes are added with `AddPort()` and
  `AddNF2FFBox()`; without an openEMS object, `openEMS.setup_file.Setup`
  writes and reads the file.
- Python: `openEMS.results.Results` describes what to compute from a
  simulation and how to plot it: quantities (`S`, `Zin`, `P_acc`, port
  voltages and currents, probes, far-field cuts, `Dmax`, efficiency, RCS,
  dump slices such as SAR, and arrays of your own) give their data with
  `GetXY()`/`GetMap()`/`GetValue()`; figures of curves and maps (cartesian,
  polar, subplots, optionally over one shared x axis) are shown as tabs
  next to the structure in the CSXCAD viewer (`Show()`, `AddToViewer()`;
  `Figure.Draw()` gives a plain matplotlib figure), where the figure and
  curve settings (title, axis labels and ranges, grid, legend, curve label,
  colour and line) are edited and go into the description. The description
  is stored in the setup file and restored with `Results.Load()`.
- Python: `GetExcitation()` returns the type and frequencies of the
  excitation.
- **Field results in the CSXCAD viewer** (`openEMS.Viewer`): `FieldSlices`
  (cutting planes through field and SAR dumps, with warp, contour lines and
  arrows; each plane a tree row to show or hide), `FieldIsoSurface` and `FarField` (a 3D pattern from `CalcNF2FF` on
  a full theta/phi grid) as viewer items, in linear or dB scale, optionally
  normalised (e.g. to the incident port voltage), animated over the phase,
  the time steps or the frequencies, with the value under the
  mouse. Their settings are part of the view state, so *Copy view as Python*
  records them. Eleven Python tutorials show their fields after simulating
  (off with `SHOW_FIELDS=0`).
- **Progress of long post-processing:** the NF2FF transformation
  (`CalcNF2FF()`, also behind the far-field quantities of `Results`) and the
  SAR averaging (`SAR_Calculation.CalcFromHDF5()`) show how far they have
  come once they take more than half a second: in the status bar of an open
  viewer window, which stays usable meanwhile, and on stderr (a line updated
  in place in a terminal, else one line when done). `openEMS.progress` does
  this for other computations too; C++: `nf2ff::GetProgress()` and
  `SAR_Calculation::GetProgress()`, to be read from another thread.
- **`openems-view <sim_path>`** (also `python -m openEMS.Viewer`) shows a
  finished simulation without its script: the structure, the figures
  `Results` showed and the 3D field items shown with them (`FieldSlices`,
  `FarField`, ... of a file, with their settings, in the script's view), and
  the other field dumps as items to switch on. It takes the
  view options of `csxcad-view` (`--set`, `--png`, `--describe`, ...) plus
  `--figures DIR`, so images of fields and plots can be made from the
  command line; wrong settings and paths are reported with the valid ones.
  For it, `Run()` writes the setup into the simulation path
  (`openEMS_setup.xml` and `.json`), and `Results.Show()`/`AddToViewer()`
  store their figures there, with the viewer's 3D items and view;
  `Results.Load()` restores them too.
- **Metal edges in the viewer:** `openems-view` shows the `PEC_dump.vtp` of
  `--debug-PEC` (`debug_PEC=True`) as the hidden item
  `results/debug/PEC_dump.vtp`, e.g. over the metals alone
  (`--set isolate=type:Metal`), to check how the mesh snaps them. The dump
  now records each edge's direction (cell array `direction`, colour with
  `color_by`) and its length unit (field data `LengthUnit`); ParaView reads
  it as before. `Horn_Antenna.py` shows it while it simulates (`SHOW_PEC=0`
  to skip): the staircase the mesh makes of the sloped horn wall.
- `--stdio-control` makes openEMS report its progress as status records on
  stdout and take commands from stdin, for a program that runs and shows a
  simulation: its time domain probe files, stop, write the frequency domain
  dumps now, and a new end criteria or max. number of timesteps while it
  runs. The end of stdin stops the simulation, with the results written.
- **`openems-run <file.xml>`** runs a simulation in a child process and
  shows it in a window: the progress, and in tabs the openEMS output, the
  energy decay against the end criteria and the port voltages and currents
  (any time domain probe) as they are written, with Stop (the results so
  far are written), Kill, "Dump FD now", and new end criteria or max.
  timesteps while it runs. It warns when the decay will not reach the end criteria
  in time, and offers more timesteps. Without a display it runs in the
  console, where Ctrl-C stops and a second Ctrl-C kills, and a line typed
  such as `end-criteria -40` is a command; `--json` writes the progress as
  data, for scripts. In a Python script,
  `Run(control='window')` or `'process'` (also the environment variable
  `OPENEMS_RUN_CONTROL`) runs its simulation this way and returns when it
  ends; a killed run raises `RuntimeError`, and `SetAbort()` and
  `RequestFDDump()` from another thread still reach it. With
  `Run(viewer=v)` (`control='viewer'`) the run shows in a dock of the window
  of the viewer `v`, next to the structure, and the window stays open for
  the results the script adds to it, `Results.Show(viewer=v)` for the
  figures, and after a kill or an error until it is closed; the metal edges
  of `debug_PEC=True` show up there as soon as they are written.
- `openems-view <sim_path> --run` runs the simulation first, in a dock of the
  viewer window as `Run(viewer=)` does (the metal edges of `--debug-PEC` as
  soon as they are written), and shows its field dumps and figures when it
  ends. After "Dump FD now" the frequency domain field dumps already show up
  while it runs.
- **Runs in the background**, e.g. for scripts and agents:
  `openems-run --detach <file.xml>` starts a run and returns at once;
  `openems-run --status SIM` prints its state (`--json` as data),
  `--send 'end-criteria -40' SIM` sends it a command (also `stop`, `kill`,
  `dump-fd`, `max-timesteps <n>`) and reports openEMS's answer, and
  `--attach SIM` follows it to its end, in the window or the console
  (`--timeout S` stops following). `openems-view SIM` shows a run going on
  there in its dock, and the results once it ends; closing the window leaves
  it running. Every run of `openems-run`, `openems-view --run` and
  `Run(control=...)` writes its status records (`openEMS_run.jsonl`) and its
  output (`openEMS_run.log`) into the simulation path and takes the commands
  appended to `openEMS_run.cmd` there, so it can be followed and controlled
  this way too. While it runs, a second run in that path, and `Run()` or its
  cleanup there, stop with an error that says so.
- `openems-view --figures DIR` writes the values of each figure's curves and
  maps as JSON next to its PNG, as plotted.
- Octave/Matlab: `CalcNF2FF` and `CalcSAR` work with paths that contain
  spaces.

### Changed

- The Python bindings need Python 3.6 or newer (was 3.4).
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
- The setup is 5-10x faster on large models, most of it runs on all threads
  now, and openEMS prints how long it took.
- The setup needs less memory: per million cells the peak drops from 93 to
  51 MiB with `sse-compressed`, from 92 to 69 MiB with `basic`.
- D-, B- and J-field dumps hold their material in 4 bytes per cell during
  the run, instead of 12 per dump type.
- D- and J-field dumps show lumped elements and conducting sheets, e.g. the
  current through a lumped resistor, instead of the material around them.
- The progress line shows timesteps per second (`TS/s`) instead of seconds
  per timestep.
- The Python tutorials and examples show their structure with the CSXCAD
  viewer (`CSXCAD.Viewer.Show`), straight from memory instead of writing XML
  for AppCSXCAD, each with a baked-in view. Switch it on with the
  `show_structure` flag at the top of the script, or `SHOW_STRUCTURE=1`.
- The Python tutorials post-process with `openEMS.results.Results` instead
  of hand-written matplotlib code: Simple_Patch_Antenna, MSL_NotchFilter,
  StripLine2MSL, Rect_Waveguide, Circ_Waveguide, CRLH_Extraction,
  Helical_Antenna, Horn_Antenna, Conical_Horn_Antenna, Bent_Patch_Antenna,
  RadarUWBTutorial, Dipole_SAR, MRI_Loop_Coil, RCS_Sphere and the example
  rectangular_resonant_cavity. Where fields
  are shown, the figures are tabs next to them in one viewer window;
  Conical_Horn_Antenna shows its 3D pattern there instead of a matplotlib
  surface plot.
- The Python tutorials run their simulation in their viewer window, with
  its progress, energy decay and Stop next to the structure, and show their
  figures and fields in the same window afterwards: `run_control` at the
  top of each script, or `OPENEMS_RUN_CONTROL` (`window` for a run window of
  its own, `process` for the console, `none` for the script's own process
  as before).
- The viewer's Python packages: `pip install openEMS[gui]` (`[viewer]`: vtk
  only) from the sources, and `update_openEMS.sh --python` installs vtk and
  PySide6 into its venv (with a warning where pip has none for the
  platform). A simulation runs without them.
- The NF2FF far-field calculation is much faster.

### Fixed

- `Write2XML()` wrote the excitation frequencies, the timestep and its
  factor, the max. time and the multigrid radii with only 6 significant
  digits, and the Mur phase velocity without its decimals, so a run of the
  XML could differ from the run of the script. Every number now reads back
  as the same value.
- Reading an XML file in a program whose locale uses a decimal comma, e.g.
  a Qt application in a German locale, read the excitation frequencies and
  other settings as 0. Numbers are now read with a decimal point whatever
  the locale, also where the `en_US.UTF-8` locale is not installed.
- Any field dump made the setup store the permittivity and permeability of
  every cell, about 24 bytes per cell more peak memory than needed; only D-
  and B-field dumps need them.
- More than 2^31 timesteps made the setup fail; the number is now limited to
  that.
- Python: numpy lost denormal values after `Run()`.
- Python: `Write2XML()` left out the `TimeStepFactor`, so a run from the
  written file used the full timestep.
- An end criteria of 0 (none, run all timesteps) read from an XML file, e.g.
  from Matlab/Octave, became the default -60 dB.
- Python: an option passed as `False` to `Run()`, e.g. `debug_PEC=False`,
  silently disabled all options after it.
- A node-interpolated B-field dump of a closed cylindrical mesh was zero on
  its first alpha line.
- An aborted simulation reports the abort, not the max. number of timesteps.
- An error during the setup or the run, e.g. out of memory or an unknown
  `--engine`, no longer terminates the process: openEMS ends with an error
  message, Python raises a `RuntimeError`.
- Simulations with more than about 1.4 billion mesh nodes corrupted memory,
  and several counts and dumps were wrong above 2 to 4 billion nodes.
- A SAR dump needs 24 bytes per dumped cell and frequency less memory.
- `Write2XML()` crashed when no excitation or no structure was set.
- A delayed excitation injected its first sample before the delay.
- Lumped RLC elements (series, or parallel with an L and no C) could turn the
  fields into NaN at random with any excitation but the Gaussian pulse (#255).
- A sine excitation could miss its frequency slightly and never reach the
  steady state.
- Python: a second `Run()` in the same script printed the timestep and other
  numbers of its setup with two decimals, e.g. `Timestep (s): 0.00` (#256).
- `--disable-dumps` (`disable_dumps=True`) made a run with a frequency domain
  field dump fail at its end.
- A series lumped RL element (no C) made the fields grow again late in a
  simulation, with any R exponentially until they exploded (#241).
- On a closed cylindrical mesh including r=0, E_z on the axis took one alpha
  current twice: a field that has no E_z there, e.g. of two opposite sources,
  put up to about 0.5 % of its source voltage on the axis.
- A conducting sheet with a zero conductivity or thickness, or with a 3D
  primitive, reports its fallback to PEC once, not once for every mesh edge.

### Build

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

### Upgrade notes

- **Rebuild the Python bindings** together with openEMS.
- `basic`, `sse` and `sse-compressed` use all threads now; for one thread
  pass `--numThreads=1` (`numThreads=1`). The uncompressed SSE engine is
  gone.
- `Write2XML('model.xml')` also writes the ports and NF2FF boxes to
  `model.json` next to it, and `Run()` writes `openEMS_setup.xml` and
  `openEMS_setup.json` into the simulation path. A file of yours with such a
  name is left as it is, with a warning.
- The Python tutorials show their structure and results in the viewer, which
  needs `vtk` and `matplotlib`, and `PySide6` (`PySide6-Essentials`) for its
  window (`pip install openEMS[gui]`). Without a display they warn and go on.
  With matplotlib alone they run as well: without the 3D views, with their
  figures in matplotlib windows, as `Results.Show()` shows them without `vtk`.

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
