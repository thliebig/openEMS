# openEMS

openEMS is a free and open electromagnetic field solver using the FDTD method,
for antennas, RF and microwave circuits, waveguides, radar cross section and
SAR. A simulation is a Python script: [CSXCAD](https://pypi.org/project/CSXCAD/)
describes the geometry, the materials and the mesh, openEMS adds excitation,
boundary conditions and ports, runs the simulation and evaluates it.

    pip install openEMS

On Linux x86_64 the GPU engine (`engine='gpu'`) works with NVIDIA and AMD GPUs;
the drivers are enough.

`help(CSXCAD)` explains the geometry model and `help(openEMS)` how a simulation
script is put together.

* [Documentation](https://docs.openems.de/), with the
  [Python tutorials](https://docs.openems.de/en/latest/python/openEMS/Tutorials/index.html)
* [Source code](https://github.com/thliebig/openEMS-Project)
* [Discussions](https://github.com/thliebig/openEMS-Project/discussions)

AppCSXCAD, the viewer of the geometry, is not part of the Python packages.
