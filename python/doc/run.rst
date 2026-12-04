.. _python_run:

Running and Controlling a Simulation
------------------------------------

``Run()`` runs a simulation in the script's own process and prints a
progress line every few seconds. With run control it runs in a child process
instead, which can be watched and controlled:

.. code-block:: python

    FDTD.Run(Sim_Path, cleanup=True, control='window')

``control='window'`` opens a window with the progress and three tabs: the
openEMS output, the energy decay against the end criteria, and the time
domain probes as openEMS writes them, at first the port voltages (check
others, such as the currents, in the list). *Stop* ends the run with the
results so far written, *Kill* ends the process at once, *Dump FD now* writes
the frequency domain field dumps with the results so far, and the end
criteria (also by dragging its line in the plot) and the max. number of
timesteps can be edited while it runs: an edit shows in bold and as a dotted
line in the plot, and reaches openEMS on *Apply* (*Revert* drops it). When
the decay will not reach the end criteria within the max. timesteps, the
window says so and offers more. The
window closes when the run ends, and the script goes on with its
post-processing; with *Keep open* checked it stays, and the script goes on
once it is closed. Closing it during the run asks whether to stop or kill
the run; when the run ends meanwhile, the question goes away and the window
closes at the end as always, or stays with *Keep open*.

``control='process'`` runs in a child process without a window: the output
goes to the console, Ctrl-C stops the run with its results written, a second
Ctrl-C kills it. Unlike a run in the script's process, a killed run or a crash
of the engine leaves the script, or the Jupyter kernel, alive.

``control='viewer'`` with ``Run(..., viewer=v)`` shows the run in a dock
"Simulation" of the window of the viewer ``v``, stacked with its info, next
to the structure; the window stays open when the run ends, the script adds
its results to the viewer, and ``Results.Show(viewer=v)`` (or ``v.Show()``)
shows them in that window. A run killed or failed in the dock keeps the
window open, with its output, until it is closed; then ``Run()`` raises (or
returns the setup error code) as without a viewer. A viewer makes
``'viewer'`` the default; ``'window'`` gives the run a window of its own all
the same. The metal edges of ``debug_PEC=True`` (``PEC_dump.vtp``) show up in
the viewer as soon as openEMS has written them, as the item
``results/debug/PEC_dump.vtp`` to hide or remove; they need a view of their
own (from the top, cut, the metal only as edges): ``Horn_Antenna.py`` shows
them in one while it simulates, and the view of its results afterwards.
The Python tutorials do it this way:

.. code-block:: python

    viewer = Viewer(CSX)
    FDTD.Run(Sim_Path, cleanup=True, viewer=viewer)   # control='viewer' with a viewer
    res = Results(FDTD, Sim_Path)
    # ... figures, fields: viewer.AddItem(...)
    res.Show(viewer=viewer)                            # the same window

The environment variable ``OPENEMS_RUN_CONTROL`` (``viewer``, ``window``,
``process`` or ``none``) does the same for scripts that do not pass
``control``. The tutorials pass the switch ``run_control`` from the top of
the script, by default ``'viewer'``, which the variable overrides:

.. code-block:: bash

    OPENEMS_RUN_CONTROL=window python3 Simple_Patch_Antenna.py    # a run window of its own
    OPENEMS_RUN_CONTROL=process python3 Simple_Patch_Antenna.py   # in the console
    OPENEMS_RUN_CONTROL=none python3 Simple_Patch_Antenna.py      # in the script's process

``'viewer'`` without a viewer, or without its GUI (PySide6 and a display),
runs as ``'window'``; without a display, or with ``CSXCAD_VIEWER_OUTPUT`` set
(images instead of windows), ``'window'`` runs as ``'process'``.

The setup goes to the child as ``openEMS_setup.xml`` in the simulation path,
written by ``Write2XML()``. Everything else stays as with a run in the
script's process: ``Run()`` returns the same values, a setup error returns
its code, a killed run raises ``RuntimeError``, and ``SetAbort()`` and
``RequestFDDump()`` from another thread reach the child.

openems-run
^^^^^^^^^^^

``openems-run`` runs an XML file (``Write2XML``, or ``WriteOpenEMS`` of the
Octave interface) or the setup ``Run()`` left in a simulation path, in the
window or, without a display, in the console. openEMS options go after the
file:

.. code-block:: bash

    openems-run /tmp/Simp_Patch                       # again, in the window
    openems-run --cleanup sim/model.xml --engine=gpu   # old results removed first
    openems-run --no-gui sim/model.xml -v              # in the console
    openems-run --json sim/model.xml                   # the progress as JSON lines

Its exit status is 0 when the results are written (also after Stop), 1 when
openEMS failed, 2 for wrong arguments, 3 when killed and 4 when a run it
follows goes on (``--attach`` below). In the console, a
line typed, or written to its stdin by a program, goes to openEMS as a
command (see below), e.g. ``end-criteria -40``; the end of its stdin does not
stop the run.

``openems-view SIM_PATH --run`` does the same in a dock of the viewer window,
as ``Run(viewer=)`` does, and shows the field dumps and figures when the run
ends; after *Dump FD now*
the frequency domain dumps show up while it runs. In Octave or Matlab,
``RunOpenEMS`` uses ``openems-run`` with ``Settings.RunControl = 'window'``
(or ``'process'``), or with ``OPENEMS_RUN_CONTROL`` (``viewer`` runs as
``window`` there).

In the background
^^^^^^^^^^^^^^^^^

Every run with run control (``openems-run``, ``openems-view --run``,
``Run(control=...)``) writes three files into its simulation path, so that it
can be followed and controlled from anywhere else, e.g. a second terminal, a
script, or an AI agent whose commands may not block for long:

========================= =====================================================
file                      content
========================= =====================================================
``openEMS_run.jsonl``     the status records, one JSON object per line: first
                          ``runner`` (``pid``, ``host``, ``started``,
                          ``xml``, ``command``), then those of the protocol
                          below (the progress at most once a second, and
                          every one with an energy estimate), last ``exit``
                          (``exit_code``, ``killed``, ``outcome``: ``ok``,
                          ``error`` or ``killed``, ``status``: the exit
                          status of ``openems-run``, ``message``)
``openEMS_run.log``       the console output of openEMS
``openEMS_run.cmd``       a line appended to it is a command to the run: those
                          of the protocol, and ``kill``
========================= =====================================================

``openems-run`` uses them:

.. code-block:: bash

    openems-run --detach sim/model.xml --engine=cpu   # start it, return at once
    openems-run --status sim                          # its state now; --json: as data
    openems-run --send 'end-criteria -40' sim         # a command, with openEMS's answer
    openems-run --send stop sim                       # stop it, the results are written
    openems-run --attach sim                          # follow it to its end, in the window
    openems-run --attach --no-gui --timeout 600 sim   # ... or the console, for 10 minutes

``--attach`` ends with the exit status of the run, or 4 if it still runs
(after ``--timeout``, Ctrl-C or closing the window, none of which stops it).
``openems-view sim`` shows a run going on there in its dock, as with
``--run``, and its results once it has ended; closing the window leaves it
running. A script started with ``OPENEMS_RUN_CONTROL=process`` can be
followed the same way.

While a run goes on, a second one in the same simulation path is refused,
and so are ``Run()`` and its cleanup there. A runner that is gone without
saying so (killed, the computer switched off) no longer counts after 30
seconds: it touches its status file every few seconds while it runs.

The protocol
^^^^^^^^^^^^

openEMS started with ``--stdio-control`` writes status records on stdout,
each a line ``@openEMS {json}`` between its normal output, and reads commands
from stdin, one per line; ``openems-run --json`` writes just the records. Any
program, or an agent, can run openEMS this way.

=========== ===================================================================
record      fields
=========== ===================================================================
hello       ``protocol`` (1), ``version``, ``pid``
phase       ``phase``: ``read``, ``setup``, ``run``, ``postprocess``, ``done``
setup       ``cells``, ``lines``, ``timestep``, ``nyquist``, ``max_timesteps``,
            ``end_criteria_dB``, ``excitation``, ``engine``, ``threads``,
            ``setup_time``
probe       ``name``, ``file`` (in the simulation path), ``quantity``
            (``voltage``, ``current``, ``E-field``, ``H-field``), ``columns``,
            ``interval``: one for each time domain probe, once its file is
            opened for the run; it gets a line every ``interval`` timesteps
            from then on (:class:`openEMS.run.ProbeFile` reads them)
progress    ``t``, ``ts``, ``ts_per_s``, ``mcells_per_s``, ``max_timesteps``,
            ``end_criteria_dB``; ``energy`` and ``decay_dB`` with a new energy
            estimate, ``decay``: ``[[ts, dB], ...]`` of every estimate since
            the last record (at most 20, evenly picked; ``steady_state_dB``
            with the steady state detection); at most 10 per second
fd_dump     ``ts``: the frequency domain dumps were written on request
ack         ``cmd``, ``value``: a command applied
error       ``kind`` (``command``, ``setup`` with ``code``, ``exception``),
            ``message``
end         ``reason`` (``end_criteria``, ``max_timesteps``, ``stopped``),
            ``ts``, ``t``, ``decay_dB``, ``max_timesteps``,
            ``end_criteria_dB``
=========== ===================================================================

=========================== ===================================================
command                     effect
=========================== ===================================================
``stop``                    end the run, the results so far are written
``dump-fd``                 write the frequency domain dumps now
``end-criteria <dB>|none``  new end criteria, e.g. ``-40``; ``none`` runs all
                            timesteps
``max-timesteps <n>``       new max. number of timesteps, above the current
                            timestep; not above the setup's with a custom
                            excitation, which is sampled only that far
``status``                  a progress record now
=========================== ===================================================

The end of stdin is a stop, so a program that started openEMS and is gone
leaves no simulation running. A wrong command gets an error record that names
the valid ones.

API
^^^

.. automodule:: openEMS.run
    :members: RunControl, AttachedRun, RunState, RunFiles, ProbeFile, LiveRun, CheckNoLiveRun, ControlMode,
              OptionsToArgs, ArgsToOptions, SetupXML

.. autoclass:: openEMS.Viewer.RunPanel.RunPanel

.. autofunction:: openEMS.Viewer.RunPanel.RunWindowed

.. autofunction:: openEMS.Viewer.RunPanel.RunInViewer
