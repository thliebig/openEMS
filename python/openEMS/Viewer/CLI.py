# -*- coding: utf-8 -*-
#
# Copyright (C) 2026 Thorsten Liebig (Thorsten.Liebig@gmx.de)
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

"""openEMS.Viewer.CLI
The ``openems-view`` command: a finished simulation, without its script.

It reads the setup :meth:`openEMS.openEMS.openEMS.Run` wrote into the
simulation path (``openEMS_setup.xml`` and ``.json``), recreates the ports,
NF2FF boxes and the figures of :class:`openEMS.results.Results`, the 3D items
the script showed with them (with their settings, in its view), adds the
other HDF5 field dumps found there as hidden :class:`FieldSlices` (shown with the
view key ``visible`` or in the tree) and the metal edges of ``--debug-PEC``
(``PEC_dump.vtp``), also hidden, and then opens the GUI or writes the
outputs, with the view and output options of ``csxcad-view``.

With ``--run`` it runs the simulation first, in the dock "Simulation" of
the window (see :mod:`openEMS.run`), and adds the results when the run ends.
A run going on in the simulation path, started elsewhere, shows in that
dock the same way (:class:`openEMS.run.AttachedRun`).
"""

import argparse
import glob
import json
import os
import sys
import warnings

DESCRIPTION = 'View a finished openEMS simulation: structure, field dumps and figures.'
EPILOG = """\
SIM_PATH is the simulation path (Run() writes openEMS_setup.xml and .json
there) or an XML file written by Write2XML. The 3D items the script showed
come back as it showed them, in its view; the other field dumps are items
below results/fields, hidden at first; --describe lists them with their
settings.
The metal edges of a run with debug_PEC=True (PEC_dump.vtp) are the hidden
item results/debug/PEC_dump.vtp.
A run going on in SIM_PATH (openems-run --detach, Run(control=...) of a
script) shows in the dock "Simulation", and its results once it has ended;
closing the window leaves it running.
The view options are those of csxcad-view (--list-view-keys explains them).

examples:
  openems-view /tmp/Simp_Patch --describe
  openems-view /tmp/Simp_Patch --figures figures/
  openems-view /tmp/Simp_Patch --png Et.png --set view=+z --set 'visible={"results/fields/Et": true}'
  openems-view /tmp/Simp_Patch --png Ez.png --set 'visible={"results/fields/Et": true}' \\
      --set 'items={"results/fields/Et": {"quantity": "z", "scale": "log"}}'
  openems-view /tmp/Simp_Patch --png pec.png --set isolate=type:Metal \\
      --set 'visible={"results/debug/PEC_dump.vtp": true}'
  openems-view /tmp/Simp_Patch --run --engine=gpu   (run it first, openEMS options after --run)
"""


def _Parser():
    from CSXCAD.Viewer.CLI import AddViewArguments
    p = argparse.ArgumentParser(prog='openems-view', description=DESCRIPTION, epilog=EPILOG,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('sim_path', nargs='?', help='simulation path, or an XML file written by Write2XML')
    AddViewArguments(p)
    p.add_argument('--figures', metavar='DIR', help='write every figure as PNG into DIR, and the data of '
                                                    'its curves and maps as JSON next to it')
    p.add_argument('--no-fields', action='store_true', help='do not add the field dumps')
    p.add_argument('--cleanup', action='store_true',
                   help='with --run: remove the known openEMS output files from the simulation path first')
    p.add_argument('--run', nargs=argparse.REMAINDER, metavar='OPENEMS_OPTION',
                   help='run the simulation first, in a dock of the window, and show its results when it '
                        'ends; the rest of the command line are openEMS options, e.g. --run --engine=gpu')
    return p


def _SimDir(sim_path):
    """ The simulation path of `sim_path`, a simulation path or an XML file in one. """
    return sim_path if os.path.isdir(sim_path) else os.path.dirname(os.path.abspath(sim_path))


def Load(sim_path):
    """ Load(sim_path)

    The simulation in `sim_path` (or of an XML file written by
    ``Write2XML``): ``(FDTD, results, sim_dir)``, the openEMS object with
    its ports and NF2FF boxes, the :class:`~openEMS.results.Results` stored
    with it (None if none) and the directory of the result files.
    """
    from openEMS.openEMS import openEMS
    from openEMS import setup_file
    from openEMS.run import SetupXML
    from CSXCAD.Viewer.CLI import ErrorText
    xml = SetupXML(sim_path)
    sim_dir = os.path.dirname(xml)
    FDTD = openEMS()
    FDTD.ReadFromXML(xml)
    sidecar = setup_file.SetupFileName(xml)
    results = None
    if os.path.isfile(sidecar):
        # a fault in the setup file costs its ports or figures, not the view
        # of the structure and the field dumps
        name = os.path.basename(sidecar)
        try:
            FDTD.ReadSetup(sidecar)
        except Exception as err:
            warnings.warn('{}: no ports and NF2FF boxes: {}'.format(name, ErrorText(err)))
            return FDTD, None, sim_dir
        try:
            with open(sidecar, encoding='utf-8') as f:
                stored = 'results' in json.load(f)
            if stored:
                from openEMS.results import Results
                results = Results.Load(FDTD, sim_dir, sidecar)
        except Exception as err:
            warnings.warn('{}: no stored figures: {}'.format(name, ErrorText(err)))
            results = None
    return FDTD, results, sim_dir


def FieldDumps(CSX, sim_dir, fd_only=False):
    """ FieldDumps(CSX, sim_dir, fd_only=False)

    The HDF5 files of the field (and SAR) dumps of `CSX` in `sim_dir`;
    `fd_only`: the frequency domain dumps only. """
    from CSXCAD.CSProperties import PropertyType
    out = []
    for prop in CSX.GetAllProperties():
        if prop.GetType() & PropertyType.DUMPBOX and (not fd_only or prop.GetDumpType() >= 10):
            fn = os.path.join(sim_dir, prop.GetName() + '.h5')
            if os.path.isfile(fn) and fn not in out:
                out.append(fn)
    if fd_only:
        return out
    # e.g. SAR_Calculation results next to them
    for fn in sorted(glob.glob(os.path.join(sim_dir, 'SAR*.h5'))):
        if fn not in out:
            out.append(fn)
    return out


def DebugFiles(sim_dir):
    """ The metal edges openEMS wrote into `sim_dir` with ``--debug-PEC``
    (one file per multigrid level). """
    return sorted(glob.glob(os.path.join(sim_dir, 'PEC_dump*.vtp')))


def ShowDebugFiles(v, sim_dir, since=None, visible=True, render=True):
    """ ShowDebugFiles(v, sim_dir, since=None, visible=True, render=True)

    Add the metal edges openEMS wrote into `sim_dir` with ``--debug-PEC``
    (written after `since`, a :func:`time.time`, if given) to the viewer `v`
    as items below ``results/debug``; one there already (e.g. of an earlier
    run) is replaced. `visible` None: shown as the one replaced was, else
    hidden. Returns the items.
    """
    items = []
    for fn in DebugFiles(sim_dir):
        if since is not None and os.path.getmtime(fn) < since - 1:
            continue   # of an earlier run
        path = 'results/debug/' + os.path.basename(fn)
        shown = visible
        if path in v.GetItems():
            if visible is None:
                shown = v.GetVisible(path)
            v.RemoveItem(path, render=False)
        try:
            items.append(v.AddFile(fn, group='results/debug', visible=bool(shown), render=False))
        except Exception as err:
            warnings.warn('{}: not shown: {}'.format(os.path.basename(fn), err))
    if items and render:
        v.Render()
    return items


def AddResults(v, FDTD, results, sim_dir, args, visible=None):
    """ AddResults(v, FDTD, results, sim_dir, args, visible=None)

    Add the results of the simulation in `sim_dir` to the viewer `v`: the
    field dumps as hidden :class:`FieldSlices` (unless ``args.no_fields``;
    `visible` maps a tree path to its visibility), the metal edges of
    ``--debug-PEC`` (hidden, or as shown already, see :func:`ShowDebugFiles`)
    and the figures of `results`. Returns the messages of view settings that
    do not fit.
    """
    from CSXCAD.Viewer.CLI import ViewFromArgs, ItemSettings, UnknownPaths
    visible = visible or {}
    with ItemSettings() as wrong:   # the view's settings of the items added here
        if results is not None:
            # the figures, and the 3D items the script showed with their settings
            results.AddToViewer(v, store=False, skip_failed=True)
        if not args.no_fields:
            from openEMS.Viewer import FieldSlices
            from openEMS.Viewer.Item import FieldItem
            shown = {os.path.realpath(it.GetFile()) for it in v.GetItems().values()
                     if isinstance(it, FieldItem) and it.GetFile()}
            for fn in FieldDumps(FDTD.GetCSX(), sim_dir):
                if os.path.realpath(fn) in shown:
                    continue   # the script showed it
                try:
                    v.AddItem(FieldSlices(fn), visible=False, render=False)
                except Exception as err:   # e.g. a dump of another layout
                    warnings.warn('{}: not shown: {}'.format(os.path.basename(fn), err))
        ShowDebugFiles(v, sim_dir, visible=None, render=False)
        for path, shown in visible.items():
            if shown and path in v.GetItems():
                v.SetVisible(path, True, render=False)
    return wrong.errors + UnknownPaths(v, ViewFromArgs(args))


def RunAndShow(v, FDTD, results, sim_dir, args, rc=None):
    """ RunAndShow(v, FDTD, results, sim_dir, args, rc=None)

    ``openems-view --run``: run the simulation in the dock "Simulation" of
    the window of the viewer `v` (see
    :func:`openEMS.Viewer.RunPanel.RunInViewer`, as ``Run(viewer=)`` does),
    then add its results to `v` and show them there until the window is
    closed. Returns the exit status of ``openems-run``. After "Dump FD now"
    the frequency domain dumps show up from copies: openEMS writes them again
    at the end, which an open file could keep it from. With `rc`, an
    :class:`openEMS.run.AttachedRun`, it follows a run going on in `sim_dir`
    instead; closing the window leaves that run going on.
    """
    import shutil
    import tempfile
    from openEMS import run
    from openEMS.Viewer import FieldSlices
    from openEMS.Viewer.RunPanel import RunInViewer
    from CSXCAD.Viewer import GUI
    if rc is None:
        xml = run.SetupXML(args.sim_path)
        if args.cleanup:
            run.CleanupForRun(sim_dir, xml)
        rc = run.RunControl(xml, sim_dir, args.run)
    snapshots = {}   # tree path -> item from a copy
    snapshot_dir = []

    def on_fd_dump(ts):
        if args.no_fields:
            return
        if not snapshot_dir:
            snapshot_dir.append(tempfile.mkdtemp(prefix='openems-view-'))
        # a folder per dump: the file name (and so the tree path) stays, and
        # no file is overwritten that may still be open
        folder = os.path.join(snapshot_dir[0], str(ts))
        os.makedirs(folder, exist_ok=True)
        for fn in FieldDumps(FDTD.GetCSX(), sim_dir, fd_only=True):
            copy = os.path.join(folder, os.path.basename(fn))
            try:
                shutil.copyfile(fn, copy)
                shown = False
                for path, item in list(snapshots.items()):
                    if os.path.basename(item.source.path) == os.path.basename(fn):
                        shown = v.GetVisible(path)
                        v.RemoveItem(path, render=False)   # closes its file
                        del snapshots[path]
                item = v.AddItem(FieldSlices(copy), visible=shown, render=False)
                snapshots[item.GetPath()] = item
            except Exception as err:
                warnings.warn('{}: not shown: {}'.format(os.path.basename(fn), err))
        v.Render()

    try:
        status = RunInViewer(rc, v, name='openems-view', on_fd_dump=on_fd_dump)
        shown = {path: v.GetVisible(path) for path in snapshots}
        for path in list(snapshots):
            v.RemoveItem(path, render=False)
        snapshots.clear()
        if rc.state.Outcome() == 'ok':
            for e in AddResults(v, FDTD, results, sim_dir, args, visible=shown):
                print('openems-view: {}'.format(e), file=sys.stderr)
        if GUI.OpenWindow(v) is not None:   # not closed during the run
            v.Show(gui=True, block=True)
    finally:
        for d in snapshot_dir:
            shutil.rmtree(d, ignore_errors=True)
    if rc.attached and status == run.EXIT_RUNNING:
        return 0   # closed while watching: the run goes on
    return status


def Main(argv=None):
    """ Entry point of ``openems-view``; returns the exit code. """
    from CSXCAD.Viewer.CLI import (ViewFromArgs, HasOutputs, WriteOutputs, ErrorText, KeyList, AddFiles,
                                   DisplayAvailable, NO_DISPLAY)
    args = _Parser().parse_args(argv)
    if args.list_view_keys:
        print(KeyList())
        return 0
    if args.sim_path is None:
        print('openems-view: give the simulation path', file=sys.stderr)
        return 2
    outputs = HasOutputs(args) or bool(args.figures)
    want_window = (not outputs or args.gui) and not args.offscreen
    if args.run is not None:
        from openEMS import run
        if outputs or args.offscreen or args.no_gui:
            print('openems-view: --run shows the run in the window, not with images or files to write, '
                  '--offscreen or --no-gui; write them with a second openems-view after the run, or run '
                  'without a window with openems-run --no-gui', file=sys.stderr)
            return 2
        if not run.HaveDisplay():
            print('openems-view: --run needs a window: {}; openems-run --no-gui runs without one'.format(
                run.DisplayProblem()), file=sys.stderr)
            return 1
        try:
            run.ArgsToOptions(args.run)
        except ValueError as err:
            print('openems-view: --run: {}'.format(err), file=sys.stderr)
            return 2
    elif args.cleanup:
        print('openems-view: --cleanup only goes with --run', file=sys.stderr)
        return 2
    from openEMS import run
    live = run.LiveRun(_SimDir(args.sim_path))
    if live is not None and args.run is not None:
        print('openems-view: {}; openems-view {} shows it'.format(
            run.BusyText(_SimDir(args.sim_path), live), args.sim_path), file=sys.stderr)
        return 2
    if want_window and not DisplayAvailable():
        print('openems-view: {}'.format(NO_DISPLAY), file=sys.stderr)
        return 1
    try:
        FDTD, results, sim_dir = Load(args.sim_path)
        from CSXCAD.Viewer import Viewer
        v = Viewer(FDTD.GetCSX(), offscreen=not want_window, name=os.path.basename(os.path.normpath(sim_dir)))
        if results is not None:
            results.ApplyView(v)   # as the script showed it; the options come on top
        v.SetState(ViewFromArgs(args), render=False)
        AddFiles(v, args)
    except (FileNotFoundError, ValueError, KeyError, TypeError, AttributeError, IndexError) as err:
        print('openems-view: {}'.format(ErrorText(err)), file=sys.stderr)
        return 1
    if args.run is not None:
        return RunAndShow(v, FDTD, results, sim_dir, args)
    if live is not None:
        if want_window and run.HaveDisplay():
            # the run in the dock, its results once it has ended
            return RunAndShow(v, FDTD, results, sim_dir, args, rc=run.AttachedRun(sim_dir))
        print('openems-view: a run is going on in {}, its results may be incomplete '
              '(openems-run --status {})'.format(sim_dir, sim_dir), file=sys.stderr)
    errors = AddResults(v, FDTD, results, sim_dir, args)
    if errors:
        for e in errors:
            print('openems-view: {}'.format(e), file=sys.stderr)
        return 1
    try:
        if args.figures:
            v.SaveFigures(args.figures, data=True)
        WriteOutputs(v, args, prog='openems-view')
    except (ValueError, KeyError) as err:
        print('openems-view: {}'.format(ErrorText(err)), file=sys.stderr)
        return 1
    if want_window:
        v.Show(gui=False if args.no_gui else None)
    return 0


if __name__ == '__main__':
    sys.exit(Main())
