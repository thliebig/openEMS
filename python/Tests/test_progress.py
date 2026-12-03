# -*- coding: utf-8 -*-
"""
Tests for openEMS.progress: the progress of a long computation after a run,
on stderr and in the status bar of an open viewer window.
"""

import contextlib
import io
import os
import tempfile
import threading
import unittest

from openEMS import progress

try:
    import vtk  # noqa: F401
    import PySide6  # noqa: F401
    HAS_GUI = True
except ImportError:
    HAS_GUI = False


class Test_Progress(unittest.TestCase):
    def test_run(self):
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            # short: quiet, the value back
            self.assertEqual(progress.Run('quick', lambda: 42), 42)
            self.assertEqual(err.getvalue(), '')
            # the exception of the computation, raised here
            with self.assertRaisesRegex(ValueError, 'broken'):
                progress.Run('broken', lambda: (_ for _ in ()).throw(ValueError('broken')))
            # long: polled, one line at the end (not a terminal); it runs until
            # polled three times, however long a busy machine takes for that
            polls = []
            polled = threading.Event()

            def poll():
                polls.append(1)
                if len(polls) == 3:
                    polled.set()
                return 0.5, 'step 1 of 2'
            with progress.Progress('slow', delay=0.05) as p:
                self.assertEqual(p.Run(lambda: polled.wait(30) and 'ok', poll, interval=0.05), 'ok')
        self.assertGreaterEqual(len(polls), 3)
        self.assertRegex(err.getvalue(), r'^slow: done in \d+\.\d s\n$')

    @unittest.skipUnless(HAS_GUI, 'vtk and PySide6 not available')
    def test_viewer(self):
        # in the status bar of the open viewer window, which handles its events meanwhile
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from PySide6.QtCore import QSettings
        from PySide6.QtWidgets import QWidget
        from CSXCAD import ContinuousStructure
        from CSXCAD.Viewer import Viewer, GUI
        from CSXCAD.Viewer.GUI.MainWindow import MainWindow
        GUI.GetApp()
        tmp = tempfile.mkdtemp()
        for fmt in (QSettings.Format.NativeFormat, QSettings.Format.IniFormat):
            QSettings.setPath(fmt, QSettings.Scope.UserScope, tmp)
        csx = ContinuousStructure()
        csx.AddMetal('m').AddBox([0, 0, 0], [1, 1, 1])
        v = Viewer(csx, offscreen=True)
        GUI.ShowGUI(v, block=False, window_class=lambda viewer: MainWindow(viewer, render_widget=QWidget()))
        win = GUI.OpenWindow(v)
        seen = []
        polled = threading.Event()

        def poll():
            seen.append((win.progress_label.text(), win.progress_bar.value(), win.progress_bar.isVisible()))
            if len(seen) == 3:   # the first one sees it before it is shown
                polled.set()
            return 0.5, 'plane 1 of 2'
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                with progress.Progress('NF2FF far.h5', delay=0) as p:
                    p.Run(lambda: polled.wait(30), poll, interval=0.05)
            self.assertIn(('NF2FF far.h5: plane 1 of 2', 500, True), seen)
            self.assertFalse(win.progress_bar.isVisible())   # gone at the end
        finally:
            win.close()


if __name__ == '__main__':
    unittest.main()
