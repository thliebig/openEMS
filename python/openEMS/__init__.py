# -*- coding: utf-8 -*-
#
# Shortcut openEMS import
from __future__ import absolute_import

# try to import CSXCAD, e.g. make sure the (windows) dll path are set
import CSXCAD

# openEMS is built against an installed CSXCAD library. A self-contained
# CSXCAD (a wheel from PyPI) carries a library of its own, and the CSXCAD
# objects handed to openEMS would cross from one library to the other.
if getattr(CSXCAD, '_BUNDLED', False):
    raise ImportError(
        "CSXCAD %s is the self-contained package (e.g. from PyPI), but "
        "openEMS is built against an installed CSXCAD library. Install "
        "CSXCAD from source like openEMS, e.g. with update_openEMS.sh "
        "--python or 'CSXCAD_INSTALL_PATH=<prefix> pip install "
        "CSXCAD/python'." % CSXCAD.__version__)

try:
    from importlib.metadata import version
    __version__ = version("openEMS")
except ImportError:
    try:
        from openEMS.__fallback_version__ import __fallback_version__
        __version__ = __fallback_version__
    except ImportError:
        __version__ = "0.0.0"

from openEMS.openEMS import openEMS
