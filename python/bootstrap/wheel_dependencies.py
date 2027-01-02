"""Metadata provider of the wheel build (../../pyproject.toml).

openEMS links the libCSXCAD of the CSXCAD wheel, whose C++ ABI may change with
every version: the wheel requires exactly the CSXCAD it was built against.

A wheel whose AMD GPU plugin is built with the ROCm of OPENEMS_WHEEL_ROCM_ROOT
(release builds) also requires the HIP runtime, openEMS-rocm-runtime, of the
ROCm version given in rocm-runtime/pyproject.toml.
"""

import os
import re
from importlib.metadata import version


def rocm_runtime():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        os.pardir, os.pardir, "rocm-runtime", "pyproject.toml")
    with open(path, encoding="utf-8") as f:
        rocm = re.search(r'^version = "(\d+\.\d+)\.\d+', f.read(), re.M).group(1)
    # any patch release of it, and repackaged ones (.postN)
    return "openEMS-rocm-runtime~=%s.0" % rocm


def dynamic_metadata(field, settings=None):
    if field != "dependencies" or settings:
        raise ValueError("this provider gives the dependencies and takes no settings")
    dependencies = ["numpy", "h5py", "CSXCAD==" + version("CSXCAD")]
    if os.environ.get("OPENEMS_WHEEL_ROCM_ROOT"):
        dependencies.append(rocm_runtime())
    return dependencies
