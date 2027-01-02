#!/usr/bin/env python3
"""Start the programs and load the GPU plugins of the installed openEMS wheel.

The unit tests do neither, and a runner has no GPU: nothing else would notice a
library that cannot be found, e.g. the HIP runtime of openEMS-rocm-runtime.
"""

import ctypes
import glob
import os
import platform
import subprocess

import openEMS  # loads libopenEMS, which the plugins link

package = os.path.dirname(openEMS.__file__)
for program in ("openEMS", "nf2ff", "sar_calc"):
    status = subprocess.run([os.path.join(package, "bin", program), "--help"],
                            stdout=subprocess.DEVNULL).returncode
    print("starts:", program)
    if status not in (0, 1):  # their own; the loader gives 127 or a signal
        raise SystemExit("%s failed with %d" % (program, status))

plugins = glob.glob(os.path.join(package, "lib", "openEMS", "plugins", "*"))
for plugin in plugins:
    ctypes.CDLL(plugin)
    print("loads:", os.path.basename(plugin))
if platform.system() == "Linux" and platform.machine() == "x86_64" and len(plugins) != 2:
    raise SystemExit("expected the NVIDIA and the AMD plugin, found %s" % plugins)
