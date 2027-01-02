#!/usr/bin/env python3
"""Check the built wheels: check_wheels.py DIRECTORY

A missing GPU toolchain only makes CMake build without the backend, so the
x86_64 openEMS wheels are checked for both plugins and for requiring the HIP
runtime, which is a package of its own. And a wheel must stay below the file
size limit of PyPI.
"""

import glob
import os
import sys
import zipfile

LIMIT = 100 * 1024 * 1024  # per file


def expected(name):
    """Files an x86_64 wheel has to hold, by the start of their path."""
    if name.startswith("openems_rocm_runtime"):
        return ["openEMS_rocm/lib/libamdhip64.so.", "openEMS_rocm/lib/llvm/lib/libLLVM",
                "openEMS_rocm/lib/licenses/"]
    return ["openEMS/lib/openEMS/plugins/openEMS_gpu_hip_amd.so",
            "openEMS/lib/openEMS/plugins/openEMS_gpu_hip_nvidia.so"]


def main():
    wheels = sorted(glob.glob(os.path.join(sys.argv[1], "*.whl")))
    errors = [] if wheels else ["no wheels in " + sys.argv[1]]
    for wheel in wheels:
        name, size = os.path.basename(wheel), os.path.getsize(wheel)
        print("%6.1f MiB  %s" % (size / 1048576, name))
        if size > LIMIT:
            errors.append("%s is larger than PyPI takes" % name)
        if "manylinux" not in name or "x86_64" not in name:
            continue
        with zipfile.ZipFile(wheel) as z:
            files = z.namelist()
            metadata = z.read(next(f for f in files if f.endswith(".dist-info/METADATA"))).decode()
        errors += ["%s: no %s" % (name, wanted) for wanted in expected(name)
                   if not any(f.startswith(wanted) for f in files)]
        if name.startswith("openems-") and "Requires-Dist: openEMS-rocm-runtime" not in metadata:
            errors.append("%s does not require openEMS-rocm-runtime" % name)
    if errors:
        sys.exit("\n".join(errors))


if __name__ == "__main__":
    main()
