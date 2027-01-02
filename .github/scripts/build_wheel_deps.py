#!/usr/bin/env python3
"""Build the static libraries of the wheels into a prefix.

    python build_wheel_deps.py PREFIX CSXCAD_SOURCE

zlib and HDF5 with CSXCAD's script (the same versions as in its wheels), then
Boost, of which openEMS needs thread, program_options and some headers. The
sources are pinned by version and SHA-256. Does nothing for what PREFIX holds
already.
"""

import importlib.util
import os
import sys
import tempfile

BOOST = ("https://github.com/boostorg/boost/releases/download/boost-1.92.0/boost-1.92.0-cmake.tar.xz",
         "9bed76128d4e46755dbe818487788c6fceb6f72b378f4daa49b7e1e600d9088d")
# what the sources include; Boost's CMake build adds what these depend on
BOOST_LIBRARIES = ["algorithm", "predef", "program_options", "thread", "uuid"]

STAMP = "openems-wheel-boost.txt"


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    prefix = os.path.abspath(sys.argv[1])
    script = os.path.join(sys.argv[2], ".github", "scripts", "build_wheel_deps.py")
    spec = importlib.util.spec_from_file_location("csxcad_wheel_deps", script)
    csxcad = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(csxcad)

    sys.argv = [script, prefix]
    csxcad.main()

    stamp = os.path.join(prefix, STAMP)
    wanted = "%s\n%s\n" % (BOOST[0], " ".join(BOOST_LIBRARIES))
    if os.path.exists(stamp) and open(stamp).read() == wanted:
        print("Boost already in", prefix)
        return
    with tempfile.TemporaryDirectory() as tmp:
        source = csxcad.fetch(*BOOST, tmp)
        csxcad.cmake(source, os.path.join(tmp, "build-boost"), prefix, [
            "-DBUILD_SHARED_LIBS=OFF",
            "-DBUILD_TESTING=OFF",
            "-DBOOST_INCLUDE_LIBRARIES=" + ";".join(BOOST_LIBRARIES)])
    with open(stamp, "w") as f:
        f.write(wanted)


if __name__ == "__main__":
    main()
