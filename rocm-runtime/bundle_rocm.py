#!/usr/bin/env python3
"""Copy the HIP runtime of a ROCm installation, for the openEMS-rocm-runtime package.

    bundle_rocm.py ROCM_ROOT DEST

Copies libamdhip64 and every library it needs that belongs to ROCM_ROOT,
stripped, keeping the layout (lib/, lib/llvm/lib/, lib/rocm_sysdeps/lib/): the
libraries of AMD's packages find each other by relative RPATHs. Libraries from
elsewhere stay out. The license texts of ROCM_ROOT go to DEST/licenses.
"""

import os
import re
import shutil
import subprocess
import sys

# below ROCM_ROOT/lib
DIRS = ["", "llvm/lib", "rocm_sysdeps/lib"]
# these come with ROCm, never with the system of the user
ROCM_NAMES = ("librocm", "libamd", "libhsa", "libhip", "libLLVM", "libclang")
LICENSES = ["amd_comgr", "hip", "rocprofiler-register", "rocr", "rocm-device-libs"]


def needed(library):
    out = subprocess.run(["readelf", "-d", library], check=True, capture_output=True,
                         text=True, env=dict(os.environ, LC_ALL="C")).stdout
    return re.findall(r"\(NEEDED\).*\[(.+)\]", out)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    root, dest = sys.argv[1:]
    lib = os.path.join(root, "lib")

    hip = [n for n in os.listdir(lib) if re.fullmatch(r"libamdhip64\.so\.\d+", n)]
    if len(hip) != 1:
        sys.exit("bundle_rocm: expected one libamdhip64.so.N in %s, found %s" % (lib, hip))

    todo, seen, total = hip, set(), 0
    while todo:
        name = todo.pop()
        if name in seen:
            continue
        seen.add(name)
        for sub in DIRS:
            source = os.path.join(lib, sub, name)
            if os.path.exists(source):
                break
        else:
            if name.startswith(ROCM_NAMES):
                sys.exit("bundle_rocm: %s is needed but not below %s" % (name, lib))
            continue  # a library of the system
        target = os.path.join(dest, sub, name)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        shutil.copy(os.path.realpath(source), target)
        os.chmod(target, 0o755)
        subprocess.run(["strip", "--strip-unneeded", target], check=True)
        total += os.path.getsize(target)
        todo += needed(target)

    found = []
    for component in LICENSES:
        doc = os.path.join(root, "share", "doc", component)
        for name in sorted(os.listdir(doc)) if os.path.isdir(doc) else []:
            if name.upper().startswith(("LICENSE", "NOTICE", "COPYING")):
                os.makedirs(os.path.join(dest, "licenses"), exist_ok=True)
                shutil.copy(os.path.join(doc, name),
                            os.path.join(dest, "licenses", "%s-%s" % (component, name)))
                found.append(component)
    print("bundle_rocm: %d libraries, %.0f MB, license texts of %s"
          % (len([p for p in os.walk(dest) for _ in p[2]]) - len(found), total / 1e6,
             ", ".join(sorted(set(found))) or "nothing"))


if __name__ == "__main__":
    main()
