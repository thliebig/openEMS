#!/bin/bash
# Build the wheel of openEMS-rocm-runtime (rocm-runtime/) into rocm-dist/, from
# AMD's Python package of the ROCm version it names. Run from the repository
# root on Linux x86_64.
set -euxo pipefail

version=$(sed -n 's/^version = "\(.*\)"$/\1/p' rocm-runtime/pyproject.toml)
rocm=${version%.post*}
work=$(mktemp -d)

python3 -m venv "$work/venv"
"$work/venv/bin/pip" install auditwheel==6.6.0 patchelf
# the libraries only, not what the package depends on
"$work/venv/bin/pip" download --no-deps -d "$work/download" \
    --index-url https://stable.repo.amd.com/rocm/whl-next/ "rocm-sdk-core==$rocm"
"$work/venv/bin/python" -m zipfile -e "$work"/download/*.whl "$work/rocm"

SKBUILD_CMAKE_DEFINE="ROCM_ROOT=$work/rocm/_rocm_sdk_core" \
    "$work/venv/bin/pip" wheel --no-deps -w "$work/raw" ./rocm-runtime
# tags it; nothing of the system is to be copied in
PATH="$work/venv/bin:$PATH" auditwheel repair --plat manylinux_2_28_x86_64 -w rocm-dist "$work"/raw/*.whl
