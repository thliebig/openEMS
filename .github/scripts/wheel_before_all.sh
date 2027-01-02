#!/bin/bash
# cibuildwheel before-all of the openEMS wheels (pyproject.toml), once per
# container or macOS runner:
#
#   wheel_before_all.sh PREFIX
#
# The static zlib, HDF5 and Boost into PREFIX and, on Linux x86_64 with glibc,
# the compilers of the two GPU plugins: CUDA with the HIP headers for NVIDIA
# (/usr/local/cuda-12.9, /opt/hip-nvidia) and ROCm (/opt/rocm), of the version of
# openEMS-rocm-runtime. For a fresh container: nothing is cleaned up.
set -euxo pipefail

prefix=$1
here=$(cd "$(dirname "$0")" && pwd)
python=python3
[ -x /opt/python/cp312-cp312/bin/python ] && python=/opt/python/cp312-cp312/bin/python

# zlib and HDF5 are built by the script of CSXCAD
git clone --depth 1 --branch "${OPENEMS_CSXCAD_REF:-master}" https://github.com/thliebig/CSXCAD.git /tmp/csxcad-src
$python "$here/build_wheel_deps.py" "$prefix" /tmp/csxcad-src

# for wheel_csxcad.sh, which pip reads before it has run the first time
mkdir -p /tmp/csxcad-wheels
touch /tmp/csxcad-wheels/constraints.txt

if [ "$(uname -s)" != Linux ] || [ "$(uname -m)" != x86_64 ] || ! command -v dnf >/dev/null; then
    exit 0
fi

# CUDA: the compiler and the runtime, no driver
curl -fsSL -o /etc/yum.repos.d/cuda.repo \
    https://developer.download.nvidia.com/compute/cuda/repos/rhel8/x86_64/cuda-rhel8.repo
dnf install -y --setopt=install_weak_deps=False \
    cuda-nvcc-12-9 cuda-cudart-devel-12-9 cuda-profiler-api-12-9 binutils zstd

# the HIP headers for NVIDIA, from AMD's apt repository as for Windows: only the
# headers, the packages would pull in NVIDIA's driver
repo=https://repo.radeon.com/rocm/apt/7.2.4
mkdir -p /tmp/hip/root
curl -fsSL -o /tmp/hip/Packages $repo/dists/noble/main/binary-amd64/Packages
for pkg in hip-dev hip-runtime-nvidia; do
    file=$(awk -v p="$pkg" '$1=="Package:"{found = ($2==p)} found && $1=="Filename:"{print $2; exit}' /tmp/hip/Packages)
    mkdir /tmp/hip/$pkg
    curl -fsSL -o /tmp/hip/$pkg/package.deb "$repo/$file"
    (
        cd /tmp/hip/$pkg
        ar x package.deb
        case "$(ls data.tar.*)" in
            *.zst) zstd -dc data.tar.zst | tar -x -C /tmp/hip/root ;;
            *) tar -x -C /tmp/hip/root -f data.tar.* ;;
        esac
    )
done
mv /tmp/hip/root/opt/rocm-* /opt/hip-nvidia
test -f /opt/hip-nvidia/include/hip/nvidia_detail/nvidia_hip_runtime.h

# ROCm for the AMD plugin, from AMD's Python wheels, the version of the runtime
version=$(sed -n 's/^version = "\(.*\)"$/\1/p' "$here/../../rocm-runtime/pyproject.toml")
$python -m venv /opt/rocm-venv
/opt/rocm-venv/bin/pip install --index-url https://stable.repo.amd.com/rocm/whl-next/ "rocm[devel]==${version%.post*}"
/opt/rocm-venv/bin/rocm-sdk init
ln -s "$(/opt/rocm-venv/bin/rocm-sdk path --root)" /opt/rocm
test -x /opt/rocm/lib/llvm/bin/clang++
