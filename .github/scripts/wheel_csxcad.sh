#!/bin/bash
# cibuildwheel before-build of the openEMS wheels, for every Python version:
# the CSXCAD wheel to build against.
#
# With OPENEMS_CSXCAD_REF it is built from that branch of CSXCAD and pinned by
# the constraints file pip reads (PIP_CONSTRAINT, PIP_BUILD_CONSTRAINT); without
# it (release tags) it is the newest CSXCAD on PyPI, which the openEMS wheel
# then requires.
set -euo pipefail

: > /tmp/csxcad-wheels/constraints.txt
# the one of the previous Python version
rm -f /tmp/csxcad-wheels/*.whl
[ -n "${OPENEMS_CSXCAD_REF:-}" ] || exit 0

pip wheel --no-deps -w /tmp/csxcad-wheels \
    "CSXCAD @ git+https://github.com/thliebig/CSXCAD.git@$OPENEMS_CSXCAD_REF"
version=$(basename /tmp/csxcad-wheels/*.whl | cut -d- -f2)
echo "CSXCAD==$version" > /tmp/csxcad-wheels/constraints.txt
cat /tmp/csxcad-wheels/constraints.txt
