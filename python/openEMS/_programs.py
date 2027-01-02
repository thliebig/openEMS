"""The programs of the self-contained package (wheels), openEMS/bin, as the
commands openEMS and nf2ff (pyproject.toml in the repository root)."""

import os
import sys


def _run(name):
    program = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bin", name)
    os.execv(program, [program] + sys.argv[1:])


def openEMS():
    _run("openEMS")


def nf2ff():
    _run("nf2ff")
