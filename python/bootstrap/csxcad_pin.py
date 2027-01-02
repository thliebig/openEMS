"""Metadata provider of the wheel build (../../pyproject.toml).

openEMS links the libCSXCAD of the CSXCAD wheel, whose C++ ABI may change with
every version: the wheel requires exactly the CSXCAD it was built against.
"""

from importlib.metadata import version


def dynamic_metadata(field, settings=None):
    if field != "dependencies" or settings:
        raise ValueError("this provider gives the dependencies and takes no settings")
    return ["numpy", "h5py", "CSXCAD==" + version("CSXCAD")]
