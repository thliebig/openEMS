.. _python_utilities:

Utilities
---------

.. automodule:: openEMS.utilities

    HDF5 Field Dump Reader
    ^^^^^^^^^^^^^^^^^^^^^^

    Reads the HDF5 files written by any field dump box, see
    :ref:`concept_dump_hdf5` for the file format itself.

    .. autoclass:: HDF5Dump
        :members:
        :member-order: bysource

    Signal Processing
    ^^^^^^^^^^^^^^^^^

    .. autofunction:: DFT_time2freq

    .. autofunction:: DelayFidelity

    .. autofunction:: check_mode_purity

    .. autofunction:: Check_Array_Equal

Progress
^^^^^^^^

.. automodule:: openEMS.progress

    .. autoclass:: Progress
        :members: Update, Run, Close

    .. autofunction:: Run
