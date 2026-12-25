.. _tutorial_conical_horn:

Conical Horn Antenna
=====================

* A conical horn antenna fed by a circular waveguide of the standard size C 140 in its dominant TE11 mode. Horn and feed are built as a single rotationally symmetric body from a cross-sectional polygon swept about the z-axis.

Introduction
-------------
**This tutorial covers:**

* Rotationally symmetric geometry with ``AddRotPoly`` on a **Cartesian** mesh — the circular profile becomes a staircase on the mesh
* A curved wall much thinner than a mesh cell, as seamless metal, see
  :ref:`concept_seamless_metal`
* Circular waveguide port (``AddCircWaveGuidePort``, TE11 mode) as the feed
* Leaving one face out of the NF2FF box with ``CreateNF2FFBox(directions=...)``, because the feed crosses it
* Calculate the S-Parameter and the input impedance
* Far-field pattern, directivity and aperture efficiency via NF2FF, from fields
  recorded at one frequency only

Python Script
-------------
Get the latest version `from git <https://raw.githubusercontent.com/thliebig/openEMS/master/python/Tutorials/Conical_Horn_Antenna.py>`_.

.. include:: ./__Conical_Horn_Antenna.txt

Images
-------------
.. figure:: images/Conical_Horn.png
    :width: 100%
    :alt: The conical horn as drawn and its metal on the mesh

    Conical horn and circular waveguide feed, swept from a single
    cross-sectional polygon, and its metal as openEMS uses it: closed, on the
    nearest mesh planes

.. figure:: images/Conical_Horn_S11.png
    :width: 80%
    :alt: Reflection coefficient S11

    Reflection coefficient of the circular waveguide feed

.. figure:: images/Conical_Horn_Polar.png
    :width: 80%
    :alt: 2D polar farfield pattern

    Directivity in the xz- and yz-plane at 15 GHz, 16.4 dBi at its maximum.
    With normal instead of seamless metal only 7.5 dBi are left.

.. figure:: images/Conical_Horn_Pattern3D.png
    :width: 80%
    :alt: 3D farfield radiation pattern

    Normalized 3D far-field pattern at 15 GHz

.. seealso::
    The :ref:`pyramidal Horn Antenna <tutorial_horn_antenna>` tutorial, and the
    same tutorial for the
    :ref:`Octave/Matlab interface <octave_tutorial_conical_horn>`.
