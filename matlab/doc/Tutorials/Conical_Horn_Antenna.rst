.. _octave_tutorial_conical_horn:

Conical Horn Antenna
====================

Simulate a conical horn antenna fed by a circular waveguide of the standard
size C 140, compute its S-parameters and far-field radiation pattern, and
evaluate the aperture efficiency.

**This tutorial covers:**

* Conical horn geometry via ``AddRotPoly`` (rotational polygon) on a
  **Cartesian** grid — even though the horn is rotationally symmetric, openEMS
  uses a rectangular mesh throughout; the circular profile is approximated by
  the rotational polygon
* A curved wall much thinner than a mesh cell, as seamless metal, see
  :ref:`concept_seamless_metal`
* Circular waveguide port (``AddCircWaveGuidePort``, TE11 mode) with
  ``horn.radius`` set to the circular waveguide (feed) radius
* Far-field pattern, directivity and aperture efficiency via NF2FF, from fields
  recorded at one frequency only
* Note: the z-mesh does not extend to ``-SimBox/2`` but starts at
  ``-horn.feed_length`` — the mesh only covers the actual structure

Octave/Matlab Script
--------------------

.. include:: ./__Conical_Horn_Antenna.txt

Images
------

.. figure:: images/Conical_Horn_Antenna_Structure.png
    :width: 100%
    :alt: The conical horn as drawn and its metal on the mesh

    Conical horn and circular waveguide feed, swept from a single
    cross-sectional polygon, and its metal as openEMS uses it: closed, on the
    nearest mesh planes

.. figure:: images/Conical_Horn_Antenna_S11.png
    :width: 80%
    :alt: S11 over frequency

    Reflection coefficient S11 over frequency

.. figure:: images/Conical_Horn_Antenna_2D_RadPattern.png
    :width: 80%
    :alt: 2D polar farfield at 15 GHz

    2D polar far-field pattern at 15 GHz, 16.4 dBi at its maximum. With normal
    instead of seamless metal only 7.5 dBi are left.

.. figure:: images/Conical_Horn_Antenna_RadPattern.png
    :width: 80%
    :alt: 3D farfield radiation pattern

    3D far-field radiation pattern of the conical horn antenna
