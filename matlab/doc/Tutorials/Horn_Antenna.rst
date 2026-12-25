.. _octave_tutorial_horn_antenna:

Horn Antenna
============

Simulate a pyramidal horn antenna for 12.4 to 18 GHz, fed by a coaxial pin in
a standard WR-62 waveguide, and compute its S-parameters, directivity and
aperture efficiency.

**This tutorial covers:**

* Walls of 0.15 mm, much thinner than a mesh cell, as seamless metal, see
  :ref:`concept_seamless_metal`
* A coaxial pin feed with a lumped port, exciting the TE10 waveguide mode, tuned
  for a 50 Ohm match over the whole waveguide band
* Far-field pattern, directivity and aperture efficiency via NF2FF, from fields
  recorded at one frequency only

Octave/Matlab Script
--------------------

.. include:: ./__Horn_Antenna.txt

Images
------

.. figure:: images/Horn_Antenna_Structure.png
    :width: 100%
    :alt: The horn antenna as drawn and its metal on the mesh

    The horn antenna as drawn, and its metal as openEMS uses it: closed, on the
    nearest mesh planes. The pin feed is inside the waveguide.

.. figure:: images/Horn_Antenna_S11.png
    :width: 80%
    :alt: S11 over frequency

    Reflection coefficient S11 over frequency

.. figure:: images/Horn_Antenna_2D_FF.png
    :width: 80%
    :alt: 2D Farfield radiation pattern

    2D Far-field radiation pattern of the pyramidal horn antenna, with a
    directivity of 16.7 dBi. With normal instead of seamless metal the thin walls
    are lost on the mesh, and only 7.9 dBi are left.

.. figure:: images/Horn_Antenna_RadPattern.png
    :width: 80%
    :alt: Farfield radiation pattern

    Far-field radiation pattern of the pyramidal horn antenna

.. seealso::
    The :ref:`Conical Horn Antenna <octave_tutorial_conical_horn>` tutorial, and
    the same tutorial for the :ref:`Python interface <tutorial_horn_antenna>`.
