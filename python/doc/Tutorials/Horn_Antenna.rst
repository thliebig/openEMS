.. _tutorial_horn_antenna:

Horn Antenna with Coaxial Pin Feed
===================================

* A pyramidal horn antenna for 12.4 to 18 GHz, fed by a coaxial probe (pin) inside a standard WR-62 waveguide, which is closed by a metal wall (back-short) instead of using a waveguide port.

Introduction
-------------
**This tutorial covers:**

* Setup of a pyramidal horn antenna with a closed rectangular feed waveguide
* Walls of 0.15 mm, much thinner than a mesh cell, as seamless metal, see
  :ref:`concept_seamless_metal`
* A coaxial pin feed modelled as a lumped port, exciting the TE10 waveguide mode
* Pin length and back-short tuned for a 50 Ohm match over the whole waveguide band
* Calculate the S-Parameter and input impedance
* Calculate the far-field pattern, directivity and aperture efficiency via NF2FF,
  from fields recorded at one frequency only

Python Script
-------------
Get the latest version `from git <https://raw.githubusercontent.com/thliebig/openEMS/master/python/Tutorials/Horn_Antenna.py>`_.

.. include:: ./__Horn_Antenna.txt

Images
-------------
.. figure:: images/Horn_Ant.png
    :width: 100%
    :alt: The horn antenna as drawn and its metal on the mesh

    The horn antenna as drawn, and its metal as openEMS uses it: closed, on the
    nearest mesh planes. The pin feed is inside the waveguide.

.. figure:: images/Horn_Ant_SPara.png
    :width: 80%
    :alt: S-Parameter

    S-Parameter of the horn antenna. The ripple comes from the reflections of the
    pin and the horn adding up.

.. figure:: images/Horn_Ant_Pattern.png
    :width: 80%
    :alt: Farfield pattern

    Far-field pattern in the E- and H-plane at 15 GHz, with a directivity of
    16.7 dBi. With normal instead of seamless metal the thin walls are lost on
    the mesh, and only 8.6 dBi are left.

.. seealso::
    The :ref:`Conical Horn Antenna <tutorial_conical_horn>` tutorial, and the
    same tutorial for the
    :ref:`Octave/Matlab interface <octave_tutorial_horn_antenna>`.

