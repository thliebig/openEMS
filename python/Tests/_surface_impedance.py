"""Independent reference for the gradient conductivity model."""
from math import erf

import numpy as np
from openEMS.physical_constants import MUE0


def zs_gradient(f, sigma, rq, extent=4):
    """ surface impedance of the gradient roughness model in the plane of its outer
        surface, the profile ending extent*rq above and below the mean surface;
        integrating Y' = j w mu0 Y^2 - sigma(x) out of the metal """
    om = 2*np.pi*f
    gm = np.sqrt(1j*om*MUE0*sigma)
    if rq <= 0:
        return gm/sigma
    delta = np.sqrt(2/(om*MUE0*sigma))
    x0, x = -extent*rq, extent*rq
    n = int(np.ceil((x - x0)/(min(rq, delta)/40)))
    h = (x - x0)/n
    Y = sigma/gm
    s = lambda x: sigma*0.5*(1 + erf(x/rq/np.sqrt(2)))
    fy = lambda x, Y: 1j*om*MUE0*Y*Y - s(x)
    for _ in range(n):
        k1 = fy(x, Y); k2 = fy(x - h/2, Y - h/2*k1); k3 = fy(x - h/2, Y - h/2*k2); k4 = fy(x - h, Y - h*k3)
        Y -= h/6*(k1 + 2*k2 + 2*k3 + k4)
        x -= h
    return 1/Y
