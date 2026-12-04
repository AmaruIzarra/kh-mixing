"""Phenomenological Kelvin-Helmholtz mixing-layer model of Hillier & Arregui
(2019, ApJ 885, 101), Section 2. Equation numbers refer to that paper.

Fluid 1 (density rho1) sits at y < 0 and fluid 2 (density rho2) at y > 0, with
velocity jump dV = V(y<0) - V(y>0). Velocities are in the zero-momentum frame
of the mixing layer.
"""

import numpy as np
from numpy.polynomial import polynomial as poly
from scipy.integrate import trapezoid


class MixingModel:
    def __init__(self, rho1, rho2, dV, p, gamma, n_grid=1001):
        self.rho1, self.rho2, self.dV, self.p, self.gamma = rho1, rho2, dV, p, gamma
        a1 = rho1 / (rho1 + rho2)
        a2 = rho2 / (rho1 + rho2)
        s1, s2 = np.sqrt(a1), np.sqrt(a2)
        self.alpha1, self.alpha2 = a1, a2

        self.centre = -(s2 - s1) / (s1 + s2)               # Y'_max = Y/l, Eq. (11)
        self.V1 = dV * s2 / (s1 + s2)                      # Eq. (12)
        self.V2 = -dV * s1 / (s1 + s2)                     # Eq. (13)
        self.rho_mixed = np.sqrt(rho1 * rho2)              # Eq. (17)
        self.p_mixed = p                                   # Eq. (19)
        # Kinetic energy density of the undisturbed flow in this frame; it is
        # the same on both sides of the interface.
        self.ke_init = 0.5 * rho1 * self.V1 ** 2

        self._fit_profiles(n_grid)
        self.ke = 0.5 * self.rho * self.vx ** 2            # Eq. (27)
        # Fraction of the initial mean-flow kinetic energy of the layer that
        # the model releases to fluctuations: 1 - TKE / TKE_INIT, Eqs. (28)-(29).
        self.released_fraction = 1.0 - trapezoid(self.ke, self.s) / (2.0 * self.ke_init)
        # Mean pressure rise in the layer if all of that energy is dissipated,
        # Delta p = (gamma - 1) * energy density, cf. Eq. (34).
        self.dp_over_p = (gamma - 1.0) * self.released_fraction * self.ke_init / p

    def _fit_profiles(self, n_grid):
        """Third-order polynomials for <rho> and <vx> across the layer (Sect. 2.3.1).

        s = y/l - Y' runs from -1 to 1 across the layer.

        <rho>: cubic fixed by the two edge values, conservation of mass
        (Eq. 23) and <rho>(s0) = rho_mixed at a grid point s0.
        <vx>:  cubic fixed by the two edge values, conservation of momentum
        (Eq. 25) and a zero gradient of its antisymmetric part at both edges,
        i.e. <vx> = (V1+V2)/2 - dV/4 (3s - s^3) - a (1 - s^2).
        s0 is cycled through the grid and the monotonic density profile with
        the least kinetic energy in the mean flow (Eq. 26) is kept.

        Note on the velocity closure: the paper's text places <vx> = 0 at s0,
        but the cubic that does so is ill-conditioned near the selected s0,
        and the curves published in the paper's Fig. 6 do not have their zero
        there. The closure above reproduces those published curves (digitised
        from the PDF) to better than 1% of their range, and the quoted
        released energy fraction of 0.53, for the paper's rho2/rho1 = 10 case.
        It has not been checked against the paper for other density ratios.
        """
        s = np.linspace(-1.0, 1.0, n_grid)
        powers = np.arange(4)
        integral = lambda f: trapezoid(f, s)
        mass_row = np.array([integral(s ** k) for k in powers])
        v_odd = 0.5 * (self.V1 + self.V2) - 0.25 * self.dV * (3.0 * s - s ** 3)
        bump = 1.0 - s ** 2

        best = None
        for s0 in s[1:-1]:
            try:
                coeffs = np.linalg.solve(
                    np.array([(-1.0) ** powers, np.ones(4), s0 ** powers, mass_row]),
                    [self.rho1, self.rho2, self.rho_mixed, 2.0 * self.rho_mixed])
            except np.linalg.LinAlgError:
                continue
            rho = poly.polyval(s, coeffs)
            if np.any(np.diff(rho) < 0):
                continue
            vx = v_odd - bump * integral(rho * v_odd) / integral(rho * bump)
            energy = integral(0.5 * rho * vx ** 2)
            if best is None or energy < best[0]:
                best = (energy, s0, rho, vx)
        if best is None:
            raise RuntimeError("no monotonic density polynomial found")
        _, self.s0, self.rho, self.vx = best
        self.s = s

    @property
    def y_over_l(self):
        return self.s + self.centre

    @property
    def edges(self):
        """Lower and upper edge of the mixing layer in units of l."""
        return self.centre - 1.0, self.centre + 1.0
