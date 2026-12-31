"""Quasistatic cooling of a homogeneous, isentropic, fixed-mass planet."""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import cumulative_trapezoid
from . import structure, const


@dataclass(frozen=True)
class Track:
    sigma: np.ndarray
    seconds: np.ndarray
    radius: np.ndarray
    tint: np.ndarray
    luminosity: np.ndarray
    dE_dsigma: np.ndarray
    mass_error: np.ndarray


def cooling_times(sigma, capacity, luminosity):
    """Integrate dt = -(dE/dsigma) dσ/L. Positive intrinsic luminosity only."""
    s, c, l = (np.asarray(x, dtype=float) for x in (sigma, capacity, luminosity))
    if (s.ndim != 1 or s.size < 2 or s.shape != c.shape or s.shape != l.shape
            or not np.isfinite([s, c, l]).all() or np.any(np.diff(s) >= 0)
            or np.any(c <= 0) or np.any(l <= 0)):
        raise ValueError("need decreasing entropies and finite positive capacity and luminosity")
    times = cumulative_trapezoid(c/l, x=-s, initial=0.)
    if not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise RuntimeError("invalid time integral")
    return times


def evolve(mass, sigmas, *, eos, atmosphere, **structure_options):
    """Integrate an entropy sequence. atmosphere(sigma, log10 g) returns Tint in K.

    The two tables must use compatible entropy conventions and compositions.
    No energy generation, mixing across composition gradients or mass loss.
    """
    s = np.asarray(sigmas, dtype=float)
    if s.ndim != 1 or s.size < 2 or not np.isfinite(s).all() or np.any(np.diff(s) >= 0):
        raise ValueError("provide a decreasing sequence of at least two entropy values")
    rows = []
    for sigma in s:
        p = structure.at_mass(mass, eos.adiabat(sigma), **structure_options)
        t = atmosphere(sigma, np.log10(p.gravity))
        if not np.isfinite(t) or t <= 0:
            raise ValueError("invalid intrinsic temperature")
        rows.append((p.radius[-1], t, p.heat_capacity_sigma, p.mass[-1]/mass-1))
    radius, tint, cap, err = np.array(rows).T
    lum = 4*np.pi*radius**2*const.sigma_sb*tint**4
    return Track(s, cooling_times(s, cap, lum), radius, tint, lum, cap, err)
