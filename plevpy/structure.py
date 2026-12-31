"""Hydrostatic, spherical, homogeneous-composition models at fixed entropy."""
from dataclasses import dataclass
from math import pi
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import brentq
from . import const


@dataclass(frozen=True)
class Planet:
    pressure: np.ndarray
    mass: np.ndarray
    radius: np.ndarray
    density: np.ndarray
    temperature: np.ndarray
    specific_energy: np.ndarray

    @property
    def gravity(self):
        return const.G*self.mass[-1]/self.radius[-1]**2

    @property
    def thermal(self):
        return trapezoid(self.specific_energy, x=self.mass)

    @property
    def binding(self):
        return binding_energy(self.mass, self.radius)

    @property
    def enthalpy(self):
        """U + gravitational energy + external P V for a constant surface P."""
        return self.thermal+self.binding+self.pressure[-1]*4*pi*self.radius[-1]**3/3

    @property
    def heat_capacity_sigma(self):
        """d(U+Omega+Ps V)/dσ at fixed mass, composition and surface pressure."""
        return const.kB/const.mp*trapezoid(self.temperature, x=self.mass)


def binding_energy(m, r):
    m, r = np.asarray(m), np.asarray(r)
    if not (m.shape == r.shape and m.ndim == 1 and len(m) > 1 and m[0] == r[0] == 0
            and np.all(np.diff(m) > 0) and np.all(np.diff(r) > 0)):
        raise ValueError("expected increasing mass and radius from the center")
    return -const.G*trapezoid(np.divide(m, r, out=np.zeros_like(m, dtype=float), where=r > 0), x=m)


def _integrate(adiabat, pc, surface, points, rtol):
    if not (np.isfinite(pc) and pc > surface > 0 and 1e-13 <= rtol < 1e-2):
        raise ValueError("need finite central > surface > 0 and valid rtol")
    if hasattr(adiabat, "check_interval"):
        adiabat.check_interval(surface, pc)
    # x=ln(Pc/P), s=(r/R*)² and w=mean enclosed density / central density.
    # The regular central expansion is s=x+O(x²), w=1+O(x).
    rho0 = float(adiabat.density(pc))
    scale = np.sqrt(3*pc/(2*pi*const.G*rho0**2))
    xmax = np.log(pc/surface)
    start = min(1e-9, xmax/10)

    def rhs(x, y):
        s, w, _ = y
        f = np.exp(-x)
        rho = adiabat.density(max(surface, pc*f))/rho0
        ds = f/(rho*w)
        return ds, 1.5*(rho-w)*ds/s, 1.5*np.sqrt(s)*f/w

    t = np.array([xmax]) if points == 1 else start+(xmax-start)*np.linspace(0, 1, points-1)**2
    t[-1] = xmax
    sol = solve_ivp(rhs, (start, xmax), (start, 1., start**1.5), t_eval=t, method="LSODA",
                    rtol=rtol, atol=rtol*1e-4, max_step=.15)
    if not sol.success or sol.t[-1] != xmax or not np.isfinite(sol.y).all():
        raise RuntimeError(f"hydrostatic integration failed: {sol.message}")
    radius = scale*np.sqrt(sol.y[0])
    # Track mass directly to avoid subtracting two almost equal large
    # contributions to d(w*s**1.5) in the low-density skin.
    mass = 4*pi/3*rho0*scale**3*sol.y[2]
    if not np.isclose(sol.y[2, -1], sol.y[1, -1]*sol.y[0, -1]**1.5, rtol=100*rtol, atol=0.):
        raise RuntimeError("inconsistent integrated mass and mean density")
    if points == 1:
        return mass[-1]
    p = np.r_[pc, np.maximum(surface, pc*np.exp(-t))]
    p[-1] = surface
    radius = np.r_[0., radius]
    if np.any(np.diff(mass) < -1e-13*mass[-1]) or np.any(np.diff(radius) <= 0):
        raise RuntimeError("nonmonotone hydrostatic profile")
    # Coalesce cells unresolved at machine precision, retaining the surface.
    keep = np.r_[np.diff(mass) > 0, True]
    if not keep.all():
        p = np.r_[pc, p[1:][keep]]
        radius, mass = radius[keep], mass[keep]
        if np.any(np.diff(mass) <= 0):
            raise RuntimeError("unresolved mass shells")
    return p, np.r_[0., mass], radius


def hsep(pc, adiabat, *, surface=const.bar, points=2049, rtol=1e-8):
    """Profile at fixed central pressure. All pressures in dyn/cm²."""
    if points < 33:
        raise ValueError("at least 33 radial points required")
    p, m, r = _integrate(adiabat, pc, surface, points, rtol)
    return Planet(p, m, r, adiabat.density(p), adiabat.temperature(p), adiabat.energy(p))


def at_mass(mass, adiabat, *, bracket=(1e12, 1e15), surface=const.bar, points=2049, rtol=1e-8):
    """Find a central pressure on a user-bracketed branch, then sample the same solution."""
    if not (np.isfinite(mass) and mass > 0 and surface < bracket[0] < bracket[1]):
        raise ValueError("invalid mass or pressure bracket")

    def residual(pc):
        return _integrate(adiabat, pc, surface, 1, rtol)/mass-1
    pc, info = brentq(residual, *bracket, xtol=1e-4, rtol=rtol, full_output=True)
    planet = hsep(pc, adiabat, surface=surface, points=points, rtol=rtol)
    if not info.converged or abs(planet.mass[-1]/mass-1) > max(50*rtol, 1e-7):
        raise RuntimeError("mass solve failed residual check")
    return planet
