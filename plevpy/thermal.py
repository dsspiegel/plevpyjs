"""Illustrative n=1 thermal evolution with a massless, grey outer boundary.

Uniform entropy, P=(K_c + K_th) rho^2 and T proportional to K_th rho.
The zero-pressure Lane–Emden radius fixes K=2 G R^2/pi. E=-GM^2/(2R).
With tau proportional to P^(2/q)/g, the adiabat at fixed tau has
T0 proportional to (R - Rc^2/R) g^(q/4). See the local evolution page.
"""
import numpy as np
from scipy.integrate import solve_ivp
from . import const

# SI for fluxes and powers. Radius in historical Jupiter radii, time in Gyr.
RJ = const.Rjup / 100
GYR = 365.25 * 86400 * 1e9  # Julian year, unlike the historical const.year
ENERGY = const.G * const.Mjup**2 / (2 * const.Rjup) * 1e-7
RATE = GYR * 1e18 / ENERGY
BASE, Q, REF = 508.17882214, .65, 1.2
R_START, END = 1.4, 5.
TIMES = np.arange(201) / 40


def scale(r):
    """T0 / BASE for Rc=1 RJ, normalized at REF."""
    return (r - 1/r) / (REF - 1/REF) * (REF/r)**(Q/2)


def power(r, external, flux):
    """Intrinsic luminosity in 10^18 W. Only interpolate normalized irradiation."""
    u = scale(r)
    x = external / u
    if not np.all((u > 0) & (x >= 0) & (x <= 180)):
        raise ValueError("outside the grey boundary table")
    f = np.interp(x, np.linspace(0, 180, len(flux)), flux)
    return 4*np.pi*(r*RJ)**2 * u**4 * f / 1e18


def integrate(start, stop, r0, luminosity, heat, tol):
    """Constant forcing on one interval. Do not integrate across a switch."""
    def rhs(t, y):
        return [RATE * y[0]**2 * (heat - luminosity(y[0]))]
    result = solve_ivp(rhs, (start, stop), [r0], method="DOP853",
                       rtol=tol, atol=tol*1e-2, dense_output=True, max_step=.05)
    if not result.success or result.t[-1] != stop:
        raise RuntimeError(result.message)
    return result.sol


def track(flux, onset, heat, *, tol=1e-9, verify=False):
    """onset=None for isolation. Sample luminosities just after any switch."""
    r0 = R_START
    rows = np.empty((len(TIMES), 3))
    segments = [(0, END, 0, 0)] if onset is None else [(0, onset, 0, 0), (onset, END, 100, heat)]
    balance = 0.
    for start, stop, ext, source in segments:
        if start == stop:
            continue
        def loss(r):
            return power(r, ext, flux)
        sol = integrate(start, stop, r0, loss, source, tol)
        sel = (TIMES >= start) & (TIMES <= stop)
        r = sol(TIMES[sel])[0]
        lum = loss(r)
        rows[sel] = np.column_stack((r, lum, BASE*scale(r)))
        if not np.isfinite(rows[sel]).all() or np.any(lum <= 0):
            raise RuntimeError("nonpositive or invalid luminosity")
        if verify:
            from scipy.integrate import simpson
            t = np.linspace(start, stop, round((stop-start)*4000)+1)
            net = RATE * simpson(source-loss(sol(t)[0]), x=t)
            balance = max(balance, abs(1/r0 - 1/r[-1] - net)*R_START)
            if np.any(np.sign(np.diff(r)) != np.sign(source-lum[:-1])):
                raise RuntimeError("radius change contradicts net power")
        r0 = r[-1]
    return rows, balance
