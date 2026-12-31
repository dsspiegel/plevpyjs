"""Grey two-stream radiative-convective columns after Robinson & Catling (2012).

Optical depth increases inward. U and V are nonnegative thermal flux magnitudes.
Starlight J is downward. U - V + Fc = I + J. Internally fluxes are divided by
sigma_SB * scale**4. Public fluxes are erg / (cm**2 s). The base is black.
"""
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.special import gamma as gamma_fn, gammaincc, hyp1f1

from . import const


@dataclass(frozen=True)
class Check:
    boundaries: tuple
    Tint: float
    T0: float
    max_slope: float
    min_conv_fraction: float
    residual: float
    admissible: bool


class NoSolution(ValueError):
    """No unique admissible solution found in the search domain."""

    def __init__(self, message, checks=()):
        self.checks = tuple(checks)
        super().__init__(message + f" ({len(checks)} candidates checked)")


def find_pressure(sig, T):
    """Historical monatomic proton entropy proxy. Do not use as a MESA entropy."""
    nq = (const.mp * const.kB * T / (2*np.pi*const.hbar**2))**1.5
    return const.kB*T*nq*np.exp(2.5-sig)


def _up_ratio(z, q):
    # exp(z) Gamma(1+q,z)/z**q. At z>=400 the neglected relative term
    # after order 8 is bounded by 8!/400**9 for 0 < q < 1.
    z = np.asarray(z, dtype=float)
    small = np.minimum(z, 400.)
    exact = np.exp(small)*gamma_fn(1+q)*gammaincc(1+q, small)/small**q
    term = series = 1.
    for j in range(8):
        term = term*(q-j)/np.maximum(z, 400.)
        series = series + term
    return np.where(z < 400., exact, series)


def _down_ratio(z, q):
    # Integral of exp(x-z)*(x/z)**q from x=0 to z.
    return z/(1+q)*hyp1f1(1, 2+q, -z)


class RC:
    """One or two stellar beams and a prescribed power-law convective slope.

    Supply two of Tint, T0 and tau0. Give a pressure P0 or entropy proxy sig0
    only if pressure coordinates are needed. A detached layer requires a
    three-depth starting guess, fixed tau0, and either Tint or T0. No automatic
    selection of a failed branch. Inspect NoSolution.checks when rejected.
    """

    def __init__(self, *, Tint=None, tau0=None, T0=None, T1=0., k1=1., T2=0.,
                 k2=1., nn=1., alpha=1., gamma=1.66, dd=1.5, sig0=None,
                 P0=None, q=None, dtau_rc=1e-11, detached=None, samples=1025):
        if sum(v is None for v in (Tint, T0, tau0)) != 1:
            raise ValueError("specify exactly two of Tint, T0, tau0")
        if P0 is not None and sig0 is not None:
            raise ValueError("choose P0 or sig0")
        positive = [x for x in (Tint, T0, tau0, dd, nn, P0, dtau_rc) if x is not None]
        if not all(np.isfinite(v) and v > 0 for v in positive):
            raise ValueError("positive finite temperatures, depth, pressure and scales required")
        if not all(np.isfinite(v) and v >= 0 for v in (T1, T2, k1, k2)):
            raise ValueError("stellar temperatures and attenuation must be finite and nonnegative")
        if gamma <= 1 or not np.isfinite(gamma) or not isinstance(samples, int) or samples < 65:
            raise ValueError("require gamma > 1 and samples >= 65")
        self.nn, self.dd, self.gamma = nn, dd, gamma
        self.q = 4*alpha*(gamma-1)/(gamma*nn) if q is None else q
        self.beta = self.q*nn/4
        if not 0 < self.q < 1:
            raise ValueError("this solver requires 0 < 4 beta/n < 1 for a deep convective zone")
        self.scale = Tint if Tint is not None else T0
        self.unit = const.sigma_sb*self.scale**4
        self.beams = tuple(((T/self.scale)**4, k) for T, k in [(T1, k1), (T2, k2)] if T)
        self._samples = samples
        self.tau0 = tau0
        self.h = 0.
        if detached is not None:
            if tau0 is None:
                raise ValueError("a detached solution requires fixed tau0")
            self._coupled(detached, T0)
        else:
            self._single(T0, dtau_rc)
        self.tau_rc = self.boundaries[-1]
        self.Tint = self.scale*self.i**0.25
        self.flux_int = self.unit*self.i
        self.P0 = P0 if sig0 is None else find_pressure(sig0, self.T0)
        if self.P0 is not None and not (np.isfinite(self.P0) and self.P0 > 0):
            raise ValueError("invalid reference pressure")

    def _radiative(self, t, i):
        t = np.asarray(t)
        d = self.dd
        s = i*(1+d*t)
        n = i+0*t
        b = s.copy()
        deriv = d*i+0*t
        for e, k in self.beams:
            j = e*np.exp(-k*t)
            common = e*(1+d*(t if k == 0 else -np.expm1(-k*t)/k))
            s = s + common
            n = n + j
            b = b + common + k/d*j
            deriv = deriv + (d-k*k/d)*j
        return b/2, (s+n)/2, (s-n)/2, deriv/2

    def _single(self, T0, xtol):
        base = self.tau0
        d, q = self.dd, self.q

        def state(t):
            # Where Tint is unknown, temperature continuity is linear in I.
            if base is not None and T0 is not None:
                b = (t/base)**q
                i = 2*(b-self._radiative(t, 0.)[0])/(1+d*t)
            else:
                i = 1.
            b, u, _, _ = self._radiative(t, i)
            depth = base if base is not None else t*((T0/self.scale)**4/b)**(1/q)
            return b, u, i, depth

        def mismatch(t):
            b, u, _, depth = state(t)
            factor = _up_ratio(d*t, q)
            tail = (_up_ratio(d*depth, q)-1)*(depth/t)**q*np.exp(np.minimum(0., d*(t-depth)))
            return b*(factor-tail)-u

        # In the T0 -> tau0 direction restrict the search to a reference
        # depth at least as deep as the join. Endpoints at tau0 are excluded.
        hi = base if base is not None else max(1., 2*(T0/self.scale)**4/d)
        grid = np.geomspace(1e-10/d, hi, 4*self._samples)
        y = mismatch(grid)
        if not np.isfinite(y).all():
            raise NoSolution("nonfinite root search")
        indices = np.flatnonzero(np.signbit(y[1:]) != np.signbit(y[:-1]))
        checks, solutions = [], []
        for j in indices:
            t, info = brentq(mismatch, grid[j], grid[j+1], xtol=xtol, full_output=True)
            b, _, i, depth = state(t)
            if not info.converged or not (i > 0 and depth > t and b > 0):
                continue
            self.boundaries = (t,)
            self.tau0, self.i = depth, i
            self.T0 = self.scale*(b*(depth/t)**q)**.25
            check = self._check(abs(mismatch(t))/i)
            checks.append(check)
            if check.admissible:
                solutions.append((self.boundaries, depth, i, self.T0))
        if len(solutions) != 1:
            raise NoSolution("expected one admissible single boundary", checks)
        self.checks = tuple(checks)
        self.boundaries, self.tau0, self.i, self.T0 = solutions[0]

    def _streams(self, t, a, b, ba, va, ub):
        # Transfer through [a,b] with B proportional to tau**q. Each stream
        # propagates from its own upwind edge, never exponentially amplified.
        d, q = self.dd, self.q
        source = ba*(t/a)**q
        u = source*_up_ratio(d*t, q) + np.exp(d*(t-b))*(
            ub-ba*(b/a)**q*_up_ratio(d*b, q))
        v = source*_down_ratio(d*t, q) + np.exp(d*(a-t))*(
            va-ba*_down_ratio(d*a, q))
        return source, u, v

    def _coupled(self, guess, T0):
        a, b, c = guess
        if not 0 < a < b < c < self.tau0:
            raise ValueError("need ordered initial interfaces inside the column")
        # Log ratios of four positive widths relative to the last width.
        widths = np.diff([0, a, b, c, self.tau0])
        start = np.log(widths[:3]/widths[-1])
        if T0 is not None:
            start = np.r_[start, np.log((c/self.tau0)**self.q/(self.dd*c))]

        def unpack(x):
            w = np.exp(np.r_[x[:3], 0.])
            a, b, c = self.tau0*np.cumsum(w[:3])/w.sum()
            i = np.exp(x[3]) if T0 is not None else 1.
            ba, ua, va, _ = self._radiative(a, i)
            bb, ub, vb, _ = self._radiative(b, i)
            bc, uc, _, _ = self._radiative(c, i)
            h = ba*(b/a)**self.q-bb
            cc = (c/self.tau0)**self.q if T0 is not None else bc+h
            ratio = _up_ratio(self.dd*c, self.q) + (self.tau0/c)**self.q*(
                1-_up_ratio(self.dd*self.tau0, self.q))*np.exp(self.dd*(c-self.tau0))
            errors = [self._streams(a, a, b, ba, va, ub+h)[1]-ua,
                      self._streams(b, a, b, ba, va, ub+h)[2]-vb-h,
                      ratio*cc-uc-h]
            if T0 is not None:
                errors.append(bc+h-cc)
            return (a, b, c), i, h, cc, np.array(errors)
        fit = least_squares(lambda x: unpack(x)[-1], start, bounds=(-40, 40),
                            ftol=1e-14, xtol=1e-14, gtol=1e-14, max_nfev=500)
        self.boundaries, self.i, self.h, cc, errors = unpack(fit.x)
        a, b, c = self.boundaries
        if not fit.success or cc <= 0 or min(b/a, c/b, self.tau0/c) < 1+1e-6:
            raise NoSolution("detached solve failed or layers collapsed")
        self.T0 = self.scale*(cc*(self.tau0/c)**self.q)**.25
        self.checks = (self._check(max(abs(errors))/self.i),)
        if not self.checks[0].admissible:
            raise NoSolution("inadmissible detached solution", self.checks)

    def _segments(self):
        if len(self.boundaries) == 3:
            a, b, c = self.boundaries
            yield 0, a, False, 0.
            yield a, b, True, 0.
            yield b, c, False, self.h
        else:
            c, = self.boundaries
            yield 0, c, False, 0.
        yield c, self.tau0, True, self.h

    def _segment(self, t, a, b, conv, h):
        if not conv:
            source, u, v, deriv = self._radiative(t, self.i)
            return source+h, u+h, v+h, t*deriv/(source+h)
        ba, _, va, _ = self._radiative(a, self.i)
        ub = ((self.T0/self.scale)**4 if b == self.tau0
              else self._radiative(b, self.i)[1]+self.h)
        source, u, v = self._streams(t, a, b, ba+h, va+h, ub)
        return source, u, v, 0*t+self.q

    def _check(self, residual):
        peak, minimum, positive = 0., 0., True
        for a, b, conv, h in self._segments():
            t = np.geomspace(a if a else b*1e-12, b, self._samples)
            source, u, v, slope = self._segment(t, a, b, conv, h)
            positive &= bool(np.all(np.isfinite([source, u, v, slope])) and
                             np.all(source > 0) and min(u.min(), v.min()) >= -1e-9*self.i)
            if conv:
                fc = self.i+self.fstar_net(t)/self.unit-u+v
                minimum = min(minimum, fc.min()/self.i)
            else:
                peak = max(peak, slope.max())
        valid = positive and peak <= self.q+1e-8 and minimum >= -1e-8 and residual <= 1e-8
        return Check(self.boundaries, self.scale*self.i**.25, self.T0, peak, minimum, residual, bool(valid))

    def profile(self, tau):
        """Return temperature, upward IR, downward IR and signed convective flux."""
        t = np.asarray(tau, dtype=float)
        if not np.all((0 <= t) & (t <= self.tau0)):
            raise ValueError("outside atmosphere")
        values = np.empty((4, t.size))
        flat = t.ravel()
        for a, b, conv, h in self._segments():
            mask = (flat >= a) & (flat <= b)
            x = flat[mask]
            source, u, v, _ = self._segment(x, a, b, conv, h)
            fc = self.i+self.fstar_net(x)/self.unit-u+v if conv else np.zeros_like(x)
            values[:, mask] = [self.scale*source**.25, self.unit*u, self.unit*v, self.unit*fc]
        return tuple(row.reshape(t.shape) if t.ndim else row.item() for row in values)

    def temp(self, tau):
        return self.profile(tau)[0]

    def frad_up(self, tau):
        return self.profile(tau)[1]

    def frad_down(self, tau):
        return self.profile(tau)[2]

    def fconv_up_conv(self, tau):
        return self.profile(tau)[3]

    def fstar_net(self, tau):
        t = np.asarray(tau)
        return self.unit*sum((e*np.exp(-k*t) for e, k in self.beams), start=0.*t)

    def pressure(self, tau):
        if self.P0 is None or not np.all((np.asarray(tau) >= 0) & (np.asarray(tau) <= self.tau0)):
            raise ValueError("need reference pressure and in-column depth")
        return self.P0*(np.asarray(tau)/self.tau0)**(1/self.nn)

    def tau(self, pressure):
        if self.P0 is None or not np.all((np.asarray(pressure) >= 0) & (np.asarray(pressure) <= self.P0)):
            raise ValueError("need reference pressure and in-column pressure")
        return self.tau0*(np.asarray(pressure)/self.P0)**self.nn

    def lum_int(self, mass, gsurf):
        return _area(mass, gsurf)*self.flux_int

    def lum(self, mass, gsurf):
        return _area(mass, gsurf)*(self.flux_int+self.fstar_net(0.))


def _area(mass, g):
    if not (np.isfinite(mass) and np.isfinite(g) and mass > 0 and g > 0):
        raise ValueError("need positive mass and surface gravity")
    return 4*np.pi*const.G*mass/g


def atmospheric_bc(filename):
    """Read the PlEvPy (Tint, log10 g, sigma) grid and return Tint(sigma, logg).

    Interpolate entropy between adjacent gravities at fixed log T, then
    invert that monotone relation without extrapolating either coordinate.
    """
    table = np.loadtxt(filename, ndmin=2)
    if table.shape[1] not in (3, 8):
        raise ValueError("expected 3 or 8 columns")
    temp, grav, sig = table[:, [0, 1, 3 if table.shape[1] == 8 else 2]].T
    t, g = np.unique(temp), np.unique(grav)
    if (len(g) < 2 or len(t) < 2 or t[0] <= 0 or len(t)*len(g) != len(table)
            or not np.isfinite([temp, grav, sig]).all()):
        raise ValueError("invalid grid")
    values = np.full((len(t), len(g)), np.nan)
    values[np.searchsorted(t, temp), np.searchsorted(g, grav)] = sig
    if not np.all(np.diff(values, axis=0) > 0):
        raise ValueError("incomplete or nonmonotone atmosphere table")

    def tint(sigma, logg):
        if not g[0] <= logg <= g[-1]:
            raise ValueError("gravity outside atmosphere grid")
        j = max(1, np.searchsorted(g, logg))
        w = (logg-g[j-1])/(g[j]-g[j-1])
        col = (1-w)*values[:, j-1]+w*values[:, j]
        if not col[0] <= sigma <= col[-1]:
            raise ValueError("entropy outside atmosphere grid")
        return float(np.exp(np.interp(sigma, col, np.log(t))))
    return tint


def at_gravity(*, gsurf, P0, T0, kappa0, nn, **kwargs):
    """Close the atmosphere at a common pressure using κ=κ0 (P/P0)**(nn−1).

    Assumes constant surface gravity and κ0 in cm²/g at P0. Integration of
    dτ/dP=κ/g gives the reference depth. T0 must come from the interior.
    """
    if not all(np.isfinite(x) and x > 0 for x in (gsurf, P0, T0, kappa0, nn)):
        raise ValueError("positive finite boundary parameters required")
    return RC(P0=P0, T0=T0, tau0=kappa0*P0/(nn*gsurf), nn=nn, **kwargs)
