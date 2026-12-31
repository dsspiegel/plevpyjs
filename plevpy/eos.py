"""Read the archived pressure-entropy grids without extrapolation or cache files."""
from pathlib import Path
import numpy as np
from . import const


class GridEOS:
    """Tabulated density, temperature and specific internal energy at fixed σ.

    Inputs are cgs, σ = s m_p/k_B. Interpolate logged fields in log10 P and
    linear σ. Use an explicit directory so a different table cannot silently
    be picked up from the working directory.
    """

    def __init__(self, directory):
        def read(name):
            return np.loadtxt(Path(directory)/f"P_sig_grid_{name}.txt")
        p, s = read("logP"), read("sigma")
        self.logp, self.sigma = p[:, 0], s[0, :]
        if (p.shape != s.shape or not np.all(p == self.logp[:, None])
                or not np.all(s == self.sigma[None, :])
                or not all(np.all(np.isfinite(a)) and np.all(np.diff(a) > 0)
                           for a in (self.logp, self.sigma))):
            raise ValueError("invalid EOS axes")
        self.fields = [read(f) for f in ("logrho", "logT", "logE")]
        if any(x.shape != p.shape for x in self.fields):
            raise ValueError("invalid EOS shape")

    def adiabat(self, sigma):
        if not self.sigma[0] <= sigma <= self.sigma[-1]:
            raise ValueError("entropy outside EOS grid")
        j = np.searchsorted(self.sigma, sigma)
        if self.sigma[j] == sigma:
            rows = [a[:, j] for a in self.fields]
        else:
            w = (sigma-self.sigma[j-1])/(self.sigma[j]-self.sigma[j-1])
            rows = [(1-w)*a[:, j-1]+w*a[:, j] for a in self.fields]
        return Adiabat(self.logp, *rows)


class Adiabat:
    def __init__(self, logp, logrho, logt, loge):
        self.logp = logp
        self.fields = (logrho, logt, loge)

    def check_interval(self, pmin, pmax):
        lo, hi = np.log10([pmin, pmax])
        if not self.logp[0] <= lo < hi <= self.logp[-1]:
            raise ValueError("pressure outside EOS grid")
        start = max(0, np.searchsorted(self.logp, lo, side="right")-1)
        end = np.searchsorted(self.logp, hi)+1
        if any(not np.isfinite(row[start:end]).all() for row in self.fields):
            raise ValueError("nonfinite cells in requested EOS interval")

    def _field(self, p, index):
        v = np.interp(np.log10(p), self.logp, self.fields[index], left=np.nan, right=np.nan)
        if not np.all(np.isfinite(v)):
            raise ValueError("invalid or unsupported EOS point")
        return 10.**v

    def density(self, p):
        return self._field(p, 0)

    def temperature(self, p):
        return self._field(p, 1)

    def energy(self, p):
        return self._field(p, 2)


class Polytrope:
    """Ideal-gas reference isentrope P=K rho**(1+1/n), K positive in cgs."""

    def __init__(self, K, n=1., mu=1.):
        if not (K > 0 and 0 < n < 5 and mu > 0 and np.isfinite([K, n, mu]).all()):
            raise ValueError("need K, mu > 0 and 0 < n < 5")
        self.K, self.n, self.mu = K, n, mu

    def density(self, p):
        return (np.asarray(p)/self.K)**(self.n/(1+self.n))

    def energy(self, p):
        return self.n*p/self.density(p)

    def temperature(self, p):
        return p*self.mu*const.mp/(const.kB*self.density(p))
