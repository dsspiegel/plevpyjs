"""Quantitative regression tests. Historical grids are checked separately by validate.py."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.integrate import quad
from plevpy import atm, const, eos, evolve, structure


class Atmosphere(unittest.TestCase):
    notebook = dict(tau0=2000, q=.65, T1=130, k1=.1)

    def test_legacy_tutorial_round_trip(self):
        column = atm.RC(nn=2, Tint=200, tau0=100, sig0=9)
        self.assertAlmostEqual(column.T0, 517.4928888, places=6)
        self.assertAlmostEqual(column.P0/const.bar, 240.2444034, places=6)
        inverse = atm.RC(nn=2, Tint=200, T0=column.T0, P0=column.P0)
        self.assertAlmostEqual(inverse.tau0, 100, places=8)
        cooling = atm.RC(nn=2, tau0=100, T0=column.T0)
        self.assertAlmostEqual(cooling.Tint, 200, places=8)
        tau = np.geomspace(1e-5, 100)
        np.testing.assert_allclose(column.tau(column.pressure(tau)), tau)

    def test_three_bad_matches(self):
        with self.assertRaises(atm.NoSolution) as caught:
            atm.RC(Tint=100, **self.notebook)
        checks = caught.exception.checks
        np.testing.assert_allclose([c.boundaries[0] for c in checks],
                                   [1.221737775, 10.848918847, 55.264870419], rtol=1e-8)
        self.assertTrue(all(not x.admissible for x in checks))
        self.assertLess(checks[0].min_conv_fraction, -.10)
        self.assertGreater(checks[2].max_slope, .72)

    def test_overbite(self):
        m = atm.RC(T0=1000, tau0=2000, T1=550, k1=.1, q=.2, dd=1)
        self.assertAlmostEqual(m.Tint, 575.58473, places=4)
        self.assertEqual([x.admissible for x in m.checks], [True, False])

    def test_detached_and_inverse(self):
        m = atm.RC(T0=508.17882214, detached=(1, 20, 40), **self.notebook)
        np.testing.assert_allclose(m.boundaries, [1.20787403, 20.12368728, 41.40299735], rtol=1e-7)
        self.assertAlmostEqual((m.Tint/100)**4, 1.07413441645, places=8)
        inverse = atm.RC(Tint=m.Tint, detached=(1.3, 18, 45), **self.notebook)
        self.assertAlmostEqual(inverse.T0, m.T0, places=6)
        t = np.r_[0, np.geomspace(1e-6, 2000, 1000)]
        T, u, v, f = m.profile(t)
        np.testing.assert_allclose(u-v+f-m.fstar_net(t), m.flux_int, rtol=1e-9)
        self.assertTrue(np.isfinite(T).all())
        self.assertGreaterEqual(f.min(), -1e-8*m.flux_int)
        for edge in m.boundaries:
            np.testing.assert_allclose(m.profile(edge-1e-8), m.profile(edge+1e-8),
                                       rtol=1e-7, atol=1e-6*m.flux_int)

    def test_quadrature_through_upper_layer(self):
        m = atm.RC(T0=508.17882214, detached=(1, 20, 40), **self.notebook)
        a, b, _ = m.boundaries
        for x, start, index, sign in [(6, a, 2, -1), (6, b, 1, 1)]:
            width = m.dd*abs(start-x)
            def source(z): return np.exp(-z)*const.sigma_sb*m.temp(x+sign*z/m.dd)**4
            val, err = quad(source, 0, width, epsrel=1e-11)
            self.assertLess(err, 1e-7*m.flux_int)
            target = val+np.exp(-width)*m.profile(start)[index]
            self.assertAlmostEqual(m.profile(x)[index]/target, 1., places=10)

    def test_flux_to_luminosity(self):
        m = atm.RC(nn=2, tau0=100, Tint=200, T1=200, k1=0.)
        g = const.G*const.Mjup/const.Rjup**2
        lum = 4*np.pi*const.Rjup**2*const.sigma_sb*200**4
        self.assertAlmostEqual(m.lum_int(const.Mjup, g)/lum, 1.)
        self.assertAlmostEqual(m.lum(const.Mjup, g)/lum, 2.)

    def test_at_gravity(self):
        m = atm.at_gravity(gsurf=1000, P0=1e6, kappa0=.2, nn=2, T0=517.4928888)
        self.assertAlmostEqual(m.tau0, 100.)
        self.assertAlmostEqual(m.Tint, 200., places=5)
        self.assertAlmostEqual(m.pressure(25), 5e5)

    def test_jupiter_transfer_integral(self):
        def t(f):
            return (1e3*f/const.sigma_sb)**.25
        m = atm.RC(Tint=t(5.4), T1=t(1.3), T2=t(7.), k1=100., k2=.06,
                   P0=1.1e6, nn=2, tau0=6., alpha=.85, gamma=1.4, dd=1.5)
        a = m.tau_rc
        val, err = quad(lambda x: m.dd*np.exp(-m.dd*(x-a))*const.sigma_sb *
                        m.temp(x)**4, a, m.tau0, epsrel=1e-10)
        self.assertLess(err/m.flux_int, 1e-8)
        bottom = const.sigma_sb*m.T0**4*np.exp(-m.dd*(m.tau0-a))
        self.assertAlmostEqual(m.frad_up(a)/(val+bottom), 1., places=9)
        self.assertAlmostEqual((m.frad_up(0)-m.fstar_net(0))/1000, 5.4)

    def test_reject_invalid_models(self):
        for params in [dict(q=1.), dict(q=0.), dict(k1=-.1), dict(T0=4.), dict(P0=1, sig0=9),
                       dict(detached=(10, 3, 1))]:
            with self.assertRaises(ValueError):
                atm.RC(nn=2, tau0=100, Tint=200, **params)
        with self.assertRaises(ValueError):
            atm.RC(nn=2, tau0=100, Tint=200).profile(110)

    def test_invert_atmosphere_table(self):
        with TemporaryDirectory() as d:
            p = Path(d)/"grid"
            p.write_text("200 3 7\n100 2 6\n100 3 5\n200 2 8\n")
            t = atm.atmospheric_bc(p)
            self.assertAlmostEqual(t(6.5, 2.5), np.sqrt(20000))
            for point in [(7, 4), (4, 2), (8, 3)]:
                with self.assertRaises(ValueError):
                    t(*point)
            p.write_text("100 2 6\n200 2 5\n100 3 6\n200 3 7\n")
            with self.assertRaises(ValueError):
                atm.atmospheric_bc(p)


class Interior(unittest.TestCase):
    def test_uniform_sphere(self):
        r = np.linspace(0, 1, 10001)
        u = structure.binding_energy(const.Mjup*r**3, const.Rjup*r)
        self.assertAlmostEqual(u/(-.6*const.G*const.Mjup**2/const.Rjup), 1., places=7)

    def test_n1_polytrope(self):
        K = 1e12
        a = np.sqrt(K/(2*np.pi*const.G))
        p = structure.hsep(1e13, eos.Polytrope(K), surface=10.)
        self.assertLess(abs(p.radius[-1]/(np.pi*a)-1), 2e-6)
        self.assertLess(abs(p.mass[-1]/(4*np.pi**2*a**3*np.sqrt(10))-1), 1e-6)
        self.assertLess(abs(p.binding/(-.75*const.G*p.mass[-1]**2/p.radius[-1])-1), 3e-6)
        self.assertLess(abs(3*p.thermal/(-p.binding)-1), 1e-5)

    def test_adiabatic_first_law(self):
        def planet(ds):
            # n=1 ideal gas, mu=1, K proportional to exp(sigma).
            return structure.at_mass(const.Mjup, eos.Polytrope(1e12*np.exp(ds)),
                                     bracket=(1e12, 1e16), rtol=1e-9, points=4097)
        h = .002
        c = (planet(h).enthalpy-planet(-h).enthalpy)/(2*h)
        self.assertLess(abs(c/planet(0.).heat_capacity_sigma-1), 3e-5)

    def test_unsupported_eos(self):
        a = eos.Adiabat(np.arange(3), [1., 2., 3.], [0., np.nan, 2.], [1., 2., 3.])
        for interval in [(1., 100.), (.5, 2.), (50., 101.)]:
            with self.assertRaises(ValueError):
                a.check_interval(*interval)

    def test_analytic_cooling(self):
        s = np.linspace(3, 1, 9)
        np.testing.assert_allclose(evolve.cooling_times(s, 4*s, s**0*2), 9-s**2)
        for bad in [([1, 2], [1, 2], [1, 2]), ([3, 2], [1, 2], [0, 1]), ([2, 1], [np.nan, 1], [1, 1])]:
            with self.assertRaises(ValueError):
                evolve.cooling_times(*bad)

    def test_evolution_recomputes_capacity(self):
        class Gas:
            def adiabat(self, s):
                return eos.Polytrope(1e12*np.exp(s-8.))
        track = evolve.evolve(const.Mjup, [8., 7.95, 7.9], eos=Gas(),
                              atmosphere=lambda s, g: 100., bracket=(1e12, 1e16))
        self.assertTrue(np.all(np.diff(track.radius) < 0.))
        self.assertGreater(np.ptp(track.dE_dsigma)/track.dE_dsigma[0], .05)
        self.assertLess(np.max(abs(track.mass_error)), 5e-7)
