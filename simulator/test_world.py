"""Public, standard-library checks of the common energy and history rule."""
import cmath
import math
import unittest

from .world import Frame, Orbit, transfer


class World(unittest.TestCase):
    def test_one_dispersion(self):
        for u in (0., .02, .7, 1.8):
            f = Frame(u)
            self.assertAlmostEqual(f.energy(0, 1), f.speed)
            self.assertAlmostEqual(f.rod * f.speed, f.clock())
            for b in (-.87, 0, .35, .9):
                p = f.rod*b/math.sqrt(1-b*b)
                E = f.energy(1, p)
                v = p*f.speed**2/E
                self.assertAlmostEqual(v, b*f.speed)
                self.assertAlmostEqual(E-v*p, f.clock(b))
                self.assertAlmostEqual(f.clock(b), f.clock(-b))

    def test_small_redshift_survives_roundoff(self):
        u = 9.8*.33/299792458**2
        self.assertAlmostEqual(Frame(0).shift_from(Frame(u))*1e17, u*1e17)
        self.assertLess(Frame(0).shift_from(Frame(0), beta=1.e-10), 0)

    def test_shadow_is_an_extremum_of_the_ray_energy(self):
        u = 4-2*math.sqrt(3)
        def impact(x):
            return 1/(x*Frame(x).energy(0,1))
        self.assertAlmostEqual(impact(u), 3*math.sqrt(3))
        self.assertLess(impact(u), min(impact(u+d) for d in (-.01,.01)))

    def test_delay_commutes_with_differences_and_preserves_a_period(self):
        n = 97
        x = [complex(math.sin(j), j*j) for j in range(n)]
        def step(z):
            return [z[j]-z[j-1] for j in range(n)]
        def apply(z):
            return [transfer(z[j], z[j-13], 13/n) for j in range(n)]
        expected, actual = step(apply(x)), apply(step(x))
        self.assertLess(max(map(abs,(a-b for a,b in zip(expected,actual)))), 3e-12)
        self.assertLess(abs(sum(actual)), 1.e-10)
        impulse = apply([1]+[0]*(n-1))
        self.assertEqual([j for j,y in enumerate(impulse) if y], [0,13])
        self.assertAlmostEqual(abs(impulse[13]), .5)

    def test_double_angle_and_sideband(self):
        for t in (0., .0625, .25, .51, 10.77):
            for m in (-1, 0, 2, 3, 5):
                x = transfer(1, cmath.exp(-2j*math.pi*m*t), t)
                self.assertAlmostEqual(abs(x)**2, math.cos(math.pi*(m-2)*t)**2)
                if m == 2:
                    self.assertAlmostEqual(x, 1)

    def test_one_orbit_scale(self):
        x = Orbit(5.e-6, 6.e-6, 80., 0)
        self.assertAlmostEqual(x.power_ratio(), 1)
        self.assertAlmostEqual(x.rate()/Orbit(6.e-6, 5.e-6, 80., 0).rate(), 1)
        y = Orbit(1.e-5, 1.2e-5, 160., 0)
        self.assertAlmostEqual(x.rate()/y.rate(), 1)
        self.assertAlmostEqual(y.crossing/x.crossing, 2)
        self.assertLess(x.rate(), 0)
        self.assertLess(x.rate(1.e-10), x.rate())

    def test_eccentric_history_is_closed(self):
        b = Orbit(7.e-6, 6.e-6, 28000., .617)
        z = [b.emission((j+.5)/4096) for j in range(4096)]
        self.assertLess(abs(sum(x for x,_ in z))/4096, 1.e-12)
        self.assertLess(abs(sum(a for _,a in z))/4096, 1.e-12)
        self.assertLess(b.power_ratio(), 1)
        self.assertAlmostEqual(b.power_ratio(2048), b.power_ratio(8192), places=11)

    def test_domain(self):
        for call in (lambda: Frame(2), lambda: Frame(-1),
                     lambda: Frame(0).clock(1), lambda: Frame(0).clock(-1),
                     lambda: Orbit(0,1,1,0), lambda: Orbit(1,1,1,1),
                     lambda: Orbit(1,1,3,0).rate(100),
                     lambda: Orbit(1,1,1,.6).rate(1.e-8)):
            with self.assertRaises(ValueError):
                call()
