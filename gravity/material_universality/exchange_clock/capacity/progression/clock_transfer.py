"""What if the S2 clock applies unchanged to an ion in Earth's local laboratory?"""
from itertools import product
import math
import unittest

from rip_queue.science import evidence, verdict
from synthesis.relativity.parity import clocks
from .. import drift
from . import star

# Nominal spherical Earth. A is the inverse lapse less one, relative to infinity.
U = 9.80 * 6371000 / clocks.C**2
A = math.expm1(-.5 * math.log1p(-2*U))


def coefficients(q, a, eta, frame):
    # For eta=0 recover the stellar family, for eta=1 and b=0 the product.
    # G_i = (1+A)(1+B_i)/(1+A+B_i+eta*A*B_i+2*b*sqrt(A*B_i))
    #     = (1+c_i)/(1+k_i*b). Compute c_i directly to avoid cancellation.
    def terms(y):
        motion = 2*math.sinh((y+frame)/2)**2
        den = 1+a+motion+eta*a*motion
        return (1-eta)*a*motion/den, 2*math.sqrt(a*motion)/den
    c0, k0 = terms(q["y0"])
    c1, k1 = terms(q["y1"])
    return (c1-c0)/(1+c0), k0, k1


def ppb(q, a, eta, b, frame):
    delta, k0, k1 = coefficients(q, a, eta, frame)
    return 1e9*(delta + b*((1+delta)*k0-k1))/(1+b*k1)


def interval(q, a, eta, frame):
    delta, k0, k1 = coefficients(q, a, eta, frame)
    if not 0 <= k0 < k1 < 1:
        raise ValueError("the two speed classes do not order the response")
    def inverse(z):
        target = (q["observed"]+z*q["sigma"])*1e-9
        return (delta-target)/((1+target)*k1-(1+delta)*k0)
    return [inverse(2.), inverse(-2.)]


def predict(q, a, name, frame=0.):
    if name == "omit":
        return 1e9*(math.cosh(q["y1"]+frame)/math.cosh(q["y0"]+frame)-1.)
    return ppb(q, a, float(name == "gr"), star.BETA.get(name, 0.), frame)


def measure(q, a, frame):
    return dict(observation=q, velocities=[math.tanh(q["y0"]),math.tanh(q["y1"])],
                predictions={name: clocks.reading(predict(q, a, name, frame), q["observed"], q["sigma"])
                             for name in star.LAWS},
                b_range=interval(q, a, 0., frame),
                product_b_range=interval(q, a, 1., frame))


def scan():
    instruments = drift.instruments(0,0,0,0)
    results = {}
    for i, site in enumerate(("Heidelberg", "Darmstadt")):
        base = measure(instruments[i], A, 0.)
        # Carry over the correlated-error alternatives and the slow beam speed rounding.
        speeds = tuple(product(drift.CHOICES,repeat=2)) if i == 0 else ((0,0),)
        trials = []
        for rho, (lo,hi), scale, frame in product(drift.CHOICES, speeds, (.5,1.,2.), (-2.e-6,0.,2.e-6)):
            q = drift.instruments(rho,rho,lo,hi)[i]
            trial = measure(q, A*scale, frame)
            trials.append(dict(correlation=rho/2, speed_steps=[lo,hi], scale=scale,
                               rapidity=frame, **trial))
        results[site] = dict(base=base, sensitivity=trials,
            union_envelope=[min(z["b_range"][0] for z in trials),
                            max(z["b_range"][1] for z in trials)],
            any_pass={name:any(z["predictions"][name]["pass"] for z in trials) for name in star.LAWS},
            all_pass={name:all(z["predictions"][name]["pass"] for z in trials) for name in star.LAWS})
    b0, b1 = [v["base"]["b_range"] for v in results.values()]
    return dict(earth_A=A, records=results, common_b=[max(b0[0], b1[0]),min(b0[1], b1[1])])


if __name__ == "__main__":
    from . import test_clock_transfer, test_composition, test_star
    from .. import test_drift
    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(t)
                               for t in (test_clock_transfer, test_composition, test_star, test_drift))
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("lithium and stellar controls")
    evidence("clock_transfer",scan())
    verdict("diagnostic")
