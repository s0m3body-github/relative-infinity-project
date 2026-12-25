"""Independent generators, instrument and forecast stages of the blind experiment."""
import math
import secrets
import sys
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict

RECIPE = "observability-identify"
SHARDS = tuple("predict"+str(i) for i in range(5))


def prerequisites(*roles):
    packets, hashes = parents(RECIPE)
    inputs = {params["role"]: files["reading.json"] for params, files in packets}
    if set(inputs) != set(roles) or len(inputs) != len(roles):
        raise ValueError("Unexpected observer inputs")
    return inputs, hashes


def calibrate(p, sign, lam, angle):
    from . import stream
    n = 4096
    # Only eight characteristics each side can reach this tap before the deadline.
    x = np.arange(-n, n)/n
    w = np.sin(.85)/np.cosh(x*np.sin(.85)-.425j)
    h = sign*math.sqrt(p*(1-p))
    a, b = math.cos(angle), math.sin(angle)
    u, v = a*w+b*w.conj(), a*w.conj()-b*w
    z = np.stack([u*(1-p-1j*h), v*(1-p-1j*h), u*(p+1j*h), v*(p+1j*h)], axis=1)
    ratios = []
    for sample in range(3):
        if sample:
            stream.evolve(z, np.ones_like(x), n, n//1024, 0, lam)
        A, B, C, D = z[n]
        ratios.append((A+C)/(B+D))
    return np.log(np.array(ratios[1:])/ratios[0])


def exact(states, laws, j):
    i = states["order"][j]
    p, sign = states["states"][i]
    b, lam = laws["angles"][i], laws["laws"][i]
    Z = calibrate(p, sign, lam, b)-calibrate(0., 1, lam, b)
    J = 4*(1-math.cos(.85))*math.sin(2*b)
    return J, np.stack((Z.real, Z.imag), axis=1)


def sensor(states, laws):
    rng = secrets.SystemRandom()
    rows = []
    for j in range(15):
        J, Z = exact(states, laws, j)
        rows.append(dict(J=J*(1+rng.uniform(-.0005, .0005)),
                         Z=[[v+rng.uniform(-1e-9, 1e-9) for v in pair] for pair in Z]))
    return rows


def stage(role):
    if role == "states":
        from . import draw_states
        return draw_states.draw()
    if role == "laws":
        from . import draw_laws
        rng = secrets.SystemRandom()
        return dict(**draw_laws.draw(), angles=[rng.uniform(.11, .15) for _ in range(15)])
    if role == "sensor":
        inputs, _ = prerequisites("states", "laws")
        return sensor(**inputs)
    if role in SHARDS:
        from . import inference
        inputs, _ = prerequisites("sensor")
        return {str(i): inference.forecast(inputs["sensor"][i])
                for i in range(SHARDS.index(role), 15, len(SHARDS))}
    if role == "freeze":
        inputs, _ = prerequisites(*SHARDS)
        rows = {k: v for shard in inputs.values() for k, v in shard.items()}
        if set(rows) != set(map(str, range(15))):
            raise ValueError("Incomplete forecast")
        tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(
            __package__+".test_inference"))
        if not tests.wasSuccessful():
            raise ValueError("Estimator tests failed")
        return dict(protocol="79cb68165a05c2c739a6aeb35304b2207bcdd18b",
                    axes=["original", "quarter turn"], columns=["centroid", "normalized rate"],
                    fixed="diagnostic at lambda=1/3", tests=tests.testsRun,
                    trials=[rows[str(i)] for i in range(15)])
    raise ValueError(role)


if __name__ == "__main__":
    evidence("reading", stage(sys.argv[1]))
    verdict("diagnostic")
