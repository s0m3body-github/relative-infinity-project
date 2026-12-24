"""Scheduled controls and throughput measurement for the trapped-cloud study."""
import time
import unittest
from rip_queue.science import evidence, verdict
from . import test_tube, evolve, camera


def checks():
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_tube)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("trapped cloud controls")


if __name__ == "__main__":
    checks()
    x, trap, short, long = evolve.mesh(20, 24, .15, (30., 30.))
    E, U, w = evolve.initial(trap+short+long, 20, 48)
    out = dict(compiled=evolve.njit is not None, tail=w[:, 48:].sum(1).tolist())
    for method, opt in ((evolve.local, (.44, 0.)), (evolve.wave, (512,))):
        start = time.monotonic()
        signal, action, error = method(x, trap+short, 30., E[:48], U, 20, 5., *opt)
        out[method.__name__] = dict(seconds=time.monotonic()-start, error=error,
             images=[camera.observe(x, signal@v[:48], 3., 0.) for v in w])
    evidence("pilot", out)
    verdict("diagnostic")
