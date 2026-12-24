"""Run analytic counterexamples, independent parameterizations and prior controls."""
import io
import sys
import unittest
from rip_queue.science import evidence,verdict
from repo.publication.run_clock import launch


def main(mode):
    if mode=="identities":
        from . import test_support
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_support)
        stream = io.StringIO()
        out = unittest.TextTestRunner(stream=stream,verbosity=2).run(suite)
        print(stream.getvalue(),flush=True)
        if out.testsRun!=8 or not out.wasSuccessful():
            raise ArithmeticError(stream.getvalue()[-1600:])
        evidence("identities",dict(tests=out.testsRun,detail=stream.getvalue()))
    elif mode=="controls":
        tests = launch("unittest",*("simulator.test_"+k for k in (
            "contact_clock","contact_recoil","strong_fall","moving_shell","mercury",
            "mercury_station","falling_exchange")),standard=True)
        panels={k:launch("simulator","check","--case",k,"--table",standard=True,accepted=(0,1))[-1800:]
                for k in ("earth-moon-differential-fall","lunar-scalar-inertia","j0337-reciprocal-fall",
                          "j0337-ratio-exchange","sgra-universal-clock-shadow","m87-ratio-exchange-shadow",
                          "mercury-range","mercury-linear-clock","mercury-perihelion","s2-moving-clock",
                          "gpb-frame-dragging","lares-combined-nodes")}
        if "OK" not in tests:
            raise ArithmeticError(tests)
        evidence("controls",dict(tests=tests,readings=panels))
    else:
        raise ValueError(mode)
    verdict("pass")


if __name__=="__main__":
    main(sys.argv[1])
