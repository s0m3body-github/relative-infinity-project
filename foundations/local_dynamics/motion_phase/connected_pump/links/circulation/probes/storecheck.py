"""Short matched calibration and interruption trial."""
import unittest
from . import maps, store, test_store
from rip_queue.science import evidence, verdict


def checks():
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(
            test_store)).wasSuccessful():
        raise AssertionError("store controls")


if __name__=="__main__":
    checks()
    evidence("pilot",{arm:store.run(2.5,.25,arm,maps.grid("pilot")) for arm in ("store","flip","noise0")})
    verdict("diagnostic")
