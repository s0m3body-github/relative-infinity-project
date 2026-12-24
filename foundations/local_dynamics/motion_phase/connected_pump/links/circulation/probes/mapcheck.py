"""Fast one-cycle controls for both matched propagators."""
import unittest
from . import maps, test_map
from rip_queue.science import evidence, verdict


def checks():
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(
            test_map)).wasSuccessful():
        raise AssertionError("map comparison")


if __name__ == "__main__":
    checks()
    evidence("pair",{str(loc):maps.run(2.5,loc,.25,1,0.,maps.grid("pilot")) for loc in (4,6)})
    verdict("diagnostic")
