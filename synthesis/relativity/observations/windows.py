"""Locate J1906 pulse windows before using any of the published impact angles."""
import unittest
from . import channels as c,test_channels
from rip_queue.science import evidence,verdict

if __name__=="__main__":
    tests=unittest.defaultTestLoader.loadTestsFromModule(test_channels)
    if not unittest.TextTestRunner().run(tests).wasSuccessful():raise ValueError("channels")
    evidence("windows",dict(samples=[c.features(i) for i in range(47)]))
    verdict("diagnostic")
