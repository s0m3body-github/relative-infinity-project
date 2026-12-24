"""Separate empirical falsifier for the original oscillator. No optical or Wu fit."""
import unittest
from simulator.evidence import evaluate
from simulator import test_electron_supplies, test_neighborhood_measurements
from rip_queue.science import evidence, verdict

if __name__ == "__main__":
    loader = unittest.defaultTestLoader
    tests = unittest.TestSuite([loader.loadTestsFromModule(test_electron_supplies),
        loader.loadTestsFromTestCase(test_neighborhood_measurements.SimultaneousDriveTests)])
    if not unittest.TextTestRunner().run(tests).wasSuccessful():
        raise AssertionError("independent clock and spin controls")
    out = {}
    for prep in ("ideal","stage-survival"):
        out[prep] = {}
        for case in ("ytterbium-drift-electron-oscillator","quasar-hydrogen-electron-oscillator",
                     "simultaneous-qubit-phase"):
            row, = evaluate(preparation=prep, case=case)
            if case.startswith("ytterbium"):
                if (row["status"],row["standard"]["status"]) != ("GAP","PASS"):
                    raise ValueError("lost independent counterexample")
            out[prep][case] = row
    evidence("clock",out)
    verdict("gap")
