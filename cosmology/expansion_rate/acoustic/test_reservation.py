"""Only synthetic releases are used in these controls."""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from . import reservation as r


def fixture():
    return dict(group="mock:future", sources=["mock:volume"], redshifts=[.65, 1.05],
                independent=True, unseen=True, disjoint=True, primary=True)


class Reserved(unittest.TestCase):
    def test_reject_reuse_and_target_fields(self):
        for change in (dict(group="DESI-DR2"), dict(sources=["DESI-DR2"]),
                       dict(independent=False), dict(disjoint=False), dict(unseen=False),
                       dict(redshifts=[.65, .65]), dict(redshifts=[.3, .4]),
                       dict(redshifts=[.8, .7]), dict(targets=[0.]*4)):
            with self.assertRaises(ValueError):
                r.prepare(dict(fixture(), **change))
        with self.assertRaises(ValueError):
            r.prepare(fixture(), used={"mock:volume"})

    def test_joint_uncertainty_and_first_opening(self):
        packet = r.prepare(fixture())
        trial, ref = packet["local"], packet["microwave"]
        self.assertNotEqual(trial["prediction"], ref["prediction"])
        self.assertNotEqual(trial["covariance"][0][3], 0.)
        survey = [[float(i==j) for j in range(4)] for i in range(4)]
        y = ref["prediction"]
        unchanged = deepcopy(packet)
        used = set()
        scores = r.open_group(packet, y, survey, used)
        self.assertEqual(packet, unchanged)
        self.assertEqual(scores["microwave"]["chi2"], 0.)
        self.assertGreater(scores["local"]["chi2"], 0.)
        self.assertTrue(all(x < 0 for x in scores["local"]["signed"]))
        with self.assertRaises(ValueError):
            r.open_group(packet, y, survey, used)
        with self.assertRaises(ValueError):
            r.prepare(dict(fixture(), group="alias"), used)
        broken = deepcopy(packet)
        broken["local"]["prediction"][1] += .02
        with self.assertRaises(ValueError):
            r.open_group(broken, y, survey, set())

    def test_durable_receipt_precedes_failed_read(self):
        with TemporaryDirectory() as folder:
            forecast, missing, receipt = [Path(folder)/f for f in ("sealed", "missing", "opened")]
            forecast.write_text(json.dumps(r.prepare(fixture())))
            digest = sha256(forecast.read_bytes()).hexdigest()
            with self.assertRaises(ValueError):
                r.consume(forecast, "invalid", missing, receipt)
            self.assertFalse(receipt.exists())
            with self.assertRaises(FileNotFoundError):
                r.consume(forecast, digest, missing, receipt)
            self.assertTrue(json.loads(receipt.read_text())["consumed"])
            with self.assertRaises(FileExistsError):
                r.consume(forecast, digest, missing, receipt)

    def test_bad_covariance_consumes_the_group(self):
        for change in (-1., float("nan"), 0.):
            used = set()
            c = [[float(i == j) for j in range(4)] for i in range(4)]
            c[1][1] = change
            with self.assertRaises(ValueError):
                r.open_group(r.prepare(fixture()), [1.]*4, c, used)
            self.assertIn("mock:future", used)
