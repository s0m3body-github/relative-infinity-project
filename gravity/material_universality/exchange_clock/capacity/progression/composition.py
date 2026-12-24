"""Direct and two-stage clock comparisons on a complete archived S2 calibration."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from . import star as s


def difference(name, f, v2):
    """Inverse clock ratio minus the two successive calibrated inverse ratios."""
    return 1/s.clock(name, f, v2) - 1/(f*np.sqrt(1-v2))


def distance(delta, covariance):
    # Size of the forecast difference in the geometric forecast metric.
    # This descriptive distance is neither a significance nor a likelihood ratio.
    return float(np.sqrt(delta @ np.linalg.solve(covariance, delta)))


def tails(row):
    return {k: row["scores"][k]["tail"] for k in ("joint", "astrometry", "spectra")}


def metric(row):
    return np.asarray(row["scores"]["covariance"])


def read_inputs():
    manifest = json.loads(Path(__file__).with_name("studies.json").read_text())
    studies = {a["study"]: a["revision"] for a in manifest["studies"]}
    names = {f"progress-star-{i}": i for i in range(len(s.PAIRS))}
    groups = [[] for _ in s.PAIRS]
    hashes = {}
    for path in sorted(Path("/parents").glob("*.json")):
        data = json.loads(path.read_bytes())
        r = data["run"]
        key = r["recipe"]
        if (key not in names or r["revision"] != studies[key] or r["id"] != path.stem
                or r["status"] != "completed" or not verified_steps(r, data["receipts"])):
            raise ValueError(f"unverified predecessor {path.name}")
        hashes[path.stem] = sha(path)
        groups[names[key]].append((r["parameters"], {"star.json": data["files"]["star.json"]["data"]}))
    return groups, hashes


def assess(case):
    groups, hashes = read_inputs()
    shared = None
    results = {}
    for i, group in enumerate(groups):
        panel = s.reduce(group, i, case_only=case)[case]
        checks = {k: panel[k] for k in ("measured", "errors", "covariance")}
        if shared is None:
            shared = checks
        if checks != shared:
            raise ValueError("the observed readings changed")
        for law in s.PAIRS[i]:
            results[law] = panel[law]
    a = s.joint.configuration(case)
    reference = results["gr"]
    hist = s.orbit(np.array(reference["base"]["orbit"]), a.dates)
    idx = np.r_[np.zeros(a.na, dtype=bool), ~a.b]
    if idx.sum() != 19:
        raise ValueError("wrong spectroscopy selection")
    fixed = s.read(hist, "gr")[2][idx]
    contrast = {}
    for law, values in results.items():
        direct = s.read(hist, law)[2][idx] - fixed
        via = (hist["slope"] * difference(law, hist["f"], hist["v2"]))[idx] * s.C * s.fit.KMS
        np.testing.assert_allclose(direct, via, atol=1e-8, rtol=1e-10)
        delta = np.asarray(values["prediction"]) - reference["prediction"]
        residual = np.asarray(values["residual"])[-19:]
        row = dict(fixed_difference_kms=direct.tolist(),
                   fixed_max_kms=float(abs(direct).max()),
                   refit_difference=delta.tolist(),
                   refit_max_kms=float(abs(delta[-19:]).max()),
                   spectrum_rms_kms=float(np.mean(residual**2)**.5),
                   scored=values["scored"], missing=values["missing"])
        if values["scored"]:
            row.update(tails=tails(values),
                       joint_ci=values["conditional95"], joint_pass=values["passed"])
            if reference["scored"]:
                cov = metric(reference)
                row["geometric_distance"] = distance(delta, cov)
        contrast[law] = row
    return dict(case=case, observations=shared, results=results, contrast=contrast,
                dates=[r.date for keep, r in zip(a.late, a.rv) if keep],
                inputs=hashes)


if __name__ == "__main__":
    from . import test_composition, test_star
    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(t)
                               for t in (test_star, test_composition))
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("clock comparison checks")
    evidence("composition", assess(sys.argv[1]))
    verdict("diagnostic")
