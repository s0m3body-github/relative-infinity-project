"""Join the two independent studies at fixed preparation, instrument and resolution."""
import json
from pathlib import Path
import unittest

from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from . import study, transfer
from .. import two
from .... import pump

ROOT = Path(__file__).parent


def pair(pred, center, width):
    z = {s: (v-center)/width for s, v in pred.items()}
    ok = (abs(z["local"]) <= 2, abs(z["wave"]) <= 2)
    result = {(True, True): "both", (False, False): "neither",
              (False, True): "reference_only", (True, False): "local_only"}
    return dict(predictions=pred, z=z, result=result[ok], measured=center, error=width)


def reports():
    rows, hashes = {}, {}
    for job in json.loads((ROOT/"jobs.json").read_text())["studies"]:
        name = job["study"]
        if name not in ("drift-tube", "drift-transfer"):
            continue
        path = Path("/parents")/(job["score"]+".json")
        d = json.loads(path.read_bytes())
        run = d["run"]
        if (run["id"] != job["score"] or run["status"] != "completed"
                or run["revision"] != job["revision"] or run["recipe"] != name+"-score"
                or not verified_steps(run, d["receipts"])):
            raise ValueError("unverified study")
        q = d["files"]["summary.json"]["data"]
        if len(q["inputs"]) != job["total"]-1 or set(q["inputs"]) != set(run["after"]):
            raise ValueError("unmatched trials")
        hashes[job["score"]] = sha(path)
        rows[name] = q["rows"]
    return rows["drift-tube"], rows["drift-transfer"], hashes


def assess():
    clouds, controls, hashes = reports()
    out = {}
    for initial in ("10", "20", "equal"):
        speeds = clouds[initial]
        if set(speeds) != set(study.TIMES):
            raise ValueError("missing speed observations")
        out[initial] = {}
        for label in transfer.LABELS:
            cases = {}
            for ms, v in speeds.items():
                target = two.point(ms)
                if v["observation"] != target:
                    raise ValueError("digitization changed")
                pred = {s: v["nominal"][s]["y"] + v["changes"][s].get(label, 0.)
                        for s in study.SOLVERS}
                if abs(pred["local"]-pred["wave"]-v["paired"][label]) > 1e-10:
                    raise ValueError("wrong resolution pairing")
                cases[ms] = pair(pred, target["mean"], target["sigma"])
            for p in transfer.DEPTHS:
                samples = controls[p][label]
                pred = {s: samples[s]["rows"][initial]["fit"] for s in study.SOLVERS}
                cases[p] = pair(pred, *pump.READINGS[p])
            out[initial][label] = dict(cases=cases, groups={
                group: [k for k, v in cases.items() if v["result"] == group]
                for group in ("reference_only", "neither", "both", "local_only")})
    return dict(rows=out, inputs=hashes)


if __name__ == "__main__":
    from . import test_review
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_review)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("joint comparison")
    evidence("summary", assess())
    verdict("diagnostic")
