"""Read only existing evidence. Verify the decision table and the other sensitivity arms."""
from collections import Counter
import json
from pathlib import Path

from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from . import camera, study, transfer
from .. import two
from .... import pump

HERE = Path(__file__).parent
CLOUDS = ("10", "20", "equal")


def collect():
    records = {}
    for p in Path("/parents").glob("*.json"):
        q = json.loads(p.read_bytes())
        r = q["run"]
        if (p.stem != r["id"] or r["status"] != "completed" or
                not verified_steps(r, q["receipts"]) or len(q["files"]) != 1):
            raise ValueError(f"unverified receipt {p.stem}")
        records[p.stem] = r, next(iter(q["files"].values()))["data"], sha(p)
    manifest = json.loads((HERE/"jobs.json").read_text())["studies"]
    joined = json.loads((HERE/"review.json").read_text())
    seen = set()
    hashes = {}
    for job in manifest + [dict(score=joined["id"], revision=joined["revision"], total=3)]:
        uid = job["score"]
        run, score, digest = records[uid]
        hashes[uid] = digest
        if run["revision"] != job["revision"] or set(run["after"]) != set(score["inputs"]):
            raise ValueError("unmatched revision or inputs")
        if len(score["inputs"]) != job["total"]-1:
            raise ValueError("missing inputs")
        for key, original in score["inputs"].items():
            if records[key][2] != original:
                raise ValueError(f"changed evidence for {key}")
            if uid != joined["id"] and records[key][0]["revision"] != run["revision"]:
                raise ValueError("inconsistent trial version")
            seen.add(key)
        seen.add(uid)
    if set(records) != seen or len(records) != 343:
        raise ValueError("unmatched campaign")
    return records, hashes


def assess():
    records, hashes = collect()
    points, regimes, joined, replay = {}, {}, None, None
    refits, slopes = [], []
    for r, q, digest in records.values():
        if r["recipe"] == "drift-tube":
            label, solver = q["setting"].split("-")
            for key, data in q["profiles"].items():
                fit = camera.fit(data["frame"])
                refits.append(abs(fit["camera"]-data["comparison"]["camera"]))
                points[key, label, solver, q["ms"]] = fit["camera"]
        elif r["recipe"] == "drift-transfer":
            for key, row in q["rows"].items():
                if len(row["positions"]) != 6:
                    raise ValueError("six cycles required")
                slope = sum(i*x for i, x in enumerate(row["positions"], 1))/91.
                slopes.append(abs(slope-row["fit"]))
                points[key, q["label"], q["solver"], q["path"]] = slope
        elif r["recipe"] == "drift-tube-score":
            regimes = q["rows"]
        elif r["recipe"] == "drift-cloud-review":
            joined = q["rows"]
        elif r["recipe"] == "progress-action-score":
            replay = q
    if max(refits+slopes) > 1.e-6 or len(refits) != 891 or len(slopes) != 72:
        raise ArithmeticError("camera or slope changed")
    targets = {ms: (two.point(ms)["mean"], two.point(ms)["sigma"]) for ms in study.TIMES}
    targets.update({p: pump.READINGS[p] for p in transfer.DEPTHS})
    groups = {}
    extras, disagreements, bounds = {}, [], {}
    for key in CLOUDS:
        for label in transfer.LABELS:
            result = {}
            for name, (y, err) in targets.items():
                a, b = [points[key, label, s, name] for s in study.SOLVERS]
                ok = abs(a-y) <= 2*err, abs(b-y) <= 2*err
                flag = ("neither", "reference_only", "local_only", "both")[2*ok[0]+ok[1]]
                reported = joined[key][label]["cases"][name]
                if (reported["result"] != flag or
                        abs(reported["z"]["local"]-(a-y)/err) > 1.e-5 or
                        abs(reported["z"]["wave"]-(b-y)/err) > 1.e-5):
                    raise ArithmeticError("decision changed")
                result[name] = flag
                bounds.setdefault(name, []).extend([(a-y)/err, (b-y)/err])
            groups[key+"-"+label] = result
        for label in ("release", "stiff")+study.POWERS+tuple(study.MIXES):
            if label in transfer.LABELS:
                raise ValueError("overlapping studies")
            residuals = {}
            for ms in study.TIMES:
                y, err = targets[ms]
                if label in study.MIXES:
                    p = [regimes[key][ms]["mixtures"][label][s]["y"] for s in study.SOLVERS]
                else:
                    p = [points[key, label, s, ms] for s in study.SOLVERS]
                z = [(val-y)/err for val in p]
                if (abs(z[0]) <= 2) != (abs(z[1]) <= 2):
                    disagreements.append([key, label, ms, z])
                residuals[ms] = z
            extras[key+"-"+label] = residuals
    if not replay["ok"] or any(a["failures"] for a in replay["groups"].values()):
        raise ArithmeticError("simulator failures")
    return dict(reviewed=len(records), recipes=dict(Counter(r["recipe"] for r, _, _ in records.values())),
                hashes=hashes, refits=len(refits), max_camera_change=max(refits),
                slopes=len(slopes), max_slope_change=max(slopes),
                simulator_skipped=sum(len(a["skipped"]) for a in replay["groups"].values()),
                groups=groups, z_ranges={k: [min(a), max(a)] for k, a in bounds.items()},
                extra_z=extras, extra_disagreements=disagreements,
                extra_all_pass={s: [label for label, rows in extras.items()
                                   if all(abs(z[j]) <= 2 for z in rows.values())]
                                for j, s in enumerate(study.SOLVERS)},
                extra_5ms_minimum_z=[min(row["5"][j] for row in extras.values()) for j in (0,1)])


if __name__ == "__main__":
    evidence("audit", assess())
    verdict("diagnostic")
