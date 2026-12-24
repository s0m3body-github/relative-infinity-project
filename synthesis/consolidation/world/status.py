"""Reconcile the fixed selection with the full register and inspect central inputs."""
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import re
import sys
import unittest

from rip_queue.data import save, sha
from rip_queue.science import evidence, verdict, work
from synthesis.relativity.parity.audit import LABELS, EXTENDED
from . import more, readings as r

CROSSING = r.HERE / "reaction/source/laboratory/response/crossing"
TABLE = Path("simulator/measurement-results.csv")
EXPLICIT = re.compile(r"\b(?:GR|SR|[Gg]eneral relativity|[Ss]pecial relativity)\b")
FALL = {"microscope-material-fall": 15, "be-ti-material-fall": 13,
        "rb-isotope-material-fall": 12, "rb-k-shell-fall": 7}
PARTS = (*r.PREPS, "rates", "pulses", "tests")
FILES = [TABLE, r.HERE/"status-protocol.md", r.HERE/"test_status.py", Path(__file__),
         r.HERE/"edition.json", r.HERE/"more.py", CROSSING/"flight_regression.json",
         CROSSING/"short_kicks_results.json", *(r.HERE.parent/f"parity-{p}.json.gz" for p in r.PREPS)]
SOURCES = {**r.SOURCES, **{str(p.resolve().relative_to(r.HERE.parents[2])): sha(p) for p in FILES}}


def central(points, band):
    lo, hi = band
    result = {}
    for model in ("reduced", "standard"):
        rate, = {p[model] for p in points}
        result[model] = dict(rate=rate, inside=lo <= rate <= hi,
                             residuals=[rate-p["observed"] for p in points])
    return result


def derivatives(rows):
    results = {}
    for case, row in rows.items():
        if "orbital period derivative" not in row["unit"]:
            continue
        points = row["points"]
        if case in r.G["pulsars"]:
            p, = points
            band = [p["observed"] + k*p["observed_se"] for k in (-2, 2)]
        else:
            band = row["details"]["band"]
        results[case] = dict(unit=row["unit"], band=band, criterion=row["criterion"],
                             range=dict(reduced=row["passed"], standard=row["standard"] == "PASS"),
                             central=central(points, band), points=points)
    return results


def rates():
    rows = derivatives(r.archive("edition")["readings"])
    systems = {}
    for case, row in rows.items():
        if not row["range"]["standard"]:
            continue
        name = case.split("-")[0]
        decision = {k: v["inside"] for k, v in row["central"].items()}
        if systems.setdefault(name, decision) != decision:
            raise ValueError(f"{name} nominal decisions depend on reduction")
    return dict(rows=rows, systems=systems,
                reference_only=[k for k, v in systems.items() if v["standard"] and not v["reduced"]],
                central_counts={k: sum(v[k] for v in systems.values()) for k in ("standard", "reduced")})


def falling(prep, case):
    z = r.registered(prep, case)
    p, = z["comparison"]["points"]
    # The existing closed-body response vanishes for universal motion.
    # In that limit the relative acceleration and symmetric Eötvös ratio coincide.
    response = more.fall()
    if response != 0:
        raise ValueError("use the two material accelerations for a nonuniversal response")
    y = response * 10**FALL[case]
    limit = 1.96*p["observed_se"]
    if not z["standard"]["theory"].startswith("GR universal free fall") or p["standard"] != 0:
        raise ValueError(case)
    return dict(point=p, reduced=y, reduced_minus_observed=y-p["observed"],
                reduced_inside=abs(y-p["observed"]) <= limit, half_width=limit,
                original=z["status"], reference=z["standard"]["status"], unit=z["comparison"]["unit"],
                source=z["source"], criterion=z["criterion"], digest=r.parity.fingerprint(z))


def register(prep):
    receipt = json.loads((CROSSING/"flight_regression.json").read_bytes())["results"][prep]["parity"]
    archived = json.loads(gzip.decompress((r.HERE.parent/f"parity-{prep}.json.gz").read_bytes()))
    path = work()/"raw/check.json"
    save(path, archived)
    reused = sha(path) == receipt["sha256"]
    data = archived
    if not reused:
        data = r.parity.assess(r.simulator.evaluate(prep), prep)
        save(path, data)
        if sha(path) != receipt["sha256"]:
            raise ValueError("current register disagrees with last replay")
    with TABLE.open() as stream:
        table = {z["case"]: z for z in csv.DictReader(stream) if z["preparation"] == prep}
    if len(table) != data["cases"] or data["preparation"] != prep or data["protocols_to_review"]:
        raise ValueError("incomplete register")
    family = LABELS | EXTENDED
    selected = [z for z in data["targets"] if table[z["case"]]["reference_family"] in family]
    coverage = r.coverage.read("coverage.json")
    edition = r.archive("edition")
    entries = coverage["entries"]
    key = lambda z: (z["case"], z["scope"], z["setting"])
    index = {key(z): z for z in entries}
    if len(selected) != len(index) or {key(z) for z in selected} != index.keys():
        raise ValueError("selection changed")
    for z in selected:
        if any(index[key(z)][k] != z[k] for k in ("status", "replay", "reference", "candidate")):
            raise ValueError(key(z))
    review = json.loads(json.dumps(r.partition(entries, edition["readings"])))
    if (coverage["edition"] != edition["edition"] or review != edition["review"]
            or review["remaining"] or edition["regressions"]):
        raise ValueError("shared replay does not account for the selection")
    extras = {k: [z["hajduch_verdict"], z["reference_verdict"]] for k, z in table.items()
              if z["reference_family"] not in family and EXPLICIT.search(z["reference"])}
    if {k for k, v in extras.items() if v[1] == "PASS"} != FALL.keys():
        raise ValueError(f"review additional references {extras}")
    unresolved = [z for z in data["targets"] if z["status"] in ("open", "unscored")]
    if len(unresolved) != receipt["open_targets"]:
        raise ValueError("unclassified target")
    direct = {z["case"] for z in entries if z["scope"] == "case" and z["coverage"] == "direct"}
    replacements = {z["case"]: z["implementation"] for z in entries if z["coverage"] == "replacement"}
    if not set(replacements.values()) <= direct:
        raise ValueError("a replacement is outside the direct passes")
    return dict(reused=reused, register=receipt, selected=review["counts"], direct=len(direct),
                replacements=replacements, unresolved_by_scope=dict(Counter(z["scope"] for z in unresolved)),
                original_open=[z for z in selected if z["status"] == "open"], extra_references=extras,
                fall={case: falling(prep, case) for case in FALL})


def pulses():
    packet = json.loads((CROSSING/"short_kicks_results.json").read_bytes())
    if packet["flags"] or len(packet["inputs"]) != 378:
        raise ValueError("unresolved mesh or missing trials")
    out = {}
    for name, row in packet["summary"].items():
        groups = row["groups"]
        if set(groups)-{"excluded", "example"} or sum(map(len, groups.values())) != 189:
            raise ValueError("unresolved field")
        periods = [int(k.split("_")[1]) for k in groups.get("example", [])]
        result = dict(count=len(periods), excluded=len(groups["excluded"]))
        if periods:
            p = row["largest"]
            dt = max(periods)
            if int(p["key"].split("_")[1]) != dt or p["score"]["lost"]:
                raise ValueError("wrong example")
            result.update(example=p["key"], period_us=dt, earlier_gaussian_at_next_centre=2**(-4*(dt/60)**2),
                          probes_mG=p["probes"], axis_mG=p["axis"], misses=p["score"]["miss"],
                          upper_pull=p["score"]["pull"][21], repeats=[q[1] for q in p["score"]["raw_pull"][-2:]])
        out[name] = result
    return dict(change=packet["change"], groups=out)


def controls():
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_status", "simulator.test_world", "simulator.test_material_transport",
         "simulator.test_material_universality", "simulator.test_charged_binding"])
    result = unittest.TextTestRunner().run(suite)
    if not result.wasSuccessful() or result.skipped:
        raise ValueError("status controls")
    return result.testsRun


if __name__ == "__main__":
    if len(sys.argv) > 1:
        part = sys.argv[1]
        row = register(part) if part in r.PREPS else dict(tests=controls, rates=rates, pulses=pulses)[part]()
        evidence("reading", dict(parameters=dict(part=part), sources=SOURCES, row=row))
        verdict("diagnostic")
    else:
        packets, ids = r.collect("world-status-run", dict(part=PARTS), lambda z: z["sources"] == SOURCES)
        rows = {k: packets[k,]["row"] for k in PARTS}
        a, b = [rows[k] for k in r.PREPS]
        if any(a[k] != b[k] for k in a if k not in ("register", "reused")):
            raise ValueError("separate preparation results required")
        losses = [k for k, v in a["fall"].items() if not v["reduced_inside"]]
        evidence("summary", dict(sources=SOURCES, inputs=ids, results=rows, lost_fall=losses))
        verdict("gap" if losses or rows["rates"]["reference_only"] else "diagnostic")
