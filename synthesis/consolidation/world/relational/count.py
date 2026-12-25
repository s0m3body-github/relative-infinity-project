"""Reconstruct local contact readings without using a running time or trajectory."""
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict

HERE = Path(__file__).parent
EARLIER = HERE.parent/"edition.json"
COVERAGE = Path("synthesis/relativity/individual/tide/coverage.json")
FILES = [HERE/name for name in ("count-protocol.md", "count-push.json", "exchange-results.json",
                                "register-results.json", "inventory.json", "count.py", "test_count.py")]
SOURCES = {str(p.resolve().relative_to(Path.cwd())): sha(p) for p in FILES+[EARLIER, COVERAGE]}
CASES = {f"mass{m}-e{j}": (m, j) for m in (1, 3) for j in (6, 4, 3, 2)}
PARTS = (*CASES, "tests", "levels")
LOW, HIGH = Q(9999,10000), Q(10001,10000)


def ticks(left_ratio, right_ratio, turns):
    """Pairs (right hit, left hit) in each oscillator's calibrated proper units."""
    trace = 2+2*(left_ratio+right_ratio)
    x, y = Q(1), Q(1)
    next_x, next_y = trace-1, 1+2*right_ratio
    right, left = Q(1), Q(0)
    pairs = []
    for _ in range(turns):
        left += 2*x*y
        pairs.append((right, left))
        right += 2*x*next_y
        x, next_x = next_x, trace*next_x-x
        y, next_y = next_y, trace*next_y-y
    return pairs


def separated(length, minimum, maximum):
    return 5*minimum*length-Q(1,256) > 10*maximum+Q(1,256)


def compare(name):
    m, j = CASES[name]
    k = Q(1, 10**j)
    records = ticks(k, k/m, 8)
    # First access to the direct solution after constructing both sequences.
    sample = json.loads((HERE/"exchange-results.json").read_bytes())["results"][name]
    if sample["mass"] != m or sample["k"] != float(k):
        raise ValueError("unmatched launch")
    diffs, lengths = [], []
    left = Q(0)
    for i, (right, end) in enumerate(records):
        for hit, side, expected in ((2*i, 1, right*7*Q(9998,10000)), (2*i+1, 0, end*5*HIGH)):
            z = sample["history"][hit]
            if z["side"] != side:
                raise ValueError("wrong terminal")
            value = z["right" if side else "left"]
            diffs.append(abs(value-float(expected))/max(1., abs(value)))
        lengths.append(end-left)
        left = end

    def first(lo, hi):
        return next((i for i, d in enumerate(lengths, 1) if separated(d, lo, hi)), None)

    return dict(pairs=[[str(right),str(end)] for right,end in records],
                local_records=len(diffs), worst=max(diffs), known_gain=first(HIGH,HIGH),
                bounded_gain=first(LOW,HIGH), flags=[] if max(diffs)<1.e-9 else ["clock mismatch"])


def credit(passed, independently_calibrated):
    """Only for a single audited alternative. Levels above three need separate evidence."""
    matched = set(passed).intersection(independently_calibrated)
    return 3 if len(matched)>1 else 2 if matched else None


def levels():
    baseline = json.loads((HERE/"register-results.json").read_bytes())
    exchange = json.loads((HERE/"exchange-results.json").read_bytes())
    previous = json.loads(EARLIER.read_bytes())
    coverage = json.loads(COVERAGE.read_bytes())["entries"]
    if baseline["flags"] or exchange["flags"] or previous["regressions"]:
        raise ValueError("resolve flagged input before promotion")
    for d in (baseline, exchange):
        for filename, digest in d["sources"].items():
            if sha(Path(filename.removeprefix("/project/"))) != digest:
                raise ValueError("changed input " + filename)
    if {tuple(z) for z in previous["review"]["shared"]} != {
            (row["case"], row["scope"], row["setting"]) for row in coverage}:
        raise ValueError("earlier selection changed")
    cases = baseline["cases"]
    # Preserve the measurements, reference-only decisions and replacement identities.
    links = {}
    for z in coverage:
        links.setdefault(z["case"], []).append(
            {k: z[k] for k in ("scope", "setting", "coverage", "implementation")})
    if not links.keys() <= cases.keys():
        raise ValueError("unmatched historical comparison")
    lab = exchange["results"]["laboratory"]
    # Independent sites, two reductions per site. Compare the same signed local law.
    accepted = [c for c, v in lab["sites"].items() if v["pass"] and
                all(abs(t["difference"]) < 1.e-10 for t in v["points"])]
    controls = {"madison-strontium-clock-gradient": -9.803, "boulder-strontium-clock-gradient": -9.796}
    independent = [c for c, g in controls.items()
                   if lab["sites"][c]["calibration"]["signed_local_gravity_m_s2"] == g]
    grade = credit(accepted, independent)
    details = {}
    for name, row in cases.items():
        detail = dict(earlier=links.get(name, []), reviewed_dependency=row["mechanism"])
        for prep in ("ideal", "stage-survival"):
            level = 1 if row[prep][1] == "PASS" else None
            if name in accepted and name in independent and row["mechanism"] == name:
                level = grade
            detail[prep] = level
        details[name] = detail
    counts = {p: dict(Counter(str(row[p]) if row[p] else "ungraded" for row in details.values()))
              for p in ("ideal", "stage-survival")}
    return dict(cases=details, levels=counts, shared_law="stationary local frequency gradient only",
                decisions="register-results.json", earlier_counts=previous["review"]["counts"],
                supplement=dict(lithium=2 if lab["lithium"]["pass"] else None),
                flags=[] if grade == exchange["shared_stationary_level"] else ["review classification"])


def evaluate(part):
    if part == "levels":
        return levels()
    if part == "tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_count")
        result = unittest.TextTestRunner().run(suite)
        return dict(tests=result.testsRun,
                    flags=[(t.id(), e) for t, e in result.failures+result.errors+result.skipped])
    return compare(part)


def summary():
    from rip_queue.parallel_reductions import parents
    packets, inputs = parents("world-count-run")
    results = {}
    for parameters, files in packets:
        data = files["reading.json"]
        if data["parameters"] != parameters or data["sources"] != SOURCES:
            raise ValueError("unmatched recurrence")
        results[parameters["part"]] = data["row"]
    if set(results) != set(PARTS):
        raise ValueError("incomplete study")
    return dict(sources=SOURCES, inputs=inputs, results=results,
                flags={name: row["flags"] for name,row in results.items() if row["flags"]},
                records=sum(results[n]["local_records"] for n in CASES),
                worst=max(results[n]["worst"] for n in CASES),
                resolution={n: [results[n]["known_gain"], results[n]["bounded_gain"]] for n in CASES})


if __name__ == "__main__":
    if len(sys.argv) == 1:
        row = summary()
        evidence("summary", row)
    elif sys.argv[1] == "--report":
        print(json.dumps({part:evaluate(part) for part in PARTS}, indent=2))
        sys.exit()
    else:
        part = sys.argv[1]
        row = evaluate(part)
        evidence("reading", dict(parameters=dict(part=part), sources=SOURCES, row=row))
    verdict("gap" if row["flags"] else "diagnostic")
