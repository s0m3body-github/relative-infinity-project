"""Run a common physical prefix for every label and compare exact risks."""
from pathlib import Path
import json
from fractions import Fraction as F

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..boundaries.port import spacing_study as prev
from . import record as r

D = Path(__file__).parent
FILES = [*prev.FILES, *(D/f for f in ("__init__.py", "protocol.md", "forecast-push.json", "record.py",
         "test_record.py", "../boundaries/port/spacing_study.py", "../boundaries/port/spacing.json",
         "../boundaries/port/private.md", "../boundaries/port/dynamics.md")),
         f"rip_queue/studies/agency-record.json", f"rip_queue/recipes/agency-record-run.json",
         f"rip_queue/recipes/agency-record-score.json"]
PARTS = ["tests", *("old-"+key for key in prev.PARTS[1:]),
         *(f"{g}-{name}-{y}" for g in ("arms", "through")
           for name, count in r.LABELS.items() for y in range(count))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_record", *[prev.__package__+".test_"+key
                    for key in ("marker", "spacing", "wire", "learn", "noise", "watch")])
    if part.startswith("old-"):
        key = part[4:]
        row = prev.evaluate(key)
        old = json.loads((prev.D/"spacing.json").read_bytes())["results"][key]
        return dict(mistakes=row["mistakes"], flags=[] if row == old else ["prior"])
    kind, name, chosen = part.split("-")
    return r.sample(kind, name, int(chosen))


def review(rows):
    flags, groups, risks = [], {}, []
    for name, count in r.LABELS.items():
        data = [rows[f"arms-{name}-{y}"] for y in range(count)]
        for y, row in enumerate(data):
            other = rows[f"through-{name}-{y}"]
            for key in ("counts", "lower", "blind"):
                if row[key] != other[key]:
                    flags.append(["orientation", name, y])
            if row["counts"][y] != 72 or sum(row["counts"]) != 72:
                flags.append(["packing", name, y])
        v = data[0]
        if count == 2:
            line = [r.score(g, data[0]["counts"], data[1]["counts"]) for g in r.GUESSES]
            for z in line:
                if not (F(z["symmetric"]) == F(z["erasure"]) == F(9, 128)*F(z["g"])
                        and F(z["late"]) == F(9, 256) and z["met"] == (F(z["g"]) <= F(8, 9))):
                    flags.append(["risk", name, z["g"]])
            if risks and line != risks:
                flags.append(["location", name])
            risks = line
        if count == 16 and any(t["blind"] != [64, 64] for t in data):
            flags.append("blind")
        groups[name] = dict(size=v["size"], lower=v["lower"], parity=v["counts"][0])
    a, b = [rows[f"arms-bit0-{i}"]["counts"] for i in (0, 1)]
    quantum = [r.quantum(n, d, p, a, b) for n, d in ((0,1), (1,4), (319999,810000),
               (32,81), (320001,810000), (1,2), (3,4), (1,1)) for p in (0., .7, 2.4)]
    if any(v["flags"] for v in quantum):
        flags.append("quantum")
    routes = []
    for distance in (1, 4, 17, 64):
        for close in (distance-1, distance):
            before = r.acquired()
            values = [r.flight(distance, close)[x] for x in before]
            rate = risks[-1]["symmetric" if values[0] != values[1] else "late"]
            if (rate == "9/128") != (distance == close):
                flags.append("route")
            routes.append(dict(distance=distance, close=close, received=values, risk=rate))
    return dict(flags=flags, risks=risks, groups=groups, quantum=quantum, routes=routes,
                old=sum(k.startswith("old-") for k in rows), tests=rows["tests"]["tests"])


if __name__ == "__main__":
    run("agency-record", PARTS, FILES, evaluate, review)
