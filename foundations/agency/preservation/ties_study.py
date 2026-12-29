"""Do equal scores force a survival trade? Replay the old controller at both endpoints."""
import json
from fractions import Fraction as F
from pathlib import Path

from .batch import plain, submit, tests
from .ties import effects, operation, envelope

OLD = json.loads(Path(__file__).with_name("keepcustody.json").read_text())["results"]
PARTS = sorted(k for k in OLD if k != "tests")


def evaluate(k):
    if k == "tests":
        return tests("foundations.agency.preservation.test_custody",
                     "foundations.agency.preservation.test_ties")
    prev = OLD[k]
    a, b = tuple(prev["a"]), tuple(prev["b"])
    flags, checked, summary, keep = [], 0, {}, {}
    for tag, pair in prev["result"].items():
        hh, pp = tag.split("_")
        h, p = int(hh), F(pp)
        for j, old in enumerate(pair):
            credit, blank, live = operation(a, b, h, p, old["tree"])
            if (credit, blank, live) != tuple(F(old[x]) for x in ("score", "erased", "live")):
                flags.append(["operation", tag, j])
            for burn in (False, True):
                z = effects(a, b, h, p, bool(j), burn)
                checked += 1
                f, t = z["fixed"], z["tested"]
                if burn:
                    if (f[0], t[0]) != (F(old["skip"]), F(old["strength"])):
                        flags.append(["score", tag, j])
                    if not f[1] <= F(old["original"]) <= f[2] or not t[1] <= live <= t[2]:
                        flags.append(["survival", tag, j])
                code = ("allow" if burn else "safe")+str(j)
                row = summary.setdefault(code, dict(buy=0, gain=0, loss=0, overlap=0, ambiguity=0))
                row["ambiguity"] += int(f[1] != f[2] or t[1] != t[2])
                if z["buy"]:
                    row["buy"] += 1
                    row[z["change"]] += 1
                if k in ("f28", "f34", "f54", "f81"):
                    keep[tag, code] = z
    hull = {}
    if k in ("f28", "f34", "f54", "f81"):
        for safe in (False, True):
            for copy in (False, True):
                hull[("safe" if safe else "allow")+str(int(copy))] = envelope(
                    a, b, 3 if k == "f54" else 1, copy, not safe)
    return plain(dict(flags=flags, summary=summary, checked=checked, examples=keep, hull=hull))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for group, base in rows["f54"]["summary"].items():
        report[group] = {field: sum(rows[k]["summary"][group][field] for k in PARTS)
                         for field in base}
    return dict(flags=flags, tests=rows["tests"]["tests"], report=report,
                compared=sum(rows[k]["checked"] for k in PARTS))


if __name__ == "__main__":
    submit("keepties", PARTS, ["keepsign.json", "body-plan.md", "custody-plan.md", "ties-plan.md",
           "reserves.py", "custody.py", "test_custody.py", "test_ties.py", "ties.py",
           "issued/test_custody.py.txt", "keepcustody.json", "../lifetime/planner.py"], evaluate, review)
