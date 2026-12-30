"""Portable replay of the finite studies and the original 882-probe design."""
import json
from pathlib import Path
import sys

from . import cap, life, cut, noise, blind, back, figure
from ..port import backward, reverse
from ..verify import same

HERE = Path(__file__).parent
MODULES = dict(cap=cap, life=life, cut=cut, noise=noise, blind=blind)
SPLITS = dict(cap=20, life=14, cut=8, noise=4, blind=6, previous=4)
JOBS = [f"{name}-{j}" for name, count in SPLITS.items() for j in range(count)]
KEYS = dict(cap="table", life="grid", cut="comparisons", noise="grid", blind="check")
PREVIOUS = [f"12-9-{i}" for i in range(4)]


def load(name):
    filename = "../port/reverse" if name == "previous" else name
    return json.loads((HERE/(filename+".json")).read_text())


def replay(job):
    name, ix = job.split("-")
    mod = reverse if name == "previous" else MODULES[name]
    cases = PREVIOUS if name == "previous" else mod.PARTS
    parts = cases[int(ix)::SPLITS[name]]
    table = load(name)
    same({}, table["flags"], name)
    checks = 0
    for part in parts:
        d = mod.trial(part)
        same(table["results"][part]["data"], d, name+"/"+part)
        if name == "cap":
            mode, k = part.split("-")
            for seq, row in zip(cap.schedules(mode), d, strict=True):
                checks += back.check(int(k), seq, row)
        elif name == "previous":
            phase = int(part.split("-")[-1])
            seq = tuple(int(j == phase) for j in reverse.reverse_order(9, 12))
            checks += backward.check(seq, 9, d)
    return dict(name=name, cases=parts, checks=checks)


def review():
    for key, module in MODULES.items():
        doc = load(key)
        rows = {k: r["data"] for k, r in doc["results"].items() if k != "tests"}
        if set(rows) != set(module.PARTS):
            raise ArithmeticError("missing comparison")
        same({}, doc["flags"], key)
        same(doc["audit"][KEYS[key]], module.review(rows), key)
    old = load("previous")
    same(old["audit"]["comparison"], reverse.review({k: r["data"] for k, r in old["results"].items()
                                                    if k != "tests"}), "previous")
    summary = {}
    for key in ("forward", "reverse"):
        data = load("cap")["results"][key+"-12"]["data"]
        summary[key] = {field: sum(p[field] for p in data)/(4*cap.UNIT)
                        for field in ("changed", "steps")}
    return summary


if __name__ == "__main__":
    names = sys.argv[1:] or list(SPLITS)
    if any(n not in SPLITS for n in names):
        raise SystemExit("use one or more of " + ", ".join(SPLITS))
    print(review())
    for part in JOBS:
        if part.split("-")[0] in names:
            print(part, len(replay(part)["cases"]), flush=True)
    same((HERE/"feedback.svg").read_text(), figure.render(), "figure")
