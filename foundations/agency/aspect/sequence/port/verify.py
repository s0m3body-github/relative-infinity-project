"""Replay the released calculations with the Python standard library."""
from pathlib import Path
import json
import sys
from . import wire, calendar, limit, reverse, backward, challenge, figure
from ..verify import same

HERE = Path(__file__).parent
MODULES = dict(wire=wire, calendar=calendar, limit=limit, reverse=reverse, challenge=challenge)
SPLITS = dict(wire=3, calendar=6, limit=5, reverse=12, challenge=5)
JOBS = [f"{name}-{j}" for name, count in SPLITS.items() for j in range(count)]


def replay(job):
    name, ix = job.split("-")
    parts = MODULES[name].PARTS[int(ix)::SPLITS[name]]
    table = json.loads((HERE/(name+".json")).read_text())
    same({}, table["flags"], name)
    for part in parts:
        d = MODULES[name].trial(part)
        same(table["results"][part]["data"], d, name+"/"+part)
        if name == "reverse":
            size, n, phase = map(int, part.split("-"))
            order = reverse.reverse_order(n, size)
            backward.check(tuple(int(j == phase) for j in order), n, d)
    return dict(name=name, cases=parts)


def review():
    for key, module in MODULES.items():
        doc = json.loads((HERE/(key+".json")).read_text())
        rows = {k: r["data"] for k, r in doc["results"].items() if k != "tests"}
        if set(rows) != set(module.PARTS):
            raise ArithmeticError("missing comparison")
        if key == "limit":
            same(doc["audit"]["ceiling"], limit.review(rows), "regular")
        if key == "reverse":
            same(doc["audit"]["comparison"], reverse.review(rows), "reversal")
        if key == "calendar":
            same(doc["audit"]["schedules"], sum(r["calendars"] for r in rows.values() if "calendars" in r), key)
        if key == "wire":
            same(doc["audit"]["schedules"], sum(k["searched"] for row in rows.values()
                                                for k in row.get("budgets", {}).values()), key)
        if key == "challenge":
            for q in ("delay", "late"):
                same(rows["immediate"], rows[q], q)


if __name__ == "__main__":
    names = sys.argv[1:] or list(MODULES)
    if any(n not in MODULES for n in names):
        raise SystemExit("use one or more of " + ", ".join(MODULES))
    review()
    for part in JOBS:
        if part.split("-")[0] in names:
            print(part, len(replay(part)["cases"]), flush=True)
    if (HERE/"timing.svg").exists():
        same((HERE/"timing.svg").read_text(), figure.render(), "timing figure")
