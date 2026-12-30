"""Portable replay of the order studies and both previous wire controls."""
import json
from pathlib import Path
import sys

from . import orbit, degree, probe, mix, window, learn, audit, figure
from ..finite import noise, blind
from ..verify import same

HERE = Path(__file__).parent
NEW = dict(orbit=orbit, degree=degree, probe=probe, mix=mix, window=window, learn=learn)
MODULES = dict(NEW, noise=noise, blind=blind)
SPLITS = dict(orbit=12, degree=4, probe=14, mix=10, window=5, learn=6, noise=4, blind=4)
JOBS = [f"{name}-{j}" for name, count in SPLITS.items() for j in range(count)]
KEYS = dict(orbit="scores", noise="grid", blind="check")


def load(name):
    folder = HERE if name in NEW else HERE.parent/"finite"
    return json.loads((folder/(name+".json")).read_text())


def replay(job):
    name, ix = job.split("-")
    mod = MODULES[name]
    parts = mod.PARTS[int(ix)::SPLITS[name]]
    table = load(name)
    for part in parts:
        same(table["results"][part], dict(flags=[], data=mod.trial(part)), name+"/"+part)
    return dict(name=name, cases=parts)


def review():
    for key, module in MODULES.items():
        doc = load(key)
        rows = {k: r["data"] for k, r in doc["results"].items() if k != "tests"}
        if set(rows) != set(module.PARTS):
            raise ArithmeticError("missing comparison")
        same({}, doc["flags"], key)
        same([], doc["audit"]["flags"], key)
        same(doc["audit"][KEYS.get(key, "comparison")], module.review(rows), key)
    return audit.check(load("mix")["results"]["any-32"]["data"])


def chart():
    return figure.render({k: row["data"] for k, row in load("learn")["results"].items() if k != "tests"})


if __name__ == "__main__":
    names = sys.argv[1:] or list(MODULES)
    if any(n not in MODULES for n in names):
        raise SystemExit("use one or more of " + ", ".join(MODULES))
    for job in JOBS:
        if job.split("-")[0] in names:
            print(job, len(replay(job)["cases"]), flush=True)
    result = review()
    same(json.loads((HERE/"audit.json").read_text()), result, "support")
    same((HERE/"ordering.svg").read_text(), chart(), "figure")
    print(result)
