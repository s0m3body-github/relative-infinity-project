"""Minimum weight of point interactions with an incident pole at p = 2."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
from . import finite_paths as paths, two_pole as pole
from .data import save, sha
from .g_return import jsonable

ROOT = paths.ROOT


def crosses(kind, args):
    if len(args) != 3 or not args[-1]:
        return False
    i, j, rate = args
    if kind == "two":
        return any(pole.crossing(i, j))
    if kind == "supply":
        pr = paths.tj.st.pr
        _, arc, sign, _, _ = pr.LAWS[j]
        return bool(arc and float(2 * pr.es.SHAPES[i].radius + sign / 2).is_integer())
    return False


def study():
    data, cat, ranges, docs = paths.fj.inputs()
    labels, a, b = paths.tj.system(data)
    paths.pref.replace(labels, a, data, "williams")
    source = ROOT / "williams/transfer.json"
    seed = [
        i
        for i, w in json.loads(source.read_bytes())["tests"]["williams/direct/both"][
            "mix"
        ]
    ]
    groups = {
        key: [i for i, (g, args) in enumerate(cat) if g == key and crosses(g, args)]
        for key in ["supply", "two"]
    }
    groups["either"] = groups["two"] + groups["supply"]
    groups["point"] = list(range(paths.fj.PREFIX, ranges["point"][1]))
    out = dict(code=sha(__file__), docs=docs, source=sha(source), tests={})
    for key in ("point", "either", "two", "supply"):
        t = paths.minimum(data, labels, a, b, seed, groups[key], "williams")
        t["count"] = len(groups[key])
        out["tests"][key] = t
        print(key, t["count"], t["lower"], t["estimate"], flush=True)
        save(ROOT / "crossing.json", jsonable(out))


if __name__ == "__main__":
    study()
