"""Measure the duration effect at fixed probabilities on every retained condition."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import bridge_full as f, causal_transfer as tx
from .data import save, sha
from .g_return import jsonable

ROOT = f.ROOT
source = tx.ROOT / "confirm.json"


def cases():
    r = {}
    for name, t in f.c.read(source)["tests"].items():
        if not name.startswith("pulse/"):
            continue
        if any(17257 <= i < 70989 and i not in tx.p.events() for i, w in t["mix"]):
            raise ValueError("Untimed path")
        for width in tx.p.WIDTHS:
            r[f'{name.split("/")[1]}/{width}'] = t
    return r


def study():
    archive = tx.Archive()
    offsets = tx.snap.read(tx.ROOT / "bounds.json")["names"]
    assert len(offsets) == 12
    data = {w: archive.panel(i) for i, w in enumerate(tx.p.WIDTHS)}
    r = cases()
    out = dict(
        code=sha(__file__),
        source=sha(source),
        dense=archive.files,
        inputs={},
        checks={},
        tests={},
    )
    for key in "LH":
        old = ROOT / f"full-{key}.json"
        out["inputs"][key] = sha(old)
        d = f.detector(key, {})
        checks, tests = f.score(d, r)
        out["checks"][key] = checks
        for tag, v in tests.items():
            name, x = tag.split("/")
            if name == x:
                a = f.c.read(old)["tests"][f"pulse/{name}/merged/1718"]
                np.testing.assert_allclose(
                    a["counts"], v["counts"], rtol=0.0, atol=1.0e-10
                )
            out["tests"].setdefault(tag, {})[key] = v
    for tag, t in r.items():
        name, x = tag.split("/")
        u = out["tests"][tag]
        y = archive.score(data[float(x)], t["mix"], t["level"], False)
        n = y["total"] + sum(y["scores"][k]["merged"] for k in offsets)
        if name == x and n != 1718:
            raise ArithmeticError("Changed original result")
        u.update(
            original=n,
            passed=y["passed"],
            offsets={k: y["scores"][k]["missed"] for k in offsets},
        )
        for letter, key in f.c.KEYS.items():
            u[letter] = y["scores"][key]
        print(
            tag,
            n,
            *[u[k]["merged"] for k in "LABH"],
            u["H"]["prediction"][96],
            u["H"]["missed"],
            flush=True,
        )
    save(ROOT / "widths.json", jsonable(out))


if __name__ == "__main__":
    study()
