"""Dense detector transfer of the five 1,718-condition examples, with no new fit."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from . import causal_bounds as cb
from .data import save, sha
from .g_return import jsonable

tx, p, ROOT = cb.tx, cb.p, cb.ROOT
fr, st, snap = tx.fr, tx.st, tx.snap


def study():
    bounds = snap.read(ROOT / "bounds.json")
    tests = {k: v for k, v in bounds["tests"].items() if k.endswith("/merged/1718")}
    ids = {i for t in tests.values() for i, w in t["trial"]}
    arch = tx.Archive()
    if not ids.issubset(arch.index):
        raise ValueError("Additional paths require a fresh dense replay")
    other = sorted(set(arch.offsets) - set(bounds["names"]))
    out = dict(
        code=sha(__file__),
        source=sha(ROOT / "bounds.json"),
        dense=arch.files,
        transfer=other,
        tests={},
    )
    for k, test in tests.items():
        width = float(k.split("/")[1])
        # The stationary full fit may use point events outside the pulse audit.
        if width and any(
            17257 <= i < 70989 and i not in arch.point for i, w in test["trial"]
        ):
            raise ValueError("Untimed path")
        data = arch.panel(p.WIDTHS.index(width))
        r = arch.score(data, test["trial"], test["level"], False)
        if r["total"] != 950 or any(
            r["scores"][name]["merged"] != 64 for name in bounds["names"]
        ):
            raise ArithmeticError("Lost constraint")
        r["transfer"] = dict(
            total=sum(r["scores"][name]["merged"] for name in other),
            full=[name for name in other if r["scores"][name]["merged"] == 64],
        )
        out["tests"][k] = r
        print(k, r["transfer"], r["wide"], flush=True)
        save(ROOT / "confirm.json", jsonable(out))


if __name__ == "__main__":
    study()
