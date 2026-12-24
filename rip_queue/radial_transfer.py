"""Withhold H4 throughout and test whether the original bounds allow H7."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import radial_replacement as u
from .data import save, sha
from .g_return import jsonable

r, ROOT = u.r, u.ROOT


def pick(names, complete):
    return np.array(
        [
            not x.startswith(("atom-H4/", "atom-A7/"))
            and "/105:" not in x
            and (
                complete or not x.startswith("atom-H7/") or x.startswith("atom-H7/61:")
            )
            for x in names
        ]
    )


if __name__ == "__main__":
    r.verify("transfer")
    data, l, a, q, seed = u.system()
    out = dict(code=sha(__file__), freeze=sha(ROOT / "transfer.sha256"), tests={})
    for key, all_rows, count in [("ratio", False, 1946), ("panel", True, 2028)]:
        mask = pick(l, all_rows)
        if mask.sum() != 2 * count:
            raise ValueError("Wrong rows")
        t = out["tests"][key] = u.fit(data, l[mask], a[mask], q[mask], seed)
        if "trial" in t:
            y = t["scores"]["atom-H7"]
            print(
                key,
                count,
                len(t["trial"]),
                t["level"],
                y["prediction"][61],
                y["missed"],
                flush=True,
            )
        else:
            print(key, count, t["exact"]["maximum"], flush=True)
        save(ROOT / "transfer.json", jsonable(out))
