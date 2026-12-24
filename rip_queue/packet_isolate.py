"""Which parts of the low energy controls constrain the shared calibration?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import packet_limit as pl, packet_controls as controls, packet_screen as scan
from .data import save, sha
from .g_return import jsonable


def study(root):
    data = pl.pt.library(root)
    labels, a, b = scan.build(data)
    rows = list(controls.extra(root))
    for name in controls.KEYS:
        data[name] = (np.load(root / "controls" / (name + ".npy"), mmap_mode="r"), None)
    labels += [key + s for key, _, _ in rows for s in (":lower", ":upper")]
    a = np.concatenate((a, np.array([col for k, u, v in rows for col in (u, v)])))
    b = np.r_[b, np.zeros(2 * len(rows))]
    labels = np.array(labels)
    low = np.char.find(labels, "-16.5/") >= 0
    michigan = np.char.find(labels, "-30/") >= 0
    signed = np.array(
        [
            flag and int(l.split("/")[1].split(":")[0]) < 21
            for l, flag in zip(labels, low)
        ]
    )
    lam = np.char.startswith(labels, "34-16.5/6:")
    original = ~low & ~michigan
    result = dict(
        code=sha(__file__), source=sha(root / "controls/manifest.json"), tests={}
    )
    for key, add in [
        ("60", lam),
        ("other", low & ~lam),
        ("phases", signed),
        ("yields", low & ~signed),
        ("michigan", michigan),
        ("all-but-60", michigan | (low & ~lam)),
    ]:
        use = (original | add) & (np.char.find(labels, "/105:") < 0)
        r = pl.solve(labels[use], a[use], b[use], data)
        result["tests"][key] = r["minimum"]
        print(
            key, r["minimum"]["certified_minimum"], r["minimum"]["estimate"], flush=True
        )
        save(root / "isolate.json", jsonable(result))


if __name__ == "__main__":
    study(scan.ROOT)
