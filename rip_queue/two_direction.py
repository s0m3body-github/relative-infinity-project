"""Can every offset pair favor the same direction, by arbitrary amounts?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import two_geometry as geo, two_joint as tj, packet_exact as pe
from .data import save, sha
from .g_return import jsonable


def one_way(old, sign):
    if sign not in (-1, 1):
        raise ValueError("Choose shorter or longer")
    half = geo.mirrors(old, 0.0)
    singles = np.flatnonzero([np.sign(t[-1]) == sign for t in old])
    return np.column_stack((half, np.eye(len(old))[:, singles]))


def study(root=tj.ROOT):
    data, _ = tj.inputs(root, [*tj.tc.pc.KEYS, "spin"])
    old, _ = tj.joint.original()
    out = dict(code=sha(__file__), source=sha(root / "controls/manifest.json"), tests={})
    for tag, outer in [("primary", None), ("outer", tj.pf.envelopes())]:
        data = {k: v[:2] for k, v in data.items()}
        labels, a, b = tj.system(data, outer)
        keep = np.char.find(labels, "/105:") < 0
        for direction, sign in [("short", -1), ("long", 1)]:
            groups = one_way(old, sign)
            key = tag + "-" + direction
            r = tj.pl.solve(labels[keep], a[keep], b[keep], data, groups)
            t = r.get("minimum", r)
            r["exact"] = pe.verify(
                {k: v[:2] for k, v in data.items()}, t["dual"], groups=groups, outer=outer
            )
            s = r["exact"].get("minimum_lower")
            if s is not None and s < 1.25:
                level = (s + 1.25) / 2
                x = tj.grouped(a + b[:, None] * level, groups)
                check = tj.scan.game(labels, x)
                if check["lower"] <= 0:
                    raise ArithmeticError("No interior trial at this level")
                r["example"] = dict(level=level, mix=tj.joint.lift(check["trial"], groups))
            print(key, s, r["exact"]["columns"], flush=True)
            out["tests"][key] = r
            save(root / "direction.json", jsonable(out))
        del a


if __name__ == "__main__":
    study()
