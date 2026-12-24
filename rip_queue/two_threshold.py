"""Bracket a necessary longer-path probability and give a common feasible value."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from . import two_preference as pref
from .data import save, sha
from .g_return import jsonable

tj = pref.tj


def study(root=tj.ROOT):
    data, _ = tj.inputs(root, [*tj.tc.pc.KEYS, "spin"])
    old, _ = tj.joint.original()
    labels, a, b = tj.system(data)
    out = dict(code=sha(__file__), source=sha(pref.__file__), tests={})
    for name in ("merged", "williams"):
        pref.replace(labels, a, data, name)
        results = out["tests"][name] = {}

        def test(lo, hi):
            key = str((lo, hi))
            if key not in results:
                g = pref.groups(old, lo, hi)
                r = pref.optimize(labels, tj.grouped(a, g), b)
                if "mix" in r:
                    r["mix"] = tj.joint.lift(r["mix"], g)
                else:
                    r["proof"] = pref.verify(data, r["dual"], g, name)
                results[key] = r
                save(root / "threshold.json", jsonable(out))
                print(name, key, r.get("level"), r.get("proof", {}).get("maximum"), flush=True)
            return "mix" in results[key]

        if not test(1., 1.) or test(0., 0.5):
            raise ArithmeticError("Unbracketed solution")
        # A failed fixed probability only rules out nearby values if both
        # endpoints are checked simultaneously. Search the lower interval first.
        def bracket(lo, hi):
            if not test(lo, hi):
                return None
            if hi - lo <= 1 / 256:
                test(hi, hi)
                return lo, hi
            mid = (lo + hi) / 2
            return bracket(lo, mid) or bracket(mid, hi)

        lo, hi = bracket(0.5, 1.0)
        while not test(hi, hi) and hi < 1:
            hi += 1/256
        results["enclosure"] = (lo, hi)
        save(root / "threshold.json", jsonable(out))
        print("enclosure", name, lo, hi, flush=True)


if __name__ == "__main__":
    study()
