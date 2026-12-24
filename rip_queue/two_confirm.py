"""Dense confirmation of the common probability examples at both optical cuts."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
from . import two_replay as tr
from .data import save, sha
from .g_return import jsonable

tj = tr.tj


def study(root=tj.ROOT):
    data, start = tj.inputs(root, [*tj.KEYS, "spin-alt"])
    tests = json.loads((root / "threshold.json").read_bytes())["tests"]
    cases = {}
    old, _ = tj.joint.original()
    for name in ("merged", "williams"):
        p = tests[name]["enclosure"][1]
        t = tests[name][str((p, p))]
        w = {tuple(old[i]): v for i, v in t["mix"] if i < len(old)}
        for path, mass in w.items():
            offset = path[-1]
            if offset:
                other = w.get((*path[:-1], -offset), 0.0)
                if abs(mass / (mass + other) - (p if offset > 0 else 1 - p)) > 1e-12:
                    raise ArithmeticError("Inconsistent branch probabilities")
        cases[name] = t
    out = tr.replay(root, cases, data, start, {"threshold": sha(root / "threshold.json")})
    out["code"] = sha(__file__)
    out["solver"] = sha(tr.__file__)
    for name, result in out["tests"].items():
        if sum(result["passed"].values()) != 694:
            raise ArithmeticError("Incomplete transfer")
        result["long_probability"] = tests[name]["enclosure"][1]
        if name == "williams":
            for k in tj.scan.NAMES:
                if result["scores"][k]["absolute"]["support"] != "williams":
                    raise ArithmeticError("Inside the gap")
    save(root / "confirm.json", jsonable(out))


if __name__ == "__main__":
    study()
