"""Recompute the two retrospective fits through all six full detectors."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import radial_detector as r
from .data import save, sha
from .g_return import jsonable

ROOT = r.ROOT


def trial(t):
    ids, m = zip(*t["trial"])
    if len(set(ids)) != len(ids) or min(m) <= 0 or abs(sum(m) - 1) > 1.0e-10:
        raise ValueError("Invalid trial")
    return dict(mix=[(i, x / sum(m)) for i, x in zip(ids, m)], level=t["level"])


def study():
    path = ROOT / "native.json"
    frozen = r.rec.read(path)["tests"]
    old = r.rec.read(ROOT / "replacement.json")["tests"]["seven/1718/merged"]
    cases = {key + "/0.0": trial(t) for key, t in frozen.items()}
    tests = {}
    error = 0.0
    for k in "AH":
        for n in (0, 4, 7):
            atom = r.assemble(k, n)
            full = tests[k + str(n)] = r.p.predict(atom, cases)
            label = "atom-" + k + ("" if n == 0 else str(n))
            for key, case in full["tests"].items():
                tag = key.split("/")[0]
                z = case["third"]["prediction"]
                if tag == "converted":
                    error = max(
                        error,
                        np.max(
                            abs(
                                np.array(old["scores"][label]["counts"])
                                - case["counts"]
                            )
                        ),
                        np.max(abs(np.array(z) - old["third"][label]["prediction"])),
                    )
                if n != 4:
                    error = max(error, abs(z[17] - frozen[tag]["native"][label]["y"]))
                    if case["missed"] or case["third"]["adjusted"]["missed"]:
                        raise ArithmeticError("Wrong detector")
                print(
                    k, n, tag, case["missed"], case["prediction"][61], z[17], flush=True
                )
    if error > 1.0e-9:
        raise ArithmeticError("Reconstruction")
    save(
        ROOT / "direct.json",
        jsonable(dict(code=sha(__file__), native=sha(path), error=error, tests=tests)),
    )


if __name__ == "__main__":
    study()
