"""Exact check of the conditional lower bound, using the original 40-degree detector."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import numpy as np
from . import g_integer as check, g_isolate
from .data import save, sha
from .g_return import jsonable

pe, g, ROOT = check.pe, check.g, check.ROOT
FLOOR = 0.46860729


def hypothesis():
    # A hypothetical violation of the lower bound. Keep the experimental row intact.
    r = list(pe.st.h.km.ROWS)
    r[61] = dict(r[61], upper=FLOOR)
    return r


def study():
    data, l, a, b, meta = g.setup("full", g.cb.tx.Archive())
    del a
    path = ROOT / "isolate.json"
    d = g.tab.rec.read(path)
    if d["files"] != meta["files"]:
        raise ValueError("Changed inputs")
    t = d["tests"]["H4-40"]
    keep = g_isolate.keep(l, "H4-40")
    if list(l[keep]) != t["labels"]:
        raise ArithmeticError("Wrong omission")
    permitted = set(l[keep & (np.char.find(l, "/105:") < 0)])
    dual = d["ratio"]["dual"]
    if len(permitted) != 4054 or any(k not in permitted for k, w in dual):
        raise ArithmeticError("Leakage into proof")
    y, h = data["atom-H4"]
    if min(y[:, 61, 1]) <= 0:
        raise ValueError("Invalid denominator")
    data["test-ratio"] = (y, h, hypothesis())
    proof = check.witness(data, dual + [("test-ratio/61:upper", 1.0)])
    if Fraction(proof["maximum"]) >= 0:
        raise ArithmeticError("No exact bound")
    strict = check.feasible(data, t)
    w = pe.integer(np.array([mass for i, mass in t["trial"]]))
    n, m = w @ pe.integer(y[[i for i, mass in t["trial"]], 61])
    ratio = Fraction(n, m)
    if ratio <= Fraction(FLOOR):
        raise ArithmeticError("Missing predicted failure")
    out = dict(
        code=sha(__file__),
        source=sha(path),
        bound=FLOOR,
        proof=proof,
        strict=strict,
        ratio=str(ratio),
        prediction=float(ratio),
        required=pe.st.h.km.ROWS[61],
    )
    save(ROOT / "ratio.json", jsonable(out))
    print(
        proof["columns"],
        proof["terms"],
        float(Fraction(proof["maximum"])),
        float(ratio),
        flush=True,
    )


if __name__ == "__main__":
    study()
