"""Evaluate every stationary entry on a changed group of six partial waves."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from copy import deepcopy
from types import SimpleNamespace
import sys
import numpy as np
from . import bridge_masks as m, causal_offsets as off
from .data import save, sha
from .g_return import jsonable

ROOT = m.ROOT


def substitute(case):
    d = case.d
    run = deepcopy(d.run)
    waves = dict(d.packets)
    for j, w in case.alt.items():
        waves[j] = w
        ix = list(map(tuple, w["labels"]))
        for col in run["partials"]["54.4"][str(j)]["columns"]:
            a, l = col[:2]
            k = ix.index((w["visible"][a], l))
            if abs(w["born"][k].imag - col[-1]) > 1.0e-8:
                raise ArithmeticError("Changed Born correction")
            col[2:4] = [
                [float(z.real), float(z.imag)] for z in w["start"][:, k] - int(a == 0)
            ]
    return off.fr.fa.Direct(d.n, d.e, waves, SimpleNamespace(det=d.det), run)


def study(key):
    case = m.Switch(key, {"A": "L", "B": "H"}[key])
    d = substitute(case)
    cat = off.fr.catalog()
    check = ROOT / f"switch-{key}.json"
    expected = m.c.read(check)
    stack = [
        np.stack([d.counts(*off.fr.scatter(d.packets, event)) for event in cat[:159]])
    ]
    balance = 0.0
    for group, spec, factory in off.batches(cat):
        if factory is None:
            r = off.st.evaluate(d, spec, coupled=group == "supply")
        else:
            r = off.tj.tp.evaluate(d, spec, factory=factory)
        balance = max(balance, r["defect"])
        stack.append(r["counts"])
    y = np.concatenate(stack)
    if len(y) != 182069 or not np.isfinite(y).all() or np.min(y[:, :, 1]) <= 0:
        raise ValueError("Invalid trial panel")
    known = {i for name, t in case.cases.items() for i, mass in t["mix"]}
    errors = []
    for i in sorted(known):
        errors.append(np.max(abs(y[i] - case.count(i, 0.0, d.packets, m.active(63)))))
    for name, r in case.cases.items():
        if float(name.split("/")[1]):
            continue
        obs = sum(mass * y[i] for i, mass in r["mix"])
        errors.append(
            np.max(abs(obs - np.array(expected["tests"][name][63]["counts"])))
        )
    if max(errors) > 1.0e-9:
        raise ArithmeticError("Different six-wave replay")
    file = ROOT / f"change-{key}.npy"
    np.save(file, y)
    result = dict(
        code=sha(__file__),
        source=sha(check),
        data=sha(file),
        checked=len(known),
        error=max(errors),
        balance=balance,
    )
    print(key, result, flush=True)
    save(file.with_suffix(".json"), jsonable(result))


if __name__ == "__main__":
    for key in sys.argv[1:] or ("A", "B"):
        study(key)
