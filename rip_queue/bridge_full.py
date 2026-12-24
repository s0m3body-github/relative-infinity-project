"""Fresh returns on the two complete targets with original probabilities and strengths."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
from types import SimpleNamespace
import numpy as np
from . import bridge_totals as t, bridge_library as lib
from .data import save, sha
from .g_return import jsonable

m, c, cs, ROOT = t.m, t.c, t.cs, t.ROOT


def wavefile(k, j):
    if k not in "LH" or j not in range(1, 17):
        raise ValueError("Unexpected sector")
    return ROOT / ("waves" if j in c.JS else "returns") / f"{k}-{j}.npz"


def detector(k, metadata):
    source = {}
    bg = t.fresh(k, source)
    inputs = source[k]
    packets = {}
    errors = {}
    for j in range(1, 17):
        file = wavefile(k, j)
        q = packets[j] = c.w.read(file, k, j)
        base = c.packet(k, j)
        np.testing.assert_array_equal(q["labels"], base["labels"])
        np.testing.assert_allclose(
            q["orbitals"], base["orbitals"], rtol=0.0, atol=2.0e-10
        )
        err = float(np.max(abs(base["start"] - q["start"])))
        if err > 1.0e-7:
            raise ArithmeticError("Different incident solutions")
        errors[str(j)] = dict(error=err, defect=max(q["defects"]), file=sha(file))
        bg.run["partials"]["54.4"][str(j)]["columns"] = t.columns(q, j)
    d = cs.fr.fa.Direct(bg.n, 54.4, packets, SimpleNamespace(det=bg.det), bg.run)
    metadata.update(inputs=inputs, paired=errors, background_change=d.total - bg.total)
    return d


def score(d, cases):
    cat = cs.lib.entries()
    timed = set(cs.p.events())
    reader = cs.p.cf.Reader(d.packets, d)
    checks = dict(flux=0.0, remaining=0.0, integral=0.0, stationary=0.0)
    keep = {}
    out = {}
    base, tail = cs.baseline(d)
    for name, r in cases.items():
        obs = np.zeros((106, 2))
        y = base.copy()
        for i, b in r["mix"]:
            w = float(name.split("/")[1]) if i in timed else 0.0
            if (i, w) not in keep:
                if w:
                    model = cs.p.cf.Event(d.packets, *cat[i])
                    z, info = model.pulse(w)
                    rel = {j: np.zeros_like(v[0].real) for j, v in z.items()}
                    a = reader.counts(z)[0]
                    checks["remaining"] = max(checks["remaining"], info["remaining"])
                    mono = reader.counts(model.dc)[0]
                    direct = d.counts(*cs.fr.scatter(d.packets, cat[i]))
                    checks["stationary"] = max(
                        checks["stationary"], np.max(abs(mono - direct))
                    )
                else:
                    z, rel = cs.fr.scatter(d.packets, cat[i])
                    a = d.counts(z, rel)
                for j, v in z.items():
                    norm = (abs(v + d.packets[j]["start"]) ** 2).sum(axis=2).mean(
                        axis=0
                    ) + rel[j].sum(axis=1)
                    checks["flux"] = max(checks["flux"], max(abs(norm - 1)))
                keep[i, w] = (a, cs.correction(d, z, rel))
            a, change = keep[i, w]
            obs += b * a
            y += b * change
        q = y.sum(axis=(1, 2, 3)) + tail
        checks["integral"] = max(checks["integral"], abs(obs[105, 0] - q[-1]))
        r = cs.st.h.read(obs)
        r.update(
            partial=y[-1].sum(axis=(1, 2)),
            orders=q,
            components=y[-1].sum(axis=(0, 2)),
            spin=y[-1].sum(axis=(0, 1)),
        )
        out[name] = r
    if max(checks.values()) > 1.0e-8:
        raise ArithmeticError(checks)
    return checks, out


def study(k):
    src = cs.ROOT / "confirm.json"
    cases = c.read(src)["tests"]
    result = dict(code=sha(__file__), source=sha(src), key=k)
    d = detector(k, result)
    result["checks"], result["tests"] = score(d, cases)
    result["background"] = t.measure(d)
    for name, r in result["tests"].items():
        print(k, name, r["merged"], r["absolute"]["value"], r["missed"], flush=True)
    save(ROOT / f"full-{k}.json", jsonable(result))


if __name__ == "__main__":
    for key in sys.argv[1:] or ("L", "H"):
        study(key)
