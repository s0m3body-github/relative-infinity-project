"""Full, unmodified angular backgrounds on the four target descriptions."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import bridge_masks as m
from .data import save, sha
from .g_return import jsonable

c, cs, ROOT = m.c, m.cs, m.ROOT
gen = c.w.a.generate


def columns(z, j):
    target = list(z["visible"])
    cols = []
    for k, (a, l) in enumerate(z["labels"]):
        if a not in target:
            continue
        v = target.index(a)
        col = z["start"][:, k] - int(v == 0)
        cols.append(
            [
                v,
                int(l),
                *[[float(x.real), float(x.imag)] for x in col],
                float(z["born"][k].imag),
            ]
        )
    if len(cols) != (4 if j else 3):
        raise ValueError("Missing channel")
    return cols


def fresh(k, source):
    cfg = c.w.config(k)
    gen.initialize(cfg)
    info = gen.low_target(max(cfg.inner, cfg.bound_radius))
    rows = {}
    files = {}
    methods = {}
    for j in range(113):
        file = c.path(k, j)
        z = c.packet(k, j)
        visible = list(z["visible"])
        np.testing.assert_array_equal(visible, gen.LOW)
        np.testing.assert_allclose(
            z["orbitals"], info["spectrum"], rtol=0.0, atol=2.0e-10
        )
        channels = c.w.a.scattering.channel_list(gen.TARGET, j)
        limit = gen.TARGET[0].energy + c.w.E / c.w.a.readout.HARTREE_EV
        opened = [(i, l) for i, l in channels if gen.TARGET[i].energy < limit]
        np.testing.assert_array_equal(z["labels"], opened)
        rows[str(j)] = dict(columns=columns(z, j))
        solver = list(z["methods"]) if "methods" in z else ["direct probes"] * 2
        if (j > 32) != all(v == "no-exchange" for v in solver):
            raise ArithmeticError("Exchange policy")
        methods[str(j)] = dict(
            solver=solver, open=len(opened), defect=max(z["defects"])
        )
        files[file.name] = sha(file)
    raw = dict(
        settings=dict(lmax=112, inner=cfg.inner), target=info, partials={"54.4": rows}
    )
    n = 34 if k == "L" else 36
    original = m.tp.gp.fm.rb.ks.law
    d = cs.fr.fa.Direct(
        n, 54.4, {}, original.inv.beam(original.donors.INPUT, str(n), 16), raw
    )
    source[k] = dict(
        files=files, methods=methods, counts=cfg.counts, energies=info["energies"]
    )
    return d


def measure(d):
    base, tail = cs.baseline(d)
    zero = {j: np.zeros_like(x["start"])[None] for j, x in d.packets.items()}
    y = d.counts(zero, {j: v[0].real for j, v in zero.items()})
    score = cs.st.h.read(y)
    if abs(score["prediction"][105] - d.total[-1]) > 1.0e-10:
        raise ArithmeticError("Wrong integral")
    return dict(
        q=d.total,
        tail=tail,
        spin=base[-1, :, 0, :],
        partial=base[-1, :, 0, :].sum(axis=1),
        score=score,
    )


def study(keys):
    result = dict(code=sha(__file__), inputs={}, tests={}, reference=cs.st.h.km.ROWS)
    for k in keys:
        if k in c.KEYS:
            d = m.detector(c.KEYS[k])
            result["inputs"][k] = dict(
                file=sha(cs.st.ROOT / "brain" / f"{c.KEYS[k]}-54.4.json")
            )
        else:
            d = fresh(k, result["inputs"])
        r = measure(d)
        if k in c.KEYS:
            frozen = c.read(ROOT / f"switch-{k}.json")["tests"]["background"][0]
            np.testing.assert_allclose(
                r["score"]["counts"], frozen["counts"], rtol=0.0, atol=1.0e-10
            )
        result["tests"][k] = r
        print(k, r["q"], r["score"]["merged"], r["score"]["absolute"], flush=True)
    if set(keys) == set("LABH"):
        results = result["tests"]
        result["effects"] = {
            k: c.effects({key: func(r) for key, r in results.items()})
            for k, func in {
                "total": lambda r: r["q"][-1],
                "middle": lambda r: sum(r["partial"][4:10]),
                "wave": lambda r: r["partial"],
                "spin": lambda r: r["spin"].sum(axis=0),
                "detectors": lambda r: np.array(r["score"]["prediction"]),
            }.items()
        }
        print(result["effects"]["total"], result["effects"]["middle"])
        save(ROOT / "totals.json", jsonable(result))
    else:
        save(ROOT / "first-totals.json", jsonable(result))


if __name__ == "__main__":
    study(sys.argv[1] if len(sys.argv) > 1 else "LABH")
