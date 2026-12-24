"""Sector-only refinement, matched continuum windows and direct return diagnostics."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import transit_basis as tb
from . import transit_rule as tr
from . import geometry_inputs as gi
from .data import save, sha
from .g_return import jsonable

ROOT = tr.gp.ROOT.parent / "hydrogen-geometry-sector.json"
RECORD = json.loads(ROOT.read_bytes())["tests"]["36"]
ARGS = RECORD["spec"]
WEIGHT = RECORD["weight"]
SHAPE = tr.rp.SHAPES[ARGS[0]]
LENGTH = SHAPE.radius * np.pi * (1 + ARGS[-1])
J = 13
WINDOWS = ((0.0, 0.1), (0.1, 0.2), (0.2, 0.4), (0.4, 1.0), (1.0, np.inf))


def inside(e, lo, hi):
    return (e > 0) & (e >= lo) & (e < hi)


def sector(w):
    if (int(w["j"]), tr.rp.LAWS[ARGS[1]]) != (J, (1, 1, 1, 1, 2, 2)):
        raise ValueError("Specific to the directional J=13 triplet")
    p, sign = tr.rp.channels(w, J)
    b = w["start"][1]
    eps = w["orbitals"][w["labels"][:, 0], 2]
    ell = w["orbitals"][w["labels"][:, 0], 0]
    cells = tr.binwidth(w["orbitals"])[w["labels"][:, 0]]
    power = abs(w["outgoing"][1] @ tr.gp.ds.es.port(SHAPE, J)) ** 2
    u = sign * np.sqrt(power / power.sum())
    load = ARGS[2] * power / 8
    phase = LENGTH * p
    a = load / (2 + load)
    r = 1 / (1 + load)
    t = np.sqrt(load * (2 + load)) * r
    v = np.eye(len(p)) - 2 * np.outer(u, u)
    q, z = tr.factors(p, eps, cells, LENGTH, tr.width(SHAPE), tr.RULES)
    change, rel = tr.solve(b, a, phase + z + np.pi / 2, u, q)
    ref = gi.gd.fa.scatter({J: w}, *ARGS)[0][J][0, 1]
    np.testing.assert_allclose(change[0], ref, rtol=0.0, atol=2e-10)
    windows = {}
    sidx = np.flatnonzero(w["labels"][:, 0] == w["visible"][1]).item()
    polar = w["labels"][:, 0] == w["visible"][2]
    tests = {}
    worst = 0.0
    replay = 0.0
    for i, k in enumerate(tr.RULES):
        d = q[i] * np.exp(1j * (phase + z[i]))
        loop = -d[:, None] * v * d[None, :]
        mat = np.eye(len(p)) - r[:, None] * loop
        near = np.linalg.solve(mat, t * b)
        far = v @ (d * near)
        delta = (r - 1) * b - t * (loop @ near)
        release = (1 - q[i] ** 2) * (abs(near) ** 2 + abs(far) ** 2)
        replay = max(replay, abs(change[i] - delta).max(), abs(rel[i] - release).max())
        flux = abs(b + delta) ** 2 + release
        worst = max(worst, abs(flux.sum() - 1))
        left, s, vh = np.linalg.svd(mat)
        strength = abs(vh[-1]) ** 2
        m = strength.argmax()
        tests[k] = dict(
            minimum=s[-1],
            next=s[-2],
            norm=s[0],
            peak_label=w["labels"][m],
            peak_energy=eps[m],
            fraction=strength[m],
            two_s=[delta[sidx].real, delta[sidx].imag],
            s_flux=flux[sidx],
            p_flux=flux[polar].sum(),
            released=release.sum(),
            window_share=strength[inside(eps, 0.1, 0.2) & (ell == 1)].sum(),
        )
        if i == 0:
            for lo, hi in WINDOWS:
                pick = inside(eps, lo, hi)
                windows[str(lo)] = dict(
                    count=int(pick.sum()),
                    p_levels=np.unique(eps[pick & (ell == 1)]),
                    all_share=strength[pick].sum(),
                    p_share=strength[pick & (ell == 1)].sum(),
                    flux=flux[pick].sum(),
                    port_power=power[pick].sum(),
                )
            # Intervene on phase only for every open member of one matched interval.
            mask = inside(eps, 0.1, 0.2) & (ell == 1)
            offset = (tb.ENERGIES[1] - tb.ENERGIES[0]) / tr.gp.ds.es.HARTREE
            if float(w["energy"]) == tb.ENERGIES[0]:
                K = float(w["energy"]) / tr.gp.ds.es.HARTREE + w["orbitals"][0, 2] - eps
                plus = tr.rp.kp.momentum(K + offset)
                for name, pick in [
                    ("p-window", mask),
                    ("rest", ~mask),
                    ("all", np.ones_like(mask)),
                ]:
                    new = tr.rp.return_delta(
                        b,
                        a,
                        phase + np.pi / 2 + LENGTH * np.where(pick, plus - p, 0.0),
                        u,
                    )
                    tests[k][name] = [new[sidx].real, new[sidx].imag]
            np.testing.assert_allclose(
                s[-1], gi.spectrum(w, J, ARGS)["smallest"], atol=1e-12, rtol=0.0
            )
    if worst >= 1e-8 or replay >= 2e-8:
        raise ArithmeticError("Failed sector comparison")
    return dict(
        windows=windows,
        tests=tests,
        defect=worst,
        replay=replay,
        levels=w["orbitals"],
        size=len(p),
    )


def study(beam, refine, out):
    info = dict(
        code=sha(__file__),
        law=sha(tr.__file__),
        sectors=sha(ROOT),
        worker=sha(tb.__file__),
        tests={},
        pending=[],
    )
    for n, key in [(34, "base"), (36, "base"), *tb.CHANGES]:
        files = [
            (
                beam / tb.approach.name(n, e, J)
                if key == "base"
                else tb.path(refine, n, key, e, J)
            )
            for e in tb.ENERGIES
        ]
        label = f"{n}-{key}"
        if not all(p.is_file() for p in files):
            info["pending"].append(label)
            continue
        data = []
        for e, path in zip(tb.ENERGIES, files, strict=True):
            with np.load(path, allow_pickle=False) as rec:
                w = dict(rec)
            if int(w["n"]) != n or float(w["energy"]) != e:
                raise ValueError("Wrong wave")
            cfg = tb.config(n, key)
            np.testing.assert_array_equal(
                np.bincount(w["orbitals"][:, 0].astype(int)), cfg.counts
            )
            if key != "base" and (
                str(w["code"]) != sha(tb.__file__)
                or str(w["approach"]) != sha(tb.approach.__file__)
                or not float(w["defect"]) < 1e-7
            ):
                raise ValueError("Stale refinement")
            data.append(dict(source=sha(path), energy=e, **sector(w)))

        def drift(k):
            return np.linalg.norm(np.subtract(*[d["tests"][k]["two_s"] for d in data]))

        v = data[0]["tests"]["coherent"]
        shifts = {
            k: np.linalg.norm(np.subtract(v[k], v["two_s"]))
            for k in ("p-window", "rest", "all")
        }
        info["tests"][label] = dict(
            data=data, drift={k: drift(k) for k in tr.RULES}, shifts=shifts
        )
        print(
            label,
            v["minimum"],
            v["window_share"],
            drift("coherent"),
            shifts,
            flush=True,
        )
    save(out, jsonable(info))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("beam", "refine", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
