"""Fixed hydrogen mixtures after reviewing the absolute optical interval."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from fractions import Fraction
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from quantum.electron_current.collision_light.response.prompt_light import adjudication
from . import coherence_reserved as run, kinetic_mixture as km, third_debit as td
from .data import save, sha
from .g_return import jsonable

p = run.q.p
FINAL = Path("repo/continuity/hydrogen-coherence-final.json")
BASE = Path("build/brain-compute")
LIVE = BASE / "approach-b544bcd/final/live"
EXTRA = BASE / "finite-flight-1214/extra"


def solve(
    b,
    power,
    d,
    angular,
    rate,
    local,
    mode,
    negative,
    source=None,
    factor=None,
    rebuild=False,
):
    """Transport a port isometrically, or construct it again from the output powers."""
    u = np.sqrt(power / power.sum())
    if mode == 2:
        u *= angular
    load = rate / 8 * (power if local else np.full_like(power, power.sum()))
    if source is not None:
        x = np.asarray(factor)
        b, d = x * b[source], d[source]
        u = (abs(x) if rebuild else x) * u[source]
        load = load[source]
        if local and rebuild:
            load = load * x**2
    v = np.eye(len(b))
    if mode:
        v -= 2 * np.outer(u, u)
    z = (-1 if negative else 1) * d[:, None] * v * d[None, :]
    r = 1 / (1 + load)
    t = np.sqrt(load * (2 + load)) * r
    inside = np.linalg.solve(np.eye(len(b)) - r[:, None] * z, t * b)
    release = (1 - abs(d) ** 2) * (abs(inside) ** 2 + abs(v @ (d * inside)) ** 2)
    return (r - 1) * b - t * (z @ inside), release


def alternate(packets, spec, split, original):
    """Control the complete outgoing state, then test the original reconstruction."""
    i, law, rate, key, offset = spec
    shape = p.gp.rp.SHAPES[i]
    separate, local, arc, negative, mode, spin = p.gp.rp.LAWS[law]
    if not separate or mode == 3:
        raise ValueError("Unexpected phase rule")
    length = shape.radius * (np.pi if arc else 1) * (1 + offset)
    ds = p.ds
    sigma = np.sqrt(p.gp.variance(shape))
    alt, loss = {}, {}
    worst = balance = 0.0
    for j, w in packets.items():
        b = w["start"]
        idx, ell = w["labels"].T
        levels = w["orbitals"]
        e = levels[idx, 2]
        kin = float(w["energy"]) / ds.es.HARTREE + levels[0, 2] - e
        wave = np.sqrt(2 * kin + (kin / ds.es.C) ** 2)
        q = p.transfer(
            key, e, p.cells(levels)[idx], wave / (1 + kin / ds.es.C**2), length, sigma
        )
        d = q * np.exp(1j * length * wave)
        angular = (-1.0) ** ((levels[idx, 0] + ell - j) / 2)
        raw = w["outgoing"] @ ds.es.port(shape, j)
        source = np.arange(len(idx))
        if split:
            source = np.r_[source, np.flatnonzero(e > 0)]
            x = 1 / np.sqrt(np.bincount(source)[source])
        else:
            x = np.where(e > 0, -1.0, 1.0)
        delta = np.zeros_like(b)
        release = np.zeros_like(b.real)
        for s in (0, 1):
            power = abs(raw[s]) ** 2
            if power.sum() <= 1e-20 or not rate or not ds.es.SPINS[spin][s]:
                continue
            args = b[s], power, d, angular, rate, local, mode, negative
            a, h = solve(*args)
            worst = max(
                worst,
                max(abs(a - original[0][j][0, s])),
                max(abs(h - original[1][j][s])),
            )
            moved, released = solve(*args, source, x)
            worst = max(
                worst,
                max(abs(moved - x * a[source])),
                max(abs(released - x * x * h[source])),
            )
            y, r = solve(*args, source, x, True)
            balance = max(balance, abs((abs(x * b[s, source] + y) ** 2 + r).sum() - 1))
            # The detector reads bound channels, all in the original prefix.
            delta[s], release[s] = y[: len(idx)], r[: len(idx)]
        alt[j], loss[j] = delta[None], release
    if worst > 1e-8 or balance > 1e-8:
        raise ArithmeticError("Invalid change of coordinates or missing flux")
    return alt, loss, worst, balance


def constraints(counts, lo, hi):
    """Positive margins mean agreement. Never average precomputed ratios."""
    n, d = np.asarray(counts).T
    if not hi > lo or not np.all(np.isfinite(counts)) or min(d) <= 0:
        raise ValueError("Invalid input to ratio constraints")
    scale = (hi - lo) / 2 * np.mean(d)
    return (n - lo * d) / scale, (hi * d - n) / scale


def certificate(labels, matrix):
    """Maximize minimum margin. Verify the dual separately on stored binary64 margins."""
    a = np.asarray(matrix)
    m, n = a.shape
    result = linprog(
        np.r_[np.zeros(n), -1.0],
        A_ub=np.c_[-a, np.ones(m)],
        b_ub=np.zeros(m),
        A_eq=[np.r_[np.ones(n), 0.0]],
        b_eq=[1.0],
        bounds=[(0, None)] * n + [(None, None)],
        method="highs",
    )
    if not result.success:
        raise ArithmeticError(result.message)
    w = -result.ineqlin.marginals
    ids = np.flatnonzero(w > 1e-10)
    norm = sum(Fraction(float(w[i])) for i in ids)
    upper = (
        max(
            sum(Fraction(float(w[i])) * Fraction(float(a[i, j])) for i in ids)
            for j in range(n)
        )
        / norm
    )
    return dict(
        margin=min(a @ result.x[:-1]),
        verified_upper=np.nextafter(float(upper), np.inf),
        witness=[(labels[i], w[i]) for i in ids],
        trial=[(i, x) for i, x in enumerate(result.x[:-1]) if x > 0],
    )


def scale_columns(values, lower, upper):
    """Mixtures of endpoint columns span all weights times the common scale interval."""
    x = np.asarray(values)
    lo, hi = np.array(lower)[:, None], np.array(upper)[:, None]
    if x.shape[0] != len(lo) or not np.all(hi > lo):
        raise ValueError("Invalid common calibration bounds")

    def endpoint(s):
        return np.stack((x - s * lo, s * hi - x), axis=1).reshape(2 * len(lo), -1)

    return np.hstack([endpoint(0.75), endpoint(1.25)]) / np.repeat(
        (hi - lo) / 2, 2, axis=0
    )


def panel(n, counts, third=None):
    labels, matrix = [], []

    def add(key, pairs, lo, hi):
        labels.extend([key + ":lower", key + ":upper"])
        matrix.extend(constraints(pairs, lo, hi))

    for j in km.ALL:
        row = km.ROWS[j]
        limits = adjudication.interval() if j == 105 else (row["lower"], row["upper"])
        add(f"{n}/{j}", counts[:, j], *limits)
    if third is not None:
        for i, row in enumerate(td.readings()):
            v = row["observed"]
            add(
                f"{n}/n3/{i}",
                np.column_stack((third[:, i], np.ones(len(third)))),
                2 * row["lower"] - v,
                2 * row["upper"] - v,
            )
    return labels, matrix


def read(y):
    r = p.fa.ra.da.ea.read(km.ROWS, y)
    q = adjudication.score(r["prediction"][105])
    missed = [int(i) for i in r["missed"] if i != 105 or not q["inside"]]
    return dict(
        original=r["priority"]["passes"],
        merged=len(km.ALL) - len(missed),
        missed=missed,
        absolute=q,
        signed=r["signed"],
        prediction=r["prediction"],
        counts=y,
    )


def audit(d, name, record, reference, parent, out):
    unique = list(dict.fromkeys(map(tuple, record["specs"])))
    ids = [unique.index(tuple(s)) for s in record["specs"]]
    columns = {"original": []}
    if parent:
        columns.update(rephase=[], split=[])
    third = []
    errors = np.zeros(3)
    for spec in unique:
        delta, rel, defect = p.scatter(d.packets, *spec)
        columns["original"].append(d.counts(delta, rel))
        errors[0] = max(errors[0], defect)
        if parent:
            t = p.fa.ar.third_shell(d.n, d.packets, delta)
            third.append(t["prediction"] + p.fa.released_third(d.n, d.packets, rel))
            for key in ("rephase", "split"):
                a, b, control, balance = alternate(
                    d.packets, spec, key == "split", (delta, rel)
                )
                errors[1:] = np.maximum(errors[1:], [control, balance])
                columns[key].append(d.counts(a, b))
    results = {}
    for family, mix in record["mix"].items():

        def blend(values):
            return sum(w * values[ids[i]] for i, w in mix)

        readings = {k: read(blend(a)) for k, a in columns.items()}
        old = readings["original"]
        np.testing.assert_allclose(
            old["signed"], reference[family]["signed"], rtol=0, atol=2e-7
        )
        if parent:
            prediction = blend(third)
            np.testing.assert_allclose(
                prediction, reference[family]["third"]["prediction"], rtol=0, atol=2e-9
            )
            bars = np.array(
                [
                    td.mixture.signed_error(v, row)
                    for v, row in zip(prediction, td.readings(), strict=True)
                ]
            )
            old["third"] = dict(
                prediction=prediction, signed=bars, passes=sum(abs(bars) <= 2)
            )
        results[family] = readings
        print(
            name,
            family,
            [
                (
                    k,
                    r["original"],
                    r["merged"],
                    round(r["prediction"][96], 6),
                    round(r["prediction"][105], 6),
                )
                for k, r in readings.items()
            ],
            flush=True,
        )
    counts = np.asarray(columns["original"])
    data = dict(results=results, errors=errors, specs=unique)
    blocks = {"priority": panel(name, counts)}
    if parent:
        blocks["joint"] = panel(name, counts, np.asarray(third))
        rows = td.readings()
        lo = [2 * r["lower"] - r["observed"] for r in rows]
        hi = [2 * r["upper"] - r["observed"] for r in rows]
        a, m = blocks["priority"]
        third_scale = scale_columns(np.array(third).T, lo, hi)
        blocks["calibration"] = blocks["joint"][0], np.vstack(
            [np.tile(m, 2), third_scale]
        )
        blocks["third"] = blocks["joint"][0][len(a) :], blocks["joint"][1][len(a) :]
        blocks["third_scale"] = blocks["third"][0], third_scale
    else:
        a, m = blocks["priority"]
        blocks["calibration"] = a, np.tile(m, 2)
    data["checks"] = {k: certificate(*v) for k, v in blocks.items()}
    for k, r in data["checks"].items():
        print(
            name,
            k,
            r["verified_upper"],
            len(r["witness"]),
            r["witness"][:6],
            flush=True,
        )
    save(out / (name + ".json"), jsonable(data))
    np.savez_compressed(out / (name + ".npz"), counts=counts, third=third)
    return blocks


def study(root, out):
    out.mkdir(exist_ok=True, parents=True)
    fit = json.loads(FINAL.read_bytes())
    rec = run.record(fit)
    model = p.ds.sw.Model(LIVE)
    blocks = {}
    files = {}
    for n in (34, 36):
        det = model.beams[f"{n}-54.4"][-1]
        packets = p.fa.pool.pb.packets(LIVE, EXTRA, n, 54.4, p.fa.pool.WIDE)
        ref = {k: t["results"]["beams"][f"{n}-54.4"] for k, t in fit["cases"].items()}
        d = p.fa.Direct(n, 54.4, packets, det, det.run)
        blocks[str(n)] = audit(d, str(n), rec, ref, True, out)
        for key in ("p1", "p2"):
            file = root / "brain" / f"{n}-{key}-54.4.json"
            if not file.exists():
                print("pending", file)
                continue
            t = json.loads(file.read_bytes())
            inputs = [sha(f) for f in run.q.paths(root / "full", n, key, 54.4)]
            if (
                t["inputs"] != inputs
                or len(inputs) != 113
                or t["final"] != sha(FINAL)
                or t["detector"] != sha(p.__file__)
                or t["code"] != sha(run.__file__)
                or (n, key, 54.4) != (t["n"], t["key"], t["energy"])
            ):
                raise ValueError(file)
            files[file.name] = sha(file)
            packets, raw = p.enlarged(root / "full", n, key, 54.4)
            d = p.fa.Direct(n, 54.4, packets, det, raw)
            name = f"{n}-{key}"
            blocks[name] = audit(d, name, rec, t["results"], False, out)
    checks = {}
    for key in ("priority", "joint", "calibration", "third", "third_scale"):
        for family in ("parents", "all"):
            if key.startswith("third") and family == "all":
                continue
            rows, matrix = [], []
            for name, b in blocks.items():
                if family == "parents" and "-" in name:
                    continue
                a, m = b.get(key, b["priority"])
                rows.extend(a)
                matrix.extend(m)
            checks[key + "-" + family] = certificate(rows, matrix)
    save(
        out / "combined.json",
        jsonable(
            dict(
                fit=sha(FINAL),
                detector=sha(p.__file__),
                code=sha(__file__),
                third=sha(td.FILE),
                reports=files,
                checks=checks,
            )
        ),
    )
    for k, r in checks.items():
        print(k, r["verified_upper"], len(r["witness"]), r["witness"][:8])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    study(**vars(parser.parse_args()))
