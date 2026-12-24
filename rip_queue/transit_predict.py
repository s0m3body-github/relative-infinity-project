"""Dense reconstruction of the six frozen fits on fresh energies and larger atoms."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import time
from types import SimpleNamespace
import numpy as np
from . import geometry_probe as probe
from . import transit_full as full
from .data import save, sha
from .g_return import jsonable

gd = probe.gd
fa = gd.fa
gt = probe.gt
gp = gt.gp
ds = gt.ds
KEYS = ("coherent", "free-spread", "cell", "half-cell", "cell-gauss", "cell-time")


def transfer(key, eps, bin_size, v, length, sigma):
    """Real one-leg amplitude in the unresolved record."""
    if key == "coherent":
        return np.ones_like(v)
    if key == "free-spread":
        return 1 / np.hypot(1.0, np.maximum(eps, 0) * sigma / v)
    a = bin_size * length / v
    if key in ("cell", "half-cell"):
        y = a / (2 if key == "cell" else 4)
        return np.sin(y) / np.where(y == 0, 1.0, y) + (y == 0)
    if key == "cell-gauss":
        return np.exp(-(a**2) / 24)
    if key == "cell-time":
        return np.exp(-a / np.sqrt(48))
    raise ValueError(key)


def cells(levels):
    widths = np.zeros(len(levels))
    for ell in set(levels[:, 0]):
        ids = sorted(
            (k for k, (l, i, e) in enumerate(levels) if e > 0 and l == ell),
            key=lambda k: levels[k, 2],
        )
        lo = 0.0
        for h, k in enumerate(ids):
            e = levels[k, 2]
            if h + 1 < len(ids):
                hi = (e + levels[ids[h + 1], 2]) / 2
            else:
                hi = 2 * e - lo
            if hi <= lo:
                raise ValueError("Invalid cell")
            widths[k] = hi - lo
            lo = hi
    return widths


def scatter(packets, i, law, rate, key, offset):
    shape = gp.rp.SHAPES[i]
    separate, local, arc, negative, mode, spin = gp.rp.LAWS[law]
    if not separate or mode == 3:
        raise ValueError("Unexpected common or matched phase")
    length = shape.radius * (np.pi if arc else 1.0) * (1 + offset)
    sigma = np.sqrt(gp.variance(shape))
    changes, release = {}, {}
    worst = 0.0
    for j, w in packets.items():
        raw = w["outgoing"] @ ds.es.port(shape, j)
        idx, ell = w["labels"].T
        levels = w["orbitals"]
        e = levels[idx, 2]
        kin = float(w["energy"]) / ds.es.HARTREE + levels[0, 2] - e
        p = np.sqrt(2 * kin + (kin / ds.es.C) ** 2)
        q = transfer(
            key, e, cells(levels)[idx], p / (1 + kin / ds.es.C**2), length, sigma
        )
        b = w["start"]
        delta = np.zeros_like(b)
        release[j] = np.zeros_like(b.real)
        d = q * np.exp(1j * length * p)
        for s in (0, 1):
            power = abs(raw[s]) ** 2
            total = power.sum()
            if total <= 1e-20 or not rate or not ds.es.SPINS[spin][s]:
                continue
            u = np.sqrt(power / total)
            if mode == 2:
                u *= (-1.0) ** ((levels[idx, 0] + ell - j) / 2)
            v = np.eye(len(p))
            if mode:
                v -= 2 * np.outer(u, u)
            z = (-1) ** negative * d[:, None] * v * d[None, :]
            load = rate / 8 * (power if local else np.full_like(p, total))
            r = 1 / (1 + load)
            t = np.sqrt(load * (2 + load)) * r
            inside = np.linalg.solve(np.eye(len(p)) - r[:, None] * z, t * b[s])
            far = v @ (d * inside)
            release[j][s] = (1 - q * q) * (abs(inside) ** 2 + abs(far) ** 2)
            delta[s] = (r - 1) * b[s] - t * (z @ inside)
        defect = np.max(abs((abs(b + delta) ** 2 + release[j]).sum(axis=1) - 1))
        if not defect < 1e-8:
            raise ArithmeticError("Unbalanced direct prediction")
        worst = max(worst, defect)
        changes[j] = delta[None]
    return changes, release, worst


def fits(source, score):
    t = json.loads(score.read_bytes())
    if set(KEYS) != {k for k, r in t["cases"].items() if "both" in r}:
        raise ValueError("Unexpected set of fits")
    specs = {}
    mix = {}
    rates = {}
    for key in KEYS:
        mix[key] = []
        for (i, x), w in gt.expand(t["cases"][key]["both"]["weights"]).items():
            shape, law = divmod(i, 192)
            path = source / f"{shape:03d}.npz"
            rates[path.name] = sha(path)
            with np.load(path, allow_pickle=False) as rec:
                rate = rec["rate"][law]
            k = specs.setdefault((shape, law, rate, key, x), len(specs))
            mix[key].append((k, w))
    return dict(
        code=sha(__file__),
        detector=sha(fa.__file__),
        law=sha(gp.__file__),
        fit=sha(score),
        rates=rates,
        specs=list(specs),
        mix=mix,
    )


def enlarged(folder, n, key, e):
    cfg = full.tb.config(n, key)
    direct = gd.reduce.born.calculate(n, folder, e, config=cfg)
    visible = full.tb.approach.generate.LOW
    data = dict(visible=visible, partials={str(float(e)): {}})
    blocks = {}
    packets = {}
    for j in range(113):
        path = full.path(folder, n, key, e, j)
        if full.packet(j):
            with np.load(path, allow_pickle=False) as rec:
                w = packets[j] = dict(rec)
            if (
                (int(w["n"]), int(w["j"]), float(w["energy"])) != (n, j, e)
                or tuple(w["counts"]) != cfg.counts
                or str(w["code"]) != sha(full.tb.__file__)
                or not float(w["defect"]) < 1e-7
            ):
                raise ValueError("Changed packet")
            np.testing.assert_array_equal(w["visible"], visible)
            start, labels = w["start"], w["labels"]
        else:
            t = json.loads(path.read_bytes())
            if (t["energy"], t["J"]) != (e, j) or not 0 <= t["defect"] <= 2e-6:
                raise ValueError("Changed high wave")
            start = np.array([[complex(*r[k]) for k in (2, 3)] for r in t["open"]]).T
            labels = [r[:2] for r in t["open"]]
        if not np.max(abs((abs(start) ** 2).sum(axis=1) - 1)) <= 2e-6:
            raise ArithmeticError("Unbalanced open exits")
        ix = {tuple(row): k for k, row in enumerate(labels)}
        ground = start[:, ix[0, j]]
        data["partials"][str(float(e))][str(j)] = dict(
            open=[[0, j, *map(full.gb.capture.pair, ground)]]
        )
        blocks[j] = [(a, l, start[:, ix[a, l]], b) for a, l, b in direct["born"][j]]
    return packets, gd.reduce.low_columns(data, direct, cfg, blocks)


def point(folder, n, key, e, record):
    if key == "base":
        packets = fa.pool.pb.packets(folder, folder, n, e, range(1, 17))
        raw = gd.assemble(folder, n, e, packets)
    else:
        packets, raw = enlarged(folder, n, key, e)
    original = SimpleNamespace(
        det=gp.fm.rb.ks.law.inv.beam(gp.fm.rb.ks.law.donors.INPUT, str(n), 16).det
    )
    d = fa.Direct(n, e, packets, original, raw)
    counts = []
    worst = 0.0
    for spec in record["specs"]:
        delta, release, err = scatter(packets, *spec)
        worst = max(worst, err)
        counts.append(d.counts(delta, release))
    results = {
        k: fa.ra.da.ea.read(gt.fs.km.ROWS, probe.combine(counts, mix))
        for k, mix in record["mix"].items()
    }
    return dict(n=n, key=key, energy=e, results=results, defect=worst, spread=d.spread)


def study(folder, source, score, out, n, wait):
    out.mkdir(exist_ok=True, parents=True)
    record = fits(source, score)
    todo = [(n, "base", e) for e in gd.gb.ENERGIES] if n else full.cases()
    deadline = time.monotonic() + wait
    prior = json.loads(score.read_bytes())
    while todo:
        for t in todo.copy():
            n, k, e = t
            paths = [
                (
                    gd.expected(folder, n, e, j)
                    if k == "base"
                    else full.path(folder, n, k, e, j)
                )
                for j in range(113)
            ]
            if not all(p.is_file() for p in paths):
                continue
            hashes = {str(j): sha(p) for j, p in enumerate(paths)}
            path = out / f"{n}-{k}-{e}.json"
            if path.exists():
                x = json.loads(path.read_bytes())
                if x["inputs"] != hashes or x["record"] != jsonable(record):
                    raise ValueError("Changed input")
            else:
                x = point(folder, *t, record)
                if k == "base" and e in gd.gb.ENERGIES[:2]:
                    for name, v in x["results"].items():
                        z = prior["cases"][name]["both"]["full_signed"]
                        expected = [
                            z[j]
                            for j, r in enumerate(prior["columns"])
                            if r[:2] == [e, n]
                        ]
                        np.testing.assert_allclose(
                            np.array(v["signed"])[gt.fs.km.ALL],
                            expected,
                            atol=2e-7,
                            rtol=0.0,
                        )
                save(path, jsonable(dict(record=record, inputs=hashes, **x)))
            print(
                t,
                {k: v["priority"]["passes"] for k, v in x["results"].items()},
                flush=True,
            )
            todo.remove(t)
        if not todo or not wait:
            return
        if time.monotonic() > deadline:
            raise TimeoutError(todo)
        time.sleep(60)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "source", "score", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("n", type=int, choices=(0, 34, 36))
    p.add_argument("--wait", type=int, default=0)
    study(**vars(p.parse_args()))
