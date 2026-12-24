"""Rebuild frozen kinetic examples and their beam responses with a direct solve."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import kinetic_mixture as km
from . import dual_transfer as transfer
from .data import save, sha
from .g_return import jsonable

kp = km.kp
ds = kp.ds
da = transfer.da
pool = da.pool
WIDTHS = (0.01, 0.025, 0.05)


def scatter(packets, i, law, rate):
    """Build the wave numbers from individual channel probabilities and solve for both arms."""
    pair = ds.dl.PAIRS[i]
    loop, mix, spin = ds.LAWS[law]
    geom, family, sign = np.unravel_index(loop, (2, 8, 2))
    length = np.array([v.radius for v in pair]) * (np.pi if geom else 1.0)
    angle = ds.ANGLES[mix]
    mat = (-1) ** int(sign) * np.array(
        [[np.cos(angle), np.sin(angle)], [np.sin(angle), -np.cos(angle)]]
    )
    modes, g, x = ds.basis(packets, pair)
    phase = []
    for j, w in packets.items():
        e = float(w["energy"]) / ds.es.HARTREE
        if family < 6:
            shells = [(1, 1), (2, 2), (1, 2), (2, 1), (2, 3), (3, 2)][family]
            p = kp.momentum(e - 0.5 + 0.5 / np.square(shells))
            wave = np.broadcast_to(p, (2, 2))
        else:
            k = e + w["orbitals"][0, 2] - w["orbitals"][w["labels"][:, 0], 2]
            wave = np.empty((2, 2))
            for s in (0, 1):
                for h in (0, 1):
                    prob = abs(modes[j][s, :, h]) ** 2
                    if not prob.sum():
                        wave[s, h] = kp.momentum(e)
                    elif family == 6:
                        wave[s, h] = kp.momentum(np.average(k, weights=prob))
                    else:
                        wave[s, h] = np.average(kp.momentum(k), weights=prob)
        phase.append(wave * length)
    d = np.exp(1j * np.array(phase))[..., None] * np.eye(2)
    z = d @ mat @ d
    r = 1 / (1 + rate * g * np.array(ds.es.SPINS[spin])[:, None])
    v = da.direct(z, r, x) - x
    change = {
        j: (m @ v[h, :, :, None])[..., 0][None]
        for h, (j, m) in enumerate(modes.items())
    }
    defect = max(
        np.max(abs((abs(w["start"] + change[j][0]) ** 2).sum(axis=-1) - 1))
        for j, w in packets.items()
    )
    if not defect < 1e-8:
        raise ArithmeticError("Unbalanced direct prediction")
    return change, defect


def audit(nodes, counts, extra, panel, out):
    info = json.loads(panel.read_bytes())
    if info["code"] != sha(km.__file__) or info["inputs"] != km.ks.stamp(extra):
        raise ValueError("Detector inputs have changed")
    m = ds.sw.Model(ds.sw.LOCAL)
    choices = {
        k: info["mixtures"][k]["weights"]
        for k in ("split-combined", "stable-with-Q", "nominal-combined")
    }
    singles = set(info["search"]["coupled"]["on"]["joint"])
    singles.update(t["winner"] for t in info["robust"].values())
    singles.update(
        info["search"][name]["fit"]
        for name in ("independent", "coupled", "third-second", "mean-momentum")
    )
    choices.update({str(i): [(i, 1.0)] for i in sorted(singles)})
    specs = {}
    expected = {}
    for mix in choices.values():
        for i, w in mix:
            if i in specs:
                continue
            pair, law = divmod(i, len(ds.IDS))
            p = nodes / f"fit-{pair:03d}.npz"
            with np.load(p, allow_pickle=False) as rec, np.load(
                counts / f"{pair:03d}.npz", allow_pickle=False
            ) as c:
                if sha(p) != str(c["fit"]):
                    raise ValueError("Inconsistent records")
                rate = float(rec["rate"][law])
                specs[i] = (pair, law, rate)
                k = np.flatnonzero(c["ids"] == (i if rate else info["zero"])).item()
                expected[i] = c["angular"][k], c["other"][k]
    runs = {i: {} for i in specs}
    errors = {"defect": 0.0, "integral": 0.0, "counts": 0.0}
    hashes = {}
    for key in [*m.beams, *[(n, u) for n in (34, 36) for h in WIDTHS for u in (-h, h)]]:
        off = isinstance(key, tuple)
        if off:
            n, u = key
            e = round(54.4 + u, 3)
            det = m.beams[f"{n}-54.4"][-1]
            raw = ds.sw.LOCAL.parent / "beam"
            run = pool.ab.orbital_shape.raw_target(n, e, raw)
            hashes[f"raw-{n}-{e:g}"] = [
                sha(raw / f"n{n}-r40" / f"{e:g}-{j}.json") for j in range(113)
            ]
        else:
            n, e, _, det = m.beams[key]
            if det is not None:
                run = det.run
        packets = pool.pb.packets(extra if off else ds.sw.LOCAL, extra, n, e, pool.WIDE)
        for j in packets:
            p = (
                extra if off or j not in da.ar.laws.SECTORS else ds.sw.LOCAL
            ) / da.ar.a.name(n, e, j)
            hashes[p.name] = sha(p)
        if det is not None:
            direct = pool.Readout(n, e, run, packets, det.det)
        for i, args in specs.items():
            change, defect = scatter(packets, *args)
            errors["defect"] = max(errors["defect"], defect)
            if det is None:
                if key == "36-147":
                    comp = da.spin_comparison(
                        e, packets, change, m.ions[key], m.data["fletcher"]
                    )
                    np.testing.assert_allclose(
                        comp["baseline_change"], 6.624260945e-8, atol=1e-12, rtol=0.0
                    )
                    t = dict(sensitivity=comp, **comp["increment"])
                else:
                    t = da.ar.fletcher(
                        e, packets, change, m.ions[key], m.data["fletcher"]
                    )
            else:
                q = direct.counts(change)
                t = dict(counts=q, prediction=q[:, 0] / q[:, 1])
                if e == 54.4 and n != 12:
                    t["third"] = da.ar.third_shell(n, packets, change)
                errors["integral"] = max(errors["integral"], direct.spread)
            runs[i][key] = t
        print(key, flush=True)
    results = {}
    for name, mix in choices.items():
        # The transfer helper checks the angular counts and the other training and control columns.
        angular = sum(w * expected[i][0] for i, w in mix)
        other = sum(w * expected[i][1] for i, w in mix)
        rows = [
            *angular[0, 0],
            *angular[0, 1],
            *np.column_stack((other, np.ones_like(other))),
        ]
        labels = [(54.4, n, k) for n in (34, 36) for k in range(106)] + [
            (e, n, k) for n, e in km.OLD for k in range(ds.et.search.SIZES[e])
        ]
        result = transfer.transfer(
            m.rows, m.data["fletcher"], mix, runs, {"original_counts": rows}, labels
        )
        for j, n in enumerate((34, 36)):
            center = result["beams"][f"{n}-54.4"]["counts"]
            for k, width in enumerate(WIDTHS, 1):
                a, c = [
                    transfer.combine(mix, {i: runs[i][n, d] for i, w in mix}, "counts")
                    for d in (-width, width)
                ]
                z = da.ea.fold(a, center, c)
                if width in km.ks.WIDTHS:
                    errors["counts"] = max(
                        errors["counts"],
                        abs(z - angular[k, j]).max(),
                        abs(center - angular[0, j]).max(),
                    )
                    np.testing.assert_allclose(z, angular[k, j], rtol=0.0, atol=2e-9)
                result["widths"][f"{n}-{width:g}"] = dict(
                    left=a, right=c, folded=da.ea.read(m.rows["54.4"], z)
                )
        results[name] = result
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                original=sha(transfer.__file__),
                panel=sha(panel),
                inputs=hashes,
                errors=errors,
                specs={str(i): v for i, v in specs.items()},
                results=results,
            )
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "counts", "extra", "panel", "out"):
        p.add_argument(name, type=Path)
    audit(**vars(p.parse_args()))
