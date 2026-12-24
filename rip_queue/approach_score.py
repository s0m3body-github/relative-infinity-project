"""Reconstruct the two-spin survivors on the original instruments, including adverse readings."""

from pathlib import Path
import json
import numpy as np
from . import approach_pole as p, approach_transfer as t, approach
from . import (
    relative_receipt,
    relative_transfer,
    relative_fletcher as f,
    third_sweep,
    third_debit,
)
from .data import save, sha
from .g_return import jsonable

OUT = Path("repo/continuity/hydrogen-approach.json")
POWERS = (0.0, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0)
WIDTHS = (0.2, 0.4, 0.8)
CANDIDATES = ((37, 1.25), (38, 0.75))


def record():
    return json.loads(OUT.read_bytes())


def supply(start, delta):
    return 1 - abs(start[:, 0]) ** 2 - (abs(start[:, 1:] + delta) ** 2).sum(axis=1)


def mixed_ratio(counts, weights):
    if min(weights) < 0 or sum(weights) <= 0:
        raise ValueError("Invalid beam weights")
    s, q = np.asarray(weights) @ np.array(counts)
    return float(s / q)


def gaussian(width, order):
    z, w = np.polynomial.hermite.hermgauss(order)
    return p.ANCHOR + width * z / (2 * np.sqrt(np.log(2.0))), w / np.sqrt(np.pi)


def count_pairs(d, norms, y):
    q = norms[:, 2] + 2 * norms[:, 3]
    den = np.ones_like(y)
    light = 25.72 * q + 2.808 * (2 * norms[:, 2] - q)
    for k, (i, c) in enumerate(zip(*d.ix)):
        channel = d.channels[c]
        if channel in ("s_over_p", "lam", "real", "imag"):
            den[k] = q[i]
        elif channel in ("P1", "P2", "P3"):
            den[k] = light[i]
    den[len(d.obs) : -1] = y[-1]
    return np.column_stack((y * den, den))


def mix(n, dz, law):
    # Sensitivity only. Hold the underlying Coulomb solution and detector fixed at 54.4.
    b = t.inv.beam(t.donors.INPUT, n, 24)
    d = b.det

    def counts(e):
        z = dz * law(e)[b.block % 2]
        x = np.r_[z.real * b.sqrtw, z.imag * b.sqrtw]
        amp = d.base + (b.map @ x).reshape(d.base.shape)
        norms = abs(amp) ** 2 @ np.array([0.25, 0.75]) * d.speed
        q = norms[:, 2] + 2 * norms[:, 3]

        # Multiply each dimensionless quantity by its count denominator before
        # pooling. Stokes entries use the same finite-cone inversion as PhaseFit.
        y = b.readings(x)[0]
        return count_pairs(d, norms, y), [q[d.angles.index(20)], q[d.angles.index(60)]]

    def folded(energies, weights):
        rows, pairs = zip(*(counts(e) for e in energies))
        y = np.array(
            [mixed_ratio(c, weights) for c in np.array(rows).transpose(1, 0, 2)]
        )
        error = (y - b.obs) / np.where(y >= b.obs, b.above, b.below)
        lost = np.flatnonzero(b.mask & (abs(error) > 1))
        return error, dict(
            ratio100=y[66],
            ratio140=y[68],
            p20_over_p60=mixed_ratio(pairs, weights),
            passes=int(b.mask.sum() - len(lost)),
            worst=max(abs(error[b.mask])),
            lost=lost,
            signed_lost=error[lost],
        )

    result = []
    for h in (0.0, 0.01, 0.025, 0.05, 0.1, 0.2, 0.3, 0.4):
        _, item = folded(p.ANCHOR + h * np.arange(-1, 2), [1, 2, 1])
        result.append(dict(offset=h, **item))
    for width in (0.02, 0.05, 0.1, 0.15, 0.2, 0.25):
        low, _ = folded(*gaussian(width, 32))
        high, item = folded(*gaussian(width, 64))
        result.append(
            dict(gaussian_fwhm=width, **item, order_change=max(abs(low - high)))
        )
    return result


def fletcher(dz, law, data):
    b = t.inv.beam(t.donors.INPUT, "34", 24)
    scores = {}
    for key, raw in json.loads(f.FILE.read_bytes()).items():
        e = raw["energy"]
        source = f.model.DATA / f"ion-{key}.json"
        if sha(source) != raw["source"]:
            raise ValueError("Changed ionization source")
        ref = json.loads(source.read_bytes())["laws"]["incident"]["finite"]
        ion = np.array(raw["ion"])
        weight = np.pi * (2 * np.arange(113) + 1) * f.readout.HARTREE_EV / (2 * e)
        np.testing.assert_allclose(
            weight @ ion, [ref["singlet"], ref["triplet"]], atol=1.0e-10, rtol=0
        )
        pool = np.array(raw["pool"])
        z = dz * law(e)[b.block % 2]
        start = np.array([complex(*u) for u in raw["start"]])
        debit = np.bincount(b.block, abs(start + z) ** 2 - abs(start) ** 2).reshape(
            25, 2
        )
        margin = np.min(pool - debit)
        if margin < 0:
            raise ArithmeticError(f"Unfunded spin correction {key}")
        ion[:25] *= 1 - debit / pool
        pair = weight @ ion
        y = f.spin.asymmetry(*pair)
        row = data.get(f"{e:g}")
        scores[key] = dict(
            pair=pair, margin=margin, **(f.score(y, row) if row else dict(asymmetry=y))
        )
    trio = [scores[f"34-{e}"] for e in ("55.4", "57", "58.6")]
    pair = np.array([1.0, 2.0, 1.0]) @ np.array([s["pair"] for s in trio])
    scores["bracket"] = dict(
        low=min(s["asymmetry"] for s in trio),
        high=max(s["asymmetry"] for s in trio),
        sampled=f.score(f.spin.asymmetry(*pair), data["57"]),
    )
    return scores


def detector(trial, law, observations):
    scores = {}
    for key in t.rp.source(t.donors.INPUT):
        n, e = key.split("-")
        beam = float(e)
        if beam not in (*p.ENERGIES, p.ANCHOR):
            continue
        if n == "g2" and beam != p.ANCHOR:
            continue
        b = t.inv.beam(t.donors.INPUT, "34", trial["last"])
        u, v = np.split(np.array(trial["x"]), 2)
        z = (u + 1j * v) * law(beam)[b.block % 2]
        adjusted = dict(trial, x=np.r_[z.real, z.imag].tolist())
        result = relative_transfer.transfer(key, [adjusted], observations[e])[
            "selected"
        ]
        scores[key] = result
    return scores


def peak(folder, dz, law):
    scores = {}
    d = t.inv.beam(t.donors.INPUT, "34", 24)
    for shard in (0, 1):
        for n, e, j in approach.tasks("peak", shard):
            path = folder / approach.name(n, e, j)
            if not path.exists():
                continue
            with np.load(path, allow_pickle=False) as data:
                indices = {tuple(k): i for i, k in enumerate(data["labels"])}
                target = data["visible"]
                names = [(a, l) for k, a, l, s in d.det.names if k == j and s == 0]
                z = (dz[d.j == j].reshape(-1, 2) * law(e)).T
                amp = data["start"][
                    :, [indices[target[a], l] for a, l in [(0, j), *names]]
                ]
                if (data["n"], data["energy"], data["j"]) != (n, e, j):
                    raise ValueError("Wrong peak sector")
                scores[path.name] = dict(
                    margin=supply(amp, z),
                    bare=supply(amp, 0.0),
                    defect=data["base_defect"].item(),
                )
    return scores


def example(i, power, dz, trial, obs, data, folder):
    panels = {e: p.panel(dz, e) for e in p.ENERGIES}
    c, x = p.free_fit(panels[16.5])
    if c >= 0:
        raise ArithmeticError("No low-energy witness")
    low = x[:2] + 1j * x[2:]

    def residuals(law):
        return {f"{e:g}": float(max(p.cuts(q, law(e)))) for e, q in panels.items()}

    scans = [
        dict(power=k, width=w, max_cuts=residuals(p.Occupation(low, k, w)))
        for k in POWERS
        for w in WIDTHS
    ]
    law = p.Occupation(low, power, 0.4)
    anchors = {
        n: relative_receipt.replay(n, trial, obs["54.4"], True) for n in ("34", "36")
    }
    beams = detector(trial, law, obs)
    for n, r in anchors.items():
        np.testing.assert_allclose(
            r["predictions"], beams[f"{n}-54.4"]["predictions"], rtol=0, atol=1e-9
        )
    poles = []
    for k in (0.0, 0.5, 1.0):
        for width in (0.0001, 0.05):
            c, v = p.fit(panels, p.ENERGIES, (-0.25, width), k, width)

            def pole(e):
                return p.gains(e, v, k)

            entry = dict(
                power=k,
                floor=width,
                parameters=v,
                max_cuts=residuals(pole),
                peak=peak(folder, dz, pole),
            )
            if width == 0.05 and c < 0:
                entry["beams"] = detector(trial, pole, obs)
                entry["spin"] = fletcher(dz, pole, data)
            poles.append(entry)
    return dict(
        index=i,
        trial=trial,
        low=x,
        power=power,
        width=0.4,
        scan=scans,
        poles=poles,
        anchor=anchors,
        beams=beams,
        third=third_sweep.score((i, trial))["scores"],
        spin=fletcher(dz, law, data),
        peak=peak(folder, dz, law),
        mix={n: mix(n, dz, law) for n in ("34", "36")},
    )


def replay(folder, certificate):
    vectors, selection, files = t.inputs()
    first = json.loads(t.RELATIVE.read_bytes())
    obs = json.loads(t.RADIAL.read_bytes())["measurements"]
    obs["54.4"] = first["observations"]
    proofs = json.loads(certificate.read_bytes())
    if proofs["order"] != selection["order"] or any(
        sha(q) != proofs["inputs"][q.name]
        for q in (t.RELATIVE, t.RADIAL, t.donors.INPUT, *files)
    ):
        raise ValueError("Mismatched donor inventory")
    for e in ("16.5", "30", "54"):
        for i, row in enumerate(proofs["beams"][e]):
            panels = [t.quadratics(n, float(e), vectors[i]) for n in (34, 36)]
            q = np.vstack([q for q, labels in panels])
            labels = panels[0][1] + panels[1][1]
            for kind in ("excluded", "detector_only"):
                for name, proof in row[kind].items():
                    weights = {labels.index(k): v for k, v in proof["weights"].items()}
                    # Fit the weights with 1e-11 slack and verify with 2e-12.
                    # Requiring the optimizer's full slack here can put zero
                    # curvature exactly on a platform-dependent rounding edge.
                    value = t.verify(
                        t.loosen(t.group(q, t.GROUPS[name]), reserve=2.0e-12), weights
                    )
                    if value <= 0 or (
                        kind == "detector_only"
                        and any("/supply/" in k for k in proof["weights"])
                    ):
                        raise ArithmeticError("Invalid exclusion")
    scores = []
    for i, power in CANDIDATES:
        shard, line = selection["order"][i]
        trial = json.loads(files[shard].read_bytes().splitlines()[line])
        if "spin" in proofs["beams"]["16.5"][i]["excluded"]:
            raise ArithmeticError("Contradictory exclusions")
        scores.append(
            example(
                i, power, vectors[i], trial, obs, selection["fletcher"]["data"], folder
            )
        )
    inputs = {
        p.name: sha(p) for p in (third_debit.FILE, f.FILE, f.TABLE, t.donors.LEDGER)
    }
    inputs.update({p.name: sha(p) for p in folder.glob("n*-54.5*-j*.npz")})
    inputs.update({p.name: sha(p) for p in folder.glob("n*-54.48-j*.npz")})
    return jsonable(dict(proofs=proofs, inputs=inputs, examples=scores))


if __name__ == "__main__":
    import sys

    save(Path(sys.argv[3]), replay(Path(sys.argv[1]), Path(sys.argv[2])))
