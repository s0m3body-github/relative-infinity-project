"""Recompute the finite beam using different incident waves at every energy."""

import argparse
from copy import copy, deepcopy
from pathlib import Path
import numpy as np
from quantum.electron_current.collision_light import readout
from . import approach_pole as pole, approach_score as score, approach_transfer as t
from . import radial_supply, orbital_shape
from .data import save, sha
from .g_return import jsonable

OFFSETS = (0.025, 0.01, 0.05, 0.1, 0.2)


def counts(case, n, e, raw):
    """Apply the same flux-normalized change and reconstruct intensity denominators."""
    low = np.array(case["low"])
    law = pole.Occupation(low[:2] + 1j * low[2:], case["power"], case["width"])
    f = case["trial"]
    ref = t.inv.beam(t.donors.INPUT, "34", f["last"])
    z = ref.change(np.array(f["x"])) * law(e)[ref.block % 2]
    dz = dict(zip(ref.det.names, z, strict=True))
    run = deepcopy(raw)
    margin = 1.0
    for j in range(f["last"] + 1):
        block = run["partials"][str(float(e))][str(j)]
        room = np.ones(2)
        for col in block["columns"]:
            a, l = col[:2]
            for s in (0, 1):
                v = complex(*col[2 + s])
                if a:
                    v += dz[j, a, l, s]
                    col[2 + s] = [v.real, v.imag]
                else:
                    v += 1
                room[s] -= abs(v) ** 2
        margin = min(margin, min(room))
    if margin < 0:
        raise ArithmeticError(f"Unfunded change at {e:g} eV on {n} orbitals")
    d = copy(t.inv.beam(t.donors.INPUT, n, 24).det)
    table = [readout.amplitudes(run, e, a) for a in d.angles]
    d.speed = np.array([[s for s, _ in row] for row in table])
    amp = np.array([[v for _, v in row] for row in table])
    y = d.detector(amp, np.zeros((*amp.shape, 1), complex))[0]
    norms = abs(amp) ** 2 @ readout.SPIN_WEIGHTS * d.speed
    integral = [
        radial_supply.counts(run, radial_supply.project(run, order, e), e)[0]["two_p"]
        for order in (224, 320)
    ]
    q = norms[:, 2] + 2 * norms[:, 3]
    h = [q[d.angles.index(a)] / integral[-1] for a in t.inv.shapes()[0]]
    return dict(
        counts=score.count_pairs(d, norms, np.r_[y, h, integral[-1]]),
        margin=margin,
        integral_change=abs(integral[1] - integral[0]),
    )


def replay(folder):
    examples = score.record()["examples"]
    results = {}
    for n in ("34", "36"):
        b = t.inv.beam(t.donors.INPUT, n, 24)
        centre = t.rp.source(t.donors.INPUT)[f"{n}-54.4"]["run"]
        core = [counts(case, n, 54.4, centre) for case in examples]
        for case, r in zip(examples, core, strict=True):
            z = r["counts"]
            np.testing.assert_allclose(
                z[:, 0] / z[:, 1],
                case["beams"][n + "-54.4"]["predictions"],
                atol=2e-9,
                rtol=0.0,
            )
        for offset in OFFSETS:
            energies = [round(54.4 + j * offset, 3) for j in (-1, 1)]
            paths = [
                folder / f"n{n}-r40" / f"{e}-{j}.json"
                for e in energies
                for j in range(113)
            ]
            if not all(path.exists() for path in paths):
                continue
            waves = [orbital_shape.raw_target(int(n), e, folder) for e in energies]
            samples = {}
            for case, c in zip(examples, core, strict=True):
                left, right = [
                    counts(case, n, e, w) for e, w in zip(energies, waves, strict=True)
                ]
                trio = left, c, right
                total = left["counts"] + 2 * c["counts"] + right["counts"]
                y = total[:, 0] / total[:, 1]
                err = (y - b.obs) / np.where(y >= b.obs, b.above, b.below)
                samples[case["index"]] = dict(
                    predictions=y,
                    signed=err,
                    priority=t.rp.summary(err[b.mask]),
                    margin=min(r["margin"] for r in trio),
                    integral_change=max(r["integral_change"] for r in trio),
                )
            results[f"{n}-{offset:g}"] = dict(
                energies=energies,
                samples=samples,
                files={path.name: sha(path) for path in paths},
            )
    return jsonable(
        dict(
            parent=sha(score.OUT),
            panels=results,
            missing=2 * len(OFFSETS) - len(results),
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = replay(args.folder)
    save(args.output, result)
    print(len(result["panels"]), "pairs scored,", result["missing"], "outstanding")
