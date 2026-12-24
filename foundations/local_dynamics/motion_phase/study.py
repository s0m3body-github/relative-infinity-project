"""Single-atom transport and internal phase, in the laboratory spin basis."""

import argparse
import csv
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PANELS = {
    "3a": (1, 0),
    "3d": (0, 1),
    "3b": (1, -1j),
    "3e": (1, 1j),
    "3c": (1, 1),
    "3f": (1, -1),
}


def read(name):
    with (HERE / "data" / name).open() as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def rotation(angle):
    return np.array([[cos(angle), sin(angle)], [-sin(angle), cos(angle)]])


def loop(delta):
    # Equal junctions used in inverse order. The fixed quarter-cycle choice
    # converts the imaginary off-diagonal into the laboratory real rotation.
    B = np.array([[1, 1], [1, -1]]) / sqrt(2)
    D = np.diag([1, 1j])
    arms = np.diag(np.exp([-0.5j * delta, 0.5j * delta]))
    return D.conj().T @ B.T @ arms @ B @ D


def probability(rho, projection):
    blocks = np.array([rho[i, :, i, :] for i in range(rho.shape[0])])
    if projection is None:
        return np.trace(blocks, axis1=1, axis2=2).real
    v = np.array(projection) / np.linalg.norm(projection)
    return np.einsum("i,xij,j->x", v.conj(), blocks, v).real


def evolve(
    n, coin, initial=(1, 1j), loss=0, reverse=False, alternate=True, measure_first=False
):
    # Finite support. One spare site beyond either light cone prevents wrapping.
    size = 2 * n * (2 if reverse else 1) + 3
    psi = np.zeros((size, 2), complex)
    psi[size // 2] = np.array(initial) / np.linalg.norm(initial)
    rho = np.outer(psi, psi.conj()).reshape(size, 2, size, 2)

    def mix(r, c):
        return np.einsum("ia,xayb,jb->xiyj", c, r, c.conj(), optimize=True)

    def shift(r, d):
        result = np.empty_like(r)
        for i in range(2):
            for j in range(2):
                result[:, i, :, j] = np.roll(
                    r[:, i, :, j], (d * (1 - 2 * i), d * (1 - 2 * j)), axis=(0, 1)
                )
        return result

    def dephase(r, k):
        if not k:
            return r
        flat = r.reshape(size * 2, size * 2)
        return ((1 - k) * flat + k * np.diag(np.diag(flat))).reshape(r.shape)

    directions = [(-1) ** i if alternate else -1 for i in range(n)]
    for step, d in enumerate(directions):
        rho = shift(
            dephase(mix(rho, coin), 1 if measure_first and step == 0 else loss), d
        )
    if reverse:
        for d in reversed(directions):
            rho = dephase(mix(shift(rho, -d), coin.conj().T), loss)
    assert abs(probability(rho, None).sum() - 1) < 1e-11
    return rho


def local_step(n, initial, reverse=False):
    # Directed edges carry complex signals, with one update at each vertex.
    # Independent implementation, using only addition and the balanced scale.
    state = {(0, spin): a / np.linalg.norm(initial) for spin, a in enumerate(initial)}
    seq = list(range(n))
    for inverse, t in [(False, t) for t in seq] + (
        [(True, t) for t in reversed(seq)] if reverse else []
    ):
        new = {}
        for (x, spin), a in state.items():
            for target in (0, 1):
                d = (-1) ** t
                endpoint = (
                    x - d * (1 - 2 * spin) if inverse else x + d * (1 - 2 * target)
                )
                sign = -1 if (spin, target) == ((1, 0) if inverse else (0, 1)) else 1
                key = (endpoint, target)
                new[key] = new.get(key, 0) + sign * a / sqrt(2)
        state = new
    return state


def signals(n, initial, reverse, model, loss):
    if model == "local scattering":
        state = local_step(n, initial, reverse)

        def get(site, proj):
            v = np.array([state.get((site, s), 0) for s in (0, 1)])
            return (
                np.sum(abs(v) ** 2)
                if proj is None
                else abs(np.vdot(np.array(proj) / np.linalg.norm(proj), v)) ** 2
            )
    else:
        coins = {
            "standard": rotation(pi / 4),
            "equal returns": loop(0),
            "echo only": rotation(pi / 2),
            "differential returns": loop(pi / 2),
            "lost phase": rotation(pi / 4),
            "calibrated loss": rotation(pi / 4),
        }
        rho = evolve(
            n,
            coins[model],
            initial,
            loss=1
            if model == "lost phase"
            else loss
            if model == "calibrated loss"
            else 0,
            reverse=reverse,
        )

        def get(site, proj):
            return probability(rho, proj)[site + rho.shape[0] // 2]

    return get


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    data = read("karski.csv")
    sym = [r for r in data if r["panel"] == "1D"]

    def objective(k):
        rho = evolve(6, rotation(pi / 4), loss=k)
        p = probability(rho, None)
        return sum(
            (p[2 * int(r["site"]) + len(p) // 2] - float(r["observed"])) ** 2
            for r in sym
        )

    # Protocol sensitivity: grid in 0.001 increments, only six-step Fig. 1D.
    loss = min((j / 1000 for j in range(1001)), key=objective)
    models = [
        "standard",
        "local scattering",
        "equal returns",
        "echo only",
        "differential returns",
        "lost phase",
        "calibrated loss",
    ]
    records = []
    for panel in dict.fromkeys(r["panel"] for r in data):
        prep = (0, 1) if panel == "1E" else (1, 1j)
        for model in models:
            f = signals(6, prep, panel == "4B", model, loss)
            if panel == "1G" and model in (
                "standard",
                "local scattering",
                "differential returns",
                "calibrated loss",
            ):
                # Explicit long wait without spin echo, compared to complete dephasing.
                f = signals(6, prep, False, "lost phase", 1)
            for r in (r for r in data if r["panel"] == panel):
                h = float(f(2 * int(r["site"]), PANELS.get(panel)))
                records.append(
                    dict(
                        **r,
                        model=model,
                        predicted=h,
                        minus_observed=h - float(r["observed"]),
                    )
                )
    reference = {
        (r["panel"], r["site"]): r for r in records if r["model"] == "standard"
    }
    for r in records:
        std = reference[r["panel"], r["site"]]
        r.update(
            standard=std["predicted"],
            standard_minus_observed=std["minus_observed"],
            minus_standard=r["predicted"] - std["predicted"],
        )
    write(out / "predictions.csv", records)
    contrast = []
    for axis, pos, neg in (("x", "3c", "3f"), ("y", "3e", "3b"), ("z", "3a", "3d")):
        for site in range(-3, 4):
            upper, lower = (reference[key, str(site)] for key in (pos, neg))
            obs = float(upper["observed"]) - float(lower["observed"])
            pred = upper["predicted"] - lower["predicted"]
            contrast.append(
                {
                    "axis": axis,
                    "site": site,
                    "observed": obs,
                    "predicted": pred,
                    "minus_observed": pred - obs,
                }
            )
    write(out / "spin_contrasts.csv", contrast)
    scores = []
    for group, panels in {
        "symmetric": ["1D"],
        "asymmetric": ["1E"],
        "random": ["1G"],
        "tomography": list(PANELS),
        "inverse": ["4B"],
    }.items():
        for model in models:
            errs = [
                r["minus_observed"]
                for r in records
                if r["panel"] in panels and r["model"] == model
            ]
            scores.append(
                {
                    "group": group,
                    "model": model,
                    "n": len(errs),
                    "rms": np.sqrt(np.mean(np.square(errs))),
                    "max_abs": max(map(abs, errs)),
                }
            )
    write(out / "scores.csv", scores)
    widths = []
    for r in read("widths.csv"):
        n = int(r["steps"])
        for model, k in [("standard", 0), ("calibrated loss", loss), ("lost phase", 1)]:
            rho = evolve(
                n, rotation(pi / 4), loss=k if r["protocol"] == "coherent" else 1
            )
            p = probability(rho, None)
            x = np.arange(len(p)) - len(p) // 2
            h = sqrt(np.sum(p * (x - np.sum(x * p)) ** 2))
            widths.append(
                dict(
                    **r,
                    model=model,
                    predicted=h,
                    minus_observed=h - float(r["width_steps"]),
                )
            )
    write(out / "width_predictions.csv", widths)
    correlations = []
    observations = read("robens.csv")
    constant = np.mean([float(r["K"]) for r in observations])

    def mean_q(theta, measured):
        # Q3 = +1 on positive positions, -1 otherwise. Initial spin travels left.
        rho = evolve(
            4, rotation(theta / 2), (1, 0), alternate=False, measure_first=measured
        )
        p = probability(rho, None)
        return 2 * p[len(p) // 2 + 1 :].sum() - 1

    for r in observations:
        theta = pi * float(r["angle_pi"])
        K = 1 + mean_q(theta, True) - mean_q(theta, False)
        analytic = 1 + 0.5 * sin(theta) ** 4
        assert abs(K - analytic) < 1e-12
        for model, h in [
            ("pulse and shift", K),
            ("equal returns", 1),
            ("fixed fair angle", 1.5),
            ("best constant", constant),
        ]:
            correlations.append(
                dict(**r, model=model, predicted=h, minus_observed=h - float(r["K"]))
            )
    write(out / "correlations.csv", correlations)
    write(
        out / "calibration.csv",
        [
            {
                "grid_spacing": 0.001,
                "phase_loss_per_coin": loss,
                "robens_best_constant": constant,
            }
        ],
    )
    for r in records:
        if r["model"] in ("local scattering", "differential returns"):
            ref = next(
                a
                for a in records
                if a["panel"] == r["panel"]
                and a["site"] == r["site"]
                and a["model"] == "standard"
            )
            assert abs(r["predicted"] - ref["predicted"]) < 1e-12


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/karski/results"))
    main(parser.parse_args().out)
