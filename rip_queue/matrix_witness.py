"""Directly solve the fitted interaction, including every open channel of the collision."""

from pathlib import Path
import sys
import numpy as np
from quantum.electron_current.collision_light import generate, readout, scattering
from quantum.electron_current.collision_light.response.spectral_target import solve
from .backward_comparison import intervals
from .exchange_moments import selected
from .interior_detector import observables
from .interior_intervals import decode
from .matrix_detector import WAVES, project
from .matrix_search import Detector, couplings
from .pair_matrix import change
from .parallel_reductions import parents
from .science import evidence, verdict
from .target_response import settings, COUNTS, outgoing


def direct(wave, cal, source, *, cfg=None):
    model, energy, j = wave["model"], wave["energy"], wave["j"]
    if (cal["model"], cal["energy"]) != (
        source.removeprefix("protected-").removeprefix("bounded-").removeprefix("shape-").removeprefix("pole-"),
        54.4,
    ):
        raise ValueError("Wrong witness")
    family = (
        "node-minus"
        if source == "12"
        else min(cal["best"], key=lambda f: cal["best"][f]["score"])
    )
    w = cal["best"][family]["strengths"]
    ks = couplings(family, np.array([w]), j)[0]
    if cfg is None:
        cfg = (
            settings(COUNTS[model])
            if model in COUNTS
            else solve.configuration(int(model), 40, Path("."))
        )
    generate.initialize(cfg)
    total = generate.TARGET[0].energy + energy / readout.HARTREE_EV
    raw = scattering.partial(
        generate.GRID,
        generate.TARGET,
        energy,
        j,
        poisson=generate.GREEN,
        direct_exchange=True,
        factorize=generate.FACTORIZE,
        pair_modes=tuple(wave["mode_indices"]),
        pair_matrices=ks,
    )
    checked = outgoing(raw, generate.TARGET, generate.LOW, total)
    diff = [
        change({k: decode(v) for k, v in spin.items()}, mat)
        for spin, mat in zip(wave["spins"], ks, strict=True)
    ]
    opened = {
        tuple(v[:2]): np.array([complex(*z) for z in v[2:]])
        for v in wave["base"]["open"]
    }
    defect = 0.0
    for i, c in enumerate(raw["channels"]):
        if c in opened:
            pred = opened[c] + [d[i] for d in diff]
            pred -= int(i == 0)
            defect = max(defect, float(max(abs(pred - raw["S"][:, i]))))
    if defect > 1e-7:
        raise ArithmeticError(f"Fitted direct open-channel error {defect}")
    return dict(
        model=model,
        energy=energy,
        j=j,
        family=family,
        parameters=w,
        check=checked,
        base=wave["base"]["columns"],
        target=wave["target"],
        source=source,
        max_open_defect=defect,
    )


def verify(d, sectors):
    sectors = sorted(sectors, key=lambda r: r["j"])
    if [r["j"] for r in sectors] != [0, 1, 2]:
        raise ValueError("Missing a direct solve")
    r = sectors[0]
    rows = d["rows"]
    for z in sectors:
        if any(
            z[k] != r[k] for k in ("family", "parameters", "source", "model", "energy")
        ) or (d["model"], d["energy"]) != (z["model"], z["energy"]):
            raise ValueError("Mismatched direct preparations")
    old = decode(d["base"])
    a = old + sum(
        project(w, w["check"]["columns"], d["angles"])
        - project(w, w["base"], d["angles"])
        for w in sectors
    )
    table = [
        observables(v[None], np.array(s)) for v, s in zip(a, d["speed"], strict=True)
    ]
    pred = np.array(
        [table[d["angles"].index(v["angle"])][v["channel"]][0] for v in rows]
    )
    matrix = Detector(d, rows).predict(r["family"], np.array(r["parameters"]))[0]
    if np.max(abs(matrix - pred) / (1 + abs(pred))) > 1e-7:
        raise ArithmeticError("Fitted direct detector mismatch")
    lo, hi = intervals(rows)
    passed = (lo <= pred) & (pred <= hi)
    return dict(
        model=d["model"],
        energy=d["energy"],
        source=r["source"],
        family=r["family"],
        parameters=r["parameters"],
        measurements=rows,
        band=np.stack((lo, hi), axis=1).tolist(),
        prediction=pred.tolist(),
        signed_residual=(pred - [v["data"]["observed"] for v in rows]).tolist(),
        all_six=bool(passed[selected(rows, lo, hi, "controls")].all())
        if d["energy"] == 54.4
        else None,
        direct_pass_count=int(passed.sum()),
        max_open_defect=max(w["max_open_defect"] for w in sectors),
        max_detector_difference=float(np.max(abs(pred - matrix))),
    )


if __name__ == "__main__":
    mode, source, model, e, *rest = sys.argv[1:]
    if mode == "direct":
        pk, hs = parents(
            (
                *WAVES,
                "hydrogen-matrix-freeze",
                "hydrogen-matrix-robust-freeze",
                "hydrogen-affinity-freeze",
                "hydrogen-strength-freeze",
                "hydrogen-shape-nominate",
                "hydrogen-shape-replay",
                "hydrogen-pole-freeze",
            ),
            revision_group=lambda p: "action" in p,
        )
        fs = {k: v for _, f in pk for k, v in f.items()}
        w = fs["pair-matrix.json"]
        if (w["model"], w["energy"], w["j"]) != (model, float(e), int(rest[0])):
            raise ValueError("Wrong wave")
        result = direct(
            w,
            fs["pole-freeze.json"]
            if source == "pole-joint"
            else fs["shape-replay.json"]
            if source in ("shape-d1", "shape-d2")
            else fs["shape-nominate.json"]
            if source == "shape-joint"
            else fs["strength-freeze.json"]
            if source.startswith("bounded-")
            else fs["affinity-freeze.json"]
            if source.startswith("protected-")
            else fs["target-freeze.json"]
            if source == "joint"
            else fs["matrix-freeze.json"],
            source,
        )
    else:
        pk, hs = parents(
            (
                "hydrogen-matrix-witness",
                "hydrogen-matrix-witness-small",
                "hydrogen-matrix-witness-large",
                "hydrogen-matrix-detector",
            ),
            revision_group=lambda p: "action" in p,
        )
        (d,) = [f["matrix-detector.json"] for p, f in pk if "action" not in p]
        result = verify(d, [f["witness-direct.json"] for p, f in pk if "action" in p])
        if (result["source"], result["model"], result["energy"]) != (
            source,
            model,
            float(e),
        ):
            raise ValueError("Wrong direct score")
    evidence("witness-" + mode, dict(inputs=hs, **result))
    verdict("diagnostic")
