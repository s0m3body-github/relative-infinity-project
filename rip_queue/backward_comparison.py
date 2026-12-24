"""Fit the extra encounter at 100 eV and intersect its signed detector constraints."""

import numpy as np
import sys
from quantum.electron_current.collision_light.response.distorted_return import (
    backward_exchange as law,
)


DEGREES = np.arange(-180.0, 180.0, 0.25)
GRID = law.basis(np.deg2rad(DEGREES)).T


def half_cell_error(c):
    # |f'| <= hypot(a1,b1) + 2 hypot(a2,b2), per radian.
    slope = np.hypot(c[:, 1], c[:, 2]) + 2 * np.hypot(c[:, 3], c[:, 4])
    return slope * np.deg2rad(0.125) + 1e-12 * np.sum(abs(c), axis=1)


def circle_gate(cuts):
    values = cuts @ GRID
    valid = np.all(values >= 0, axis=0)
    possible = np.all(values >= -half_cell_error(cuts)[:, None], axis=0)
    degrees = DEGREES[valid]
    return dict(
        grid_passes=int(sum(valid)),
        possible_cells=int(sum(possible)),
        example_degrees=(
            float(degrees[np.argmin(abs(degrees))]) if len(degrees) else None
        ),
    )


def intervals(rows, wide=False):
    observed = np.array([r["data"]["observed"] for r in rows])
    lower = np.array([r["data"]["lower"] for r in rows])
    upper = np.array([r["data"]["upper"] for r in rows])
    bars = np.array([r["bars"] for r in rows])
    if not (np.all(lower < observed) and np.all(observed < upper)):
        raise ValueError("Signed measurement widths must be positive")
    if wide:
        return (
            np.array([r["data"]["wide_low"] for r in rows]),
            np.array([r["data"]["wide_high"] for r in rows]),
        )
    return observed - bars * (observed - lower), observed + bars * (upper - observed)


def signed(rows, values):
    observed = np.array([r["data"]["observed"] for r in rows])
    low = np.array([r["data"]["lower"] for r in rows])
    high = np.array([r["data"]["upper"] for r in rows])
    return (values - observed) / np.where(
        values >= observed, high - observed, observed - low
    )


def curves(record, family, random_sign):
    coeff = np.array(record["coefficients"][family])
    if random_sign:
        coeff[:, :, [2, 4]] = 0
    num, den = coeff[:, 0], coeff[:, 1]
    if not np.all(np.min(den @ GRID, axis=1) > half_cell_error(den)):
        raise ArithmeticError(
            "Positive readout denominator not established over the strength circle"
        )
    return num, den


def inequalities(c, bounds):
    num, den = c
    lo, hi = bounds
    return np.stack((num - lo[:, None] * den, hi[:, None] * den - num), axis=1)


def fit(rows, c):
    forecast = ((c[0] @ GRID) / (c[1] @ GRID)).T
    loss = np.sum(signed(rows, forecast) ** 2, axis=1)
    tied = np.flatnonzero(loss <= loss.min() + 1e-12 * max(1.0, loss.min()))
    idx = tied[np.argmin(abs(DEGREES[tied]))]
    return int(idx), float(loss[idx])


def masks(rows):
    lo, hi = intervals(rows)
    standard = np.array(
        [r["reference"] if r["reference"] is not None else np.nan for r in rows]
    )
    original, frozen = (np.array([r[k] for r in rows]) for k in ("original", "frozen"))
    ref = (lo <= standard) & (standard <= hi)
    previous = ref & (
        ((lo <= original) & (original <= hi)) | ((lo <= frozen) & (frozen <= hi))
    )
    keys = [(r["angle"], r["panel"]) for r in rows]
    ratio = np.array([k == (140, "2s/2p") for k in keys])
    orbitals = np.array(
        [
            a == 140 and k in ("2s/2p", "2s method 1", "2s method 2", "2p")
            for a, k in keys
        ]
    )
    anchors = np.array(
        [
            k
            in {
                (100, "summed"),
                (100, "2s/2p"),
                (70, "2s method 2"),
                (20, "2s method 2"),
            }
            for k in keys
        ]
    )
    if (sum(ref), sum(ratio), sum(orbitals), sum(anchors)) != (38, 1, 4, 4):
        raise ValueError("Incomplete Williams primary measurements")
    return dict(
        ratio_140=ratio,
        four_140=orbitals,
        ratio_and_anchors=ratio | anchors,
        protected_and_ratio=previous | anchors | ratio,
        protected_and_four=previous | anchors | orbitals,
        all_reference=ref,
    )


def summarize(datasets, complete):
    names = ("34", "36", "radial", "angular")
    williams = [(n, 54.4) for n in names]
    training = ("34", 100.0)
    expected = set(williams) | {training}
    if complete:
        expected.update((n, e) for n in ("34", "36") for e in (16.5, 50.0, 54.0, 100.0))
    if set(datasets) != expected:
        raise ValueError(
            f"Unexpected set of targets or beam energies: {set(datasets) ^ expected}"
        )
    families = {d + "/" + w for d in law.DONORS for w in law.WINDOWS}
    if any(
        set(data["coefficients"]) != families
        or data["means"] != datasets[training]["means"]
        for data in datasets.values()
    ):
        raise ValueError(
            "Compared encounters must use the same phase preparation and couplings"
        )
    result = {}
    measures = {key: intervals(d["rows"]) for key, d in datasets.items()}
    masks_by_atom = {k: masks(datasets[k]["rows"]) for k in williams}
    for family in sorted(families):
        for random in (False, True):
            name = family + ("/random-sign" if random else "/coherent")
            coeff = {k: curves(d, family, random) for k, d in datasets.items()}
            idx, loss = fit(datasets[training]["rows"], coeff[training])
            allcuts = {k: inequalities(c, measures[k]) for k, c in coeff.items()}
            gates, common = {}, {}
            for key in williams:
                gates[key[0]] = {}
                for label, selection in masks_by_atom[key].items():
                    cuts = allcuts[key][selection].reshape(-1, 5)
                    gates[key[0]][label] = circle_gate(cuts)
                    common.setdefault(label, []).append(cuts)
            combined = {k: circle_gate(np.vstack(cuts)) for k, cuts in common.items()}
            if complete:
                for wide in (False, True):
                    reserve = [
                        inequalities(
                            coeff[n, 50.0], intervals(datasets[n, 50.0]["rows"], wide)
                        ).reshape(-1, 5)
                        for n in ("34", "36")
                    ]
                    combined[
                        "protected_and_four_plus_50_" + ("wide" if wide else "nominal")
                    ] = circle_gate(np.vstack(common["protected_and_four"] + reserve))
            transfer = {}
            for key, c in coeff.items():
                rows = datasets[key]["rows"]
                v = GRID[:, idx]
                forecast = (c[0] @ v) / (c[1] @ v)
                lo, hi = measures[key]
                passed = (lo <= forecast) & (forecast <= hi)
                ref = np.array(
                    [
                        r["reference"] is not None and l <= r["reference"] <= h
                        for r, l, h in zip(rows, lo, hi, strict=True)
                    ]
                )
                transfer[f"{key[0]}@{key[1]:g}"] = dict(
                    predictions=forecast.tolist(),
                    signed_widths=signed(rows, forecast).tolist(),
                    count=len(rows),
                    passed=int(sum(passed)),
                    standard_passed=int(sum(ref)),
                    reference_passed=int(sum(passed & ref)),
                    lost_previous=[
                        i
                        for i, (r, l, h) in enumerate(zip(rows, lo, hi, strict=True))
                        if ref[i]
                        and not passed[i]
                        and (l <= r["original"] <= h or l <= r["frozen"] <= h)
                    ],
                )
            result[name] = dict(
                fitted_degrees=float(DEGREES[idx]),
                loss_100eV=loss,
                transferred=transfer,
                gates=gates,
                common=combined,
            )
    return dict(
        grid_step_degrees=0.25,
        training="34@100",
        means=datasets[training]["means"],
        measurements={f"{k[0]}@{k[1]:g}": d["rows"] for k, d in datasets.items()},
        variants=result,
    )


def run(scope):
    from .parallel_reductions import parents
    from .science import evidence, verdict

    packets, hashes = parents("hydrogen-backward-exchange")
    datasets = {}
    for p, files in packets:
        data = files["backward-exchange.json"]
        key = (p["model"], float(p["energy"]))
        if key != (data["model"], data["energy"]) or key in datasets:
            raise ValueError("Contaminated or duplicate target panel")
        datasets[key] = data
    if scope not in ("williams", "complete"):
        raise ValueError("Unknown comparison")
    evidence(
        "backward-comparison",
        dict(inputs=hashes, scope=scope, **summarize(datasets, scope == "complete")),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1])
