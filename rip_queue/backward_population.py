"""Vary the probability of the previously calibrated phase event before detector division."""

import numpy as np
from .backward_comparison import (
    DEGREES,
    GRID,
    curves,
    half_cell_error,
    inequalities,
    intervals,
    masks,
    signed,
)


def probability_intervals(left, right):
    delta = right - left
    boundary = np.divide(-left, delta, out=np.zeros_like(left), where=delta != 0)
    lower = np.maximum(0, np.where(delta > 0, boundary, -np.inf).max(axis=0))
    upper = np.minimum(1, np.where(delta < 0, boundary, np.inf).min(axis=0))
    valid = (lower <= upper) & ~np.any((delta == 0) & (left < 0), axis=0)
    return lower, upper, valid


def population_gate(c0, c1):
    left, right = c0 @ GRID, c1 @ GRID
    lo, hi, valid = probability_intervals(left, right)
    # Each endpoint's largest possible increase in a cell also bounds every mixture.
    _, _, possible = probability_intervals(
        left + half_cell_error(c0)[:, None], right + half_cell_error(c1)[:, None]
    )
    ids = np.flatnonzero(valid)
    example = None
    if len(ids):
        i = ids[np.argmin(abs(DEGREES[ids]))]
        example = dict(
            degrees=float(DEGREES[i]), probability_interval=[float(lo[i]), float(hi[i])]
        )
    return dict(
        grid_passes=len(ids), possible_cells=int(sum(possible)), example=example
    )


def fit_population(rows, endpoints):
    # For 100 eV the readout is an absolute yield. Its squared asymmetric loss is
    # convex in the mixture weight, including when a forecast crosses an observation.
    if len(rows) != 25 or any(r["channel"] != "excitation" for r in rows):
        raise ValueError("Require the original 25 absolute training measurements")
    for _, den in endpoints:
        if not np.all(den == np.array([1.0, 0, 0, 0, 0])):
            raise ValueError("Absolute training requires unit denominators")
    left, right = [(num @ GRID).T for num, _ in endpoints]
    delta = right - left
    obs = np.array([r["data"]["observed"] for r in rows])
    lower = obs - np.array([r["data"]["lower"] for r in rows])
    upper = np.array([r["data"]["upper"] for r in rows]) - obs

    def derivative(w):
        residual = left + w[:, None] * delta - obs
        width = np.where(residual >= 0, upper, lower)
        return np.sum(delta * residual / width**2, axis=1)

    zero, one = np.zeros(len(DEGREES)), np.ones(len(DEGREES))
    lo, hi = zero.copy(), one.copy()
    for _ in range(50):
        mid = (lo + hi) / 2
        positive = derivative(mid) >= 0
        hi = np.where(positive, mid, hi)
        lo = np.where(positive, lo, mid)
    w = np.where(
        derivative(zero) >= 0, zero, np.where(derivative(one) <= 0, one, (lo + hi) / 2)
    )
    loss = np.sum(signed(rows, left + w[:, None] * delta) ** 2, axis=1)
    tied = np.flatnonzero(loss <= loss.min() + 1e-12 * max(1.0, loss.min()))
    i = tied[np.argmin(abs(DEGREES[tied]))]
    return int(i), float(w[i]), float(loss[i])


def study(pairs):
    williams = [(n, 54.4) for n in ("34", "36", "radial", "angular")]
    expected = set(williams) | {
        (n, e) for n in ("34", "36") for e in (16.5, 50.0, 54.0, 100.0)
    }
    if set(pairs) != expected or any(set(p) != {0, 1} for p in pairs.values()):
        raise ValueError("Both endpoints at every beam preparation are required")
    metadata = {}
    for key, pair in pairs.items():
        left, right = pair[0], pair[1]
        if (
            left["inputs"] != right["inputs"]
            or left["original_strength"] != right["original_strength"]
            or left["means"] != [1.0, 0.0] * 4
        ):
            raise ValueError(
                "Mismatched incident state, optical calibration or coherent preparation"
            )
        for a, b in zip(left["rows"], right["rows"], strict=True):
            if any(
                a[k] != b[k]
                for k in ("angle", "channel", "panel", "data", "bars", "reference")
            ) or not np.isclose(a["frozen"], b["original"], rtol=1e-10, atol=1e-11):
                raise ValueError(
                    "The endpoints refer to different measurements or coherent counts"
                )
        metadata[key] = right["rows"]
    variants = {}
    for family in ("ground/J0-1", "singlet-ground/J0-1"):
        coefficients = {
            k: [curves(p[i], family, True) for i in (0, 1)] for k, p in pairs.items()
        }
        allcuts = {
            k: [inequalities(c, intervals(metadata[k])) for c in cs]
            for k, cs in coefficients.items()
        }

        def gate(parts):
            return population_gate(
                *(np.vstack([a[i].reshape(-1, 5) for a in parts]) for i in (0, 1))
            )

        parts = []
        gates = {}
        for key in williams:
            mask = masks(metadata[key])["protected_and_four"]
            selection = [a[mask] for a in allcuts[key]]
            gates[key[0]] = gate([selection])
            parts.append(selection)
        combined = {"williams": gate(parts)}
        combined["all_38_on_four_targets"] = gate(
            [
                [a[masks(metadata[k])["all_reference"]] for a in allcuts[k]]
                for k in williams
            ]
        )
        for wide in (False, True):
            reserve = [
                [
                    inequalities(c, intervals(metadata[n, 50.0], wide))
                    for c in coefficients[n, 50.0]
                ]
                for n in ("34", "36")
            ]
            suffix = "wide" if wide else "nominal"
            combined["reserved_50_" + suffix] = gate(reserve)
            combined["williams_plus_50_" + suffix] = gate(parts + reserve)
        idx, w, loss = fit_population(metadata["34", 100.0], coefficients["34", 100.0])

        def forecast(idx, w):
            result = {}
            for k, ((n0, d0), (n1, d1)) in coefficients.items():
                v = GRID[:, idx]
                y = (((1 - w) * n0 + w * n1) @ v) / (((1 - w) * d0 + w * d1) @ v)
                lo, hi = intervals(metadata[k])
                result[f"{k[0]}@{k[1]:g}"] = dict(
                    predictions=y.tolist(),
                    signed_widths=signed(metadata[k], y).tolist(),
                    passed=int(sum((lo <= y) & (y <= hi))),
                )
            return result

        variants[family] = dict(
            by_atom=gates,
            common=combined,
            calibrated_degrees=float(DEGREES[idx]),
            calibrated_probability=w,
            loss_100eV=loss,
            transferred=forecast(idx, w),
        )
        for gate_name, label in (
            ("williams", "williams_example"),
            ("williams_plus_50_nominal", "retrospective_example"),
        ):
            best = combined[gate_name]["example"]
            if best:
                w = sum(best["probability_interval"]) / 2
                i = int(np.flatnonzero(DEGREES == best["degrees"])[0])
                variants[family][label] = dict(
                    degrees=best["degrees"], probability=w, panels=forecast(i, w)
                )
    return dict(
        grid_step_degrees=0.25,
        training="34@100",
        variants=variants,
        measurements={f"{k[0]}@{k[1]:g}": r for k, r in metadata.items()},
    )


def run():
    from .parallel_reductions import parents
    from .science import evidence, verdict

    packets, hashes = parents(
        ("hydrogen-backward-exchange", "hydrogen-backward-coherent"),
        revision_group=lambda p: "target" in p,
    )
    pairs = {}
    for params, files in packets:
        data = files["backward-exchange.json"]
        key = (params.get("model", params.get("target")), float(params["energy"]))
        if key != (data["model"], data["energy"]):
            raise ValueError("Mismatched exchange packet")
        pairs.setdefault(key, {})[int("model" in params)] = data
    evidence("backward-population", dict(inputs=hashes, **study(pairs)))
    verdict("diagnostic")


if __name__ == "__main__":
    run()
