"""All common distributions of the relative phase of the J=5..16 correction."""

from fractions import Fraction as F
from math import inf, nextafter
import sys

from .science import evidence, verdict


def feasible(constraints):
    """Clip the exact input half-planes and test whether the polygon meets the disk."""
    square = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
    polygon = [(F(x), F(y)) for x, y in square]
    includes_origin = True
    for row in constraints:
        a, b, c = map(F, row)
        includes_origin &= a >= 0
        clipped = []
        for p, q in zip(polygon, polygon[1:] + polygon[:1]):
            u, v = (a + b * x + c * y for x, y in (p, q))
            if u >= 0:
                clipped.append(p)
            if u * v < 0:
                t = u / (u - v)
                clipped.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
        polygon = list(dict.fromkeys(clipped))
        if not polygon:
            return [], None
    if includes_origin:
        return polygon, (F(0), F(0))
    for p, q in zip(polygon, polygon[1:] + polygon[:1]):
        dx, dy = q[0] - p[0], q[1] - p[1]
        norm = dx * dx + dy * dy
        t = min(1, max(0, -(p[0] * dx + p[1] * dy) / norm)) if norm else 0
        x, y = p[0] + t * dx, p[1] + t * dy
        if x * x + y * y <= 1:
            return polygon, (x, y)
    return polygon, None


def count_bounds(row, polygon):
    # The first inequality is I - (observation - width) >= 0 for an absolute count.
    a, b, c = map(F, row["inequalities"][0])
    lower_band = F(row["observed"] - row["printed_two_sd"])
    values = [lower_band + a + b * x + c * y for x, y in polygon]
    return [nextafter(float(min(values)), -inf), nextafter(float(max(values)), inf)]


def assess(rows):
    by_label = {(r["angle_deg"], r["label"]): r for r in rows}

    def constraints(selected):
        return [v for r in selected for v in r["inequalities"]]

    anchor = [
        by_label[k] for k in ((100, "summed"), (100, "2s/2p"), (20, "2s method 2"))
    ]
    cuts = constraints(anchor)
    polygon, witness = feasible(cuts)
    protected = [
        r
        for r in rows
        if abs(r["baseline_residual"]) <= r["printed_two_sd"]
        and abs(r["reference_residual"]) <= r["printed_two_sd"]
    ]
    conflicts = [
        dict(angle=r["angle_deg"], label=r["label"])
        for r in protected
        if feasible(cuts + r["inequalities"])[1] is None
    ]
    counts = []
    for label in ("2s method 1", "2s method 2"):
        row = by_label[70, label]
        counts.append(
            dict(
                label=label,
                observed=row["observed"],
                printed_width=row["printed_two_sd"],
                baseline=row["baseline"],
                standard=row["reference"],
                outer_bounds=(
                    count_bounds(row, polygon) if witness is not None else None
                ),
            )
        )
    return dict(
        readings=len(rows),
        protected=len(protected),
        three_constraints=cuts,
        three_witness=[str(q) for q in witness] if witness is not None else None,
        three_with_protected=feasible(cuts + constraints(protected))[1] is not None,
        individual_conflicts=conflicts,
        two_s_70=counts,
    )


def minimum_two_s(total, ratio):
    """Both lower edges are positive. s = (s+p) times (s/p)/(1+s/p)."""
    return F(total) * F(ratio) / (1 + F(ratio))


def orbital_budget(rows):
    by_label = {(r["angle_deg"], r["label"]): r for r in rows}

    def printed_lower(row):
        return F(str(row["observed"])) - F(str(row["printed_two_sd"]))

    required = minimum_two_s(
        printed_lower(by_label[100, "summed"]), printed_lower(by_label[100, "2s/2p"])
    )
    controls = [by_label[angle, "2s method 2"] for angle in (20, 70)]
    constraints = [cut for row in controls for cut in row["inequalities"]]
    polygon, witness = feasible(constraints)
    target = by_label[100, "2s method 2"]
    allowed = count_bounds(target, polygon) if witness is not None else None
    return dict(
        controls=[
            {
                k: row[k]
                for k in (
                    "angle_deg",
                    "observed",
                    "printed_two_sd",
                    "reference",
                    "baseline",
                    "inequalities",
                )
            }
            for row in controls
        ],
        minimum_two_s_at_100_exact=str(required),
        orbital_inequality_at_100=target["inequalities"][0],
        observed_two_s_at_100=target["observed"],
        printed_two_s_width_at_100=target["printed_two_sd"],
        maximum_two_s_interval=allowed,
        excluded_even_with_free_two_p=(allowed is None or F(allowed[1]) < required),
    )


def run(model, calculation="common"):
    from .parallel_reductions import parents
    from .target_response import collision_packet
    from quantum.electron_current.collision_light.response.distorted_return import (
        band_phase,
    )

    if model in ("34", "36"):
        packets, hashes = parents("williams-phase-panel")
        if len(packets) != 1:
            raise ValueError("Expected the archived phase reduction for this target")
        params, files = packets[0]
        panel = files[f"phase-{model}.json"]
        if (
            panel["orbitals"] != int(model)
            or panel["energy_eV"] != 54.4
            or params["basis"] != {"34": "primary", "36": "control"}[model]
        ):
            raise ValueError("Mismatched incident target or detector")
    else:
        packet, _, hashes = collision_packet(model)
        panel = band_phase.panel(packet)
    if calculation == "common":
        name, result = "phase-distribution", assess(panel["rows"])
    elif calculation == "orbital":
        name, result = "orbital-budget", orbital_budget(panel["rows"])
    else:
        raise ValueError("Unknown Williams phase test")
    evidence(name, dict(model=model, inputs=hashes, **result))
    verdict("diagnostic")


if __name__ == "__main__":
    run(*sys.argv[1:])
