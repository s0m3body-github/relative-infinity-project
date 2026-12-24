"""Apply the independent hydride limit to saved collision curves at one common cost."""

import sys

from numpy.polynomial import Polynomial as Poly

from .hydride_occupation import experimental_limit
from .pair_occupation_detector import compatible, extrema
from .parallel_reductions import parents
from .science import evidence, verdict


def compare(panels, upper):
    # t in [0,1] spans the permitted part of x = U/(1+U).
    x = Poly([0.0, upper / (1 + upper) if upper is not None else 1.0])
    priority = []
    ratios = []
    results = {}
    for panel in panels:
        curve = {}
        outside = []
        for r in panel["rows"]:
            num, den = Poly(r["num"])(x), Poly(r["den"])(x)
            lo, hi = r["band"]
            if r["reference"] is not None and lo <= r["reference"] <= hi:
                priority.extend((num - lo * den, hi * den - num))
                lower, higher = extrema(num, den)
                if lower > hi or higher < lo:
                    outside.append(
                        [r["angle"], r["channel"], r["panel"], lower, higher]
                    )
            if r["channel"] == "s_over_p" and r["angle"] in (30, 90):
                curve[r["angle"]] = (num, den)
                ratios.extend((num - lo * den, hi * den - num))
        score = {"individually_unreachable_reference_passes": outside}
        if curve:
            n1, d1 = curve[30]
            n2, d2 = curve[90]
            score["shape_range"] = extrema(n2 * d1, d2 * n1)
        results[f"{panel['model']}@{panel['energy']:g}"] = score
    return {
        "upper_hartree": upper,
        "all_reference_passing_compatible": compatible(priority),
        "all_30_and_90_ratios_compatible": compatible(ratios),
        "panels": results,
    }


def run(scope):
    packets, hashes = parents("hydrogen-pair-occupation-detector")
    panels = [f["pair-occupation-detector.json"] for _, f in packets]
    expected = {(m, 54.4) for m in ("34", "36", "radial", "angular")}
    if scope == "all":
        expected.update(
            (m, e) for m in ("34", "36") for e in (16.5, 30.0, 50.0, 54.0, 100.0)
        )
    elif scope != "williams":
        raise ValueError("Unknown group")
    if {(p["model"], p["energy"]) for p in panels} != expected:
        raise ValueError("Incomplete collision panel")
    limits = {str(v): experimental_limit(v) for v in (0.0, 1.0, 10.0)}
    summaries = {k: compare(panels, v["upper_hartree"]) for k, v in limits.items()}
    summaries["free"] = compare(panels, None)
    evidence(
        "pair-occupation-joint",
        {"scope": scope, "inputs": hashes, "hydride": limits, "scores": summaries},
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1])
