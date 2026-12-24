"""Transfer the previous four means to two newly computed targets and quantify the remaining gap."""

from fractions import Fraction as F

from .orbital_phases import certificate, score_point
from .parallel_reductions import parents
from .science import evidence, verdict
from .spin_energy import ORIGIN
from .spin_phase import inside


def reference_widths(rows):
    """Bracket the best maximum absolute residual in the originally printed two-error widths."""
    originals = [[list(map(F, cut)) for cut in r["cuts"]] for r in rows]

    def at(factor):
        cuts = []
        for lower, upper in originals:
            # lower+upper = 2*width*denominator. Only the diagnostic width changes.
            extra = [
                (a + b) * (factor - 1) / 2 for a, b in zip(lower, upper, strict=True)
            ]
            cuts.extend(
                [
                    [q + t for q, t in zip(side, extra, strict=True)]
                    for side in (lower, upper)
                ]
            )
        return certificate(cuts)

    lo, hi = F(1), F(2)
    excluded = at(lo)
    witness = at(hi)
    while witness["decision"] != "witness" and hi < 64:
        hi *= 2
        witness = at(hi)
    if excluded["decision"] != "excluded" or witness["decision"] != "witness":
        raise ArithmeticError(
            "Could not verify an exclusion and a feasible upper endpoint"
        )
    for _ in range(12):
        if hi - lo <= F(1, 1000):
            break
        # The finite inner and outer disk approximations can leave a narrow undecided strip.
        # Only endpoints with independent rational certificates may move.
        previous = lo, hi
        for f in (F(1, 2), F(1, 3), F(2, 3)):
            trial = lo + (hi - lo) * f
            result = at(trial)
            if result["decision"] == "excluded":
                lo, excluded = trial, result
                break
            if result["decision"] == "witness":
                hi, witness = trial, result
                break
        if previous == (lo, hi):
            break
    active = []
    for i, w in excluded["weights"].items():
        r = rows[int(i) // 2]
        active.append(
            dict(
                angle=r["angle"],
                label=r["label"],
                side=("lower", "upper")[int(i) % 2],
                weight=w,
            )
        )
    return dict(
        excluded_at=str(lo),
        feasible_at=str(hi),
        lower_certificate=excluded,
        upper_certificate=witness,
        lower_active_readings=active,
    )


def evaluate(origin, targets):
    previous = origin["results"]["with_protected"]["separate"]
    coords = previous["point"]
    if (
        origin["models"] != ["34", "36"]
        or previous["decision"] != "witness"
        or len(coords) != 8
        or not inside(coords, [])
    ):
        raise ValueError("Missing or invalid archived four-phase calibration")
    ref_by_angle = {
        (r["angle"], r["label"]): (r["observed"], r["printed_width"], r["standard"])
        for r in origin["panels"]["34"]
    }
    result = {}
    if set(targets) != {"angular", "radial"}:
        raise ValueError("Both enlarged targets are required")
    for name, p in targets.items():
        rows = p["rows"]
        if (
            p["model"] != name
            or len(rows) != 69
            or len(p["inputs"]) != 43
            or p["strength"] != 0
        ):
            raise ValueError("Incomplete enlarged-target preparation")
        if {
            (r["angle"], r["label"]): (r["observed"], r["width"], r["reference"])
            for r in rows
        } != ref_by_angle:
            raise ValueError(
                "The published counts, widths or references differ between targets"
            )
        scored = score_point(rows, coords)
        passing = [
            i
            for i, r in enumerate(rows)
            if abs(r["reference"] - r["observed"]) <= r["width"]
        ]
        protected = [
            i
            for i in passing
            if abs(rows[i]["original"] - rows[i]["observed"]) <= rows[i]["width"]
        ]
        goals = p["results"]["with_protected"]["rows"]
        if set(passing) != set(p["results"]["all_reference"]["rows"]):
            raise ValueError("The archived reference panel differs")
        result[name] = dict(
            rows=scored,
            reference_total=len(passing),
            passing_total=sum(r["passes"] for r in scored),
            reference_passes=sum(scored[i]["passes"] for i in passing),
            joint_before=len(protected),
            protected_after=sum(scored[i]["passes"] for i in protected),
            requested=len(goals),
            requested_covered=sum(scored[i]["passes"] for i in goals),
            best_reference_widths=reference_widths([rows[i] for i in passing]),
        )
    return dict(original_calibration=ORIGIN, means=coords, targets=result)


def run():
    packets, hashes = parents(
        ("hydrogen-paired-phases", "hydrogen-orbital-phases"),
        revision_group=lambda p: "calibration" if "group" in p else "enlarged",
    )
    controls = [
        v["joint-orbital-phases.json"] for p, v in packets if p == {"group": "archived"}
    ]
    if ORIGIN not in hashes or len(controls) != 1 or len(packets) != 3:
        raise ValueError(
            "Expected the frozen archived calibration and two independently computed targets"
        )
    data = {p["model"]: v["orbital-phases.json"] for p, v in packets if "model" in p}
    evidence("frozen-transfer", dict(**evaluate(controls[0], data), inputs=hashes))
    verdict("diagnostic")


if __name__ == "__main__":
    run()
