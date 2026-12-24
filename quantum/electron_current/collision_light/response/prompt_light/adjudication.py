"""One working interval for the direct 54.4 eV 2p integral, in a0 squared."""

from math import isfinite, pi
from .scale import compatibility

MATERIAL = "hydrogen-material-p-total"
OPTICAL = "hydrogen-optical-2p-scale"
PAIR = "hydrogen-pair-optical-scale"
CASES = {MATERIAL, OPTICAL, PAIR}
WORKING = {(MATERIAL, "case"), (PAIR, "calibration")}
WILLIAMS_SETTING = "Independent Williams 1981 total 2p, printed two-error interval"


def interval():
    data = compatibility()
    a, b = data["james_interval"]
    c, d = data["williams_interval"]
    if not a < b < c < d:
        raise ValueError("Review the 54.4 eV adjudication against the changed evidence")
    return a, d


def score(value):
    """No midpoint, fitted scale, or common probability model."""
    if not isfinite(value):
        raise ValueError("Nonfinite total")
    data = compatibility()
    lo, hi = interval()
    inside = lo <= value <= hi
    support = "outside"
    if inside:
        if value <= data["james_interval"][1]:
            support = "james"
        elif value >= data["williams_interval"][0]:
            support = "williams"
        else:
            support = "gap"
    return dict(
        value=value,
        inside=inside,
        support=support,
        minus_james=value - data["james"],
        minus_williams=value - data["williams"],
    )


def apply(targets, reports, verified):
    """A weaker decision can release open comparisons only on the frozen protocols."""
    if not CASES <= verified or not CASES <= reports.keys():
        return
    for target in targets:
        case, scope = target["case"], target["scope"]
        if (case, scope) not in WORKING or target["status"] != "open":
            continue
        if scope == "calibration":
            if target["setting"] != WILLIAMS_SETTING:
                continue
            row = reports[case]["independent_williams_test"]
        else:
            (row,) = reports[case]["comparison"]["points"]
        pair = {k: score(row[k]) for k in ("hajduch", "standard")}
        target["absolute_scale"] = dict(interval=interval(), **pair)
        if all(r["inside"] for r in pair.values()):
            target.update(status="merged", original_status="open")


def evidence():
    """Reconstruct two reductions of the same independent scan, James p. 1070."""
    data = compatibility()
    return dict(
        observable="direct 1s to 2p integral",
        energy_eV=54.4,
        unit="a0 squared",
        intervals={name: data[name + "_interval"] for name in ("james", "williams")},
        merged=interval(),
        unsupported_gap=data["gap"],
        long_reductions={
            "van Wyngaarden and Walters": score(0.708 * pi),
            "Heddle and Gallagher": score(0.789 * pi),
        },
        long_relative_spread=0.789 / 0.708 - 1,
        reason="No independent absolute determination resolves the discrepancy.",
    )


if __name__ == "__main__":
    import json

    print(json.dumps(evidence(), indent=2))
