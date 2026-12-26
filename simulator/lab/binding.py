"""Rescore archived scalar tests without consulting the generating solver."""
from decimal import Decimal
from math import isclose


def transport(data):
    a = data["audit"]
    if (a["cases"] != 120 or a["probes"] != 720 or a["discrepancy"] > 1e-12
            or a["probe_error"] > 1e-9):
        raise ValueError("Lost scalar grid or derivative control")
    return {k: a[k] for k in ("cases", "probes", "discrepancy", "probe_error")}


def stability(data):
    rows = data["results"]
    poles = [v["old"]["root"] for k, v in rows.items() if k.startswith("pitch-")]
    if len(poles) != 5 or not all(x < 0 for x in poles) or data["audit"]["min_margin"] <= 0:
        raise ValueError("Lost temporal instability or failed spatial stability")
    report = {"negative_squared_frequencies": len(poles)}
    charge = rows["charge"]
    for law in ("filter", "hop"):
        t = charge["fine"]["tests"][law]
        scale = abs(Decimal(t["scale"]))
        signed = (Decimal(t["value"]) - Decimal(t["target"])) / scale
        change = abs(Decimal(t["value"]) - Decimal(charge["coarse"]["tests"][law]["value"])) / scale
        if not isclose(float(signed), t["error"], rel_tol=1e-12) or change > Decimal(".002"):
            raise ValueError("Changed charge comparison or inadequate resolution")
        report[law] = "GAP" if abs(signed) > Decimal(".02") else "PASS"
        report[law + "_error"] = float(signed)
    if report["filter"] != "GAP" or report["hop"] != "PASS":
        raise ValueError("The original charge failure and its control must both reproduce")
    return report


def frames(data):
    cases = {k: r for k, r in data["results"].items() if k != "tests"}
    withheld = set(cases) - {"original"}
    if len(cases) != 6 or len(withheld) != 5:
        raise ValueError("Changed held-out transfer set")
    omitted = {}
    for key, row in cases.items():
        fine = row["fine"]
        for frame in ("rest", "breit"):
            ref = Decimal(fine[frame])
            for law in ("filter", "fixed", "hop"):
                actual, coarse = (Decimal(row[level]["levels"]["256"][frame][law])
                                  for level in ("fine", "coarse"))
                error = (actual - (ref if law == "filter" else 0)) / abs(ref)
                if (abs(error) > Decimal(".01") or abs(actual-coarse)/abs(ref) > Decimal(".001")
                        or not isclose(float(error), row["comparisons"][frame+"-"+law]["error"],
                                       abs_tol=1e-15)):
                    raise ValueError(f"Unresolved frame control {key} {frame} {law}")
        if key in withheld:
            omitted[key] = row["omitted"]
    if not all(abs(v) > .01 for v in omitted.values()):
        raise ValueError("Lost the adverse longitudinal omission")
    return dict(withheld=len(withheld), retrospective=1, comparisons=6*len(cases), omitted=omitted)
