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


def stress(data):
    results = data["results"]
    signed = results["stress"]["rows"]
    for row in signed:
        free = row["free11"]
        if (abs(free + .07016978997) >= 1e-9 or abs(free + row["contact11"]) >= 1e-9
                or row["tensor_error"] >= 1e-9 or row["positive"] <= 0):
            raise ValueError("Lost separate stress or curvature controls")
    if not (len(signed) == 9 and signed[5]["minimal"] > 0 > signed[7]["minimal"]
            and abs(signed[6]["minimal"]) < 1e-9 and signed[6]["electric"] > .006
            and signed[6]["half"] > .08 and data["audit"]["points"] == 45):
        raise ValueError("Lost the signed continuum test")
    return dict(root=results["stress"]["root"], contact=signed[6]["contact11"],
                crossings=results["roots"]["high"], error=data["audit"]["largest_difference"])


def _signed(row, normalized, steps=(.002, .001, .0005)):
    flat, samples = row["flat"], row["samples"]
    if abs(flat["even"]-flat["odd"]) >= 1e-9:
        raise ValueError("Flat degeneracy lost")
    for record in [flat, *samples]:
        if not (record["margin"] > 0 and
                all(0 < record[key] < record["threshold"] and record[key+"_next"] > 1e-6
                    and abs(record[key+"_residual"]) <= 1e-8 for key in ("even", "odd"))):
            raise ValueError("Unresolved branch")
    rates = []
    for eps, a, b in zip(steps, samples[::2], samples[1::2], strict=True):
        if (a["epsilon"] != eps or b["epsilon"] != -eps
                or max(abs(a["even"]-b["odd"]), abs(a["odd"]-b["even"])) >= 1e-9):
            raise ValueError("Broken parity exchange")
        rate = ((a["even"]-a["odd"])-(b["even"]-b["odd"]))/(2*eps)
        rates.append(rate/((flat["even"]+flat["odd"])/2) if normalized else rate)
    coarse, fine = [(4*b-a)/3 for a, b in zip(rates, rates[1:])]
    if abs(fine-row["fine"]) > 1e-12 or abs(coarse-row["coarse"]) > 1e-12:
        raise ValueError("Signed splitting differs from the archived energies")
    return fine


def splitting(data):
    slopes = {k: _signed(v, True) for k, v in data["results"].items() if k != "tests"}
    misses = sorted(k for k in data["audit"]["comparisons"]
                    if abs(slopes[k+"-48-128"]-slopes[k+"-48-64"]) >= 2e-6)
    if (len(slopes) != 72 or misses != ["half-high"] or misses != data["audit"]["flags"]
            or not slopes["bare-low-48-128"] > 0 > slopes["bare-high-48-128"]
            or not slopes["half-null-48-128"] > .08 or abs(slopes["bare-null-48-128"]) >= 2e-6
            or abs(slopes["frozen-null-48-128"]) <= .01):
        raise ValueError("Lost the sign control or the failed 64 to 128 period comparison")
    return dict(doublets=7*len(slopes), misses=misses, center=slopes["bare-null-48-128"],
                matched=slopes["matched-null-48-128"], frozen=slopes["frozen-null-48-128"])


def _clock(rows, prefix):
    low, high = [rows[prefix+suffix] for suffix in ("-99", "-101")]
    def energy(row):
        return (row["flat"]["even"]+row["flat"]["odd"])/2
    return (_signed(high, False)-_signed(low, False))/(energy(high)-energy(low))


def interval(data):
    rows, audit = data["results"], data["audit"]
    for n in (96, 192, 256):
        _signed(rows["box-"+str(n)], True)
    misses, clocks = [], {}
    for law in ("bare", "half"):
        lo, hi = [_clock(rows, f"{law}-{n}") for n in (24, 48)]
        if abs(hi-lo) >= 5e-5:
            misses.append(law)
        clocks[law] = hi
    if (misses != ["bare", "half"] or audit["flags"] != misses or not clocks["bare"] > 0 > clocks["half"]
            or not audit["original"] > 2e-6 or max(audit["box"], audit["zone"]) >= 1e-8):
        raise ValueError("Lost an interval miss, sign or larger ring control")
    return dict(misses=misses, original=audit["original"], box=audit["box"], clocks=clocks)


def pitch(data):
    rows = data["results"]
    errors = {}
    for law in ("bare", "half"):
        forecast = rows["prediction"][law]
        for version in ("original", "preparation", "source", "both"):
            key = law+"-"+version
            fine = _clock(rows, key+"-64")
            trial = data["audit"]["comparisons"][law][version]["data"]
            if version != "original" and abs(_clock(rows, key+"-48")-trial["48"]["fine"]) > 1e-11:
                raise ValueError("Changed pitch control")
            shift = fine-forecast["target"]
            predicted = forecast["coefficients"][version]*rows[key+"-64-99"]["h"]**2
            errors[key] = abs(shift-predicted)
            if (abs(fine-trial["64"]["fine"]) > 1e-11 or errors[key] >= 5e-7
                    or max(abs(shift), abs(fine-trial["48"]["fine"])) >= 5e-5):
                raise ValueError("Unresolved preparation or source shift")
    return dict(comparisons=len(errors), residual=max(errors.values()))


def metric(data, conformal):
    """Check signed branch energies on all 21 grids without a new eigensolve."""
    splitting(conformal)
    slopes = {k: _signed(v, True) for k, v in data["results"].items() if k != "tests"}
    old = conformal["results"]
    closure = {}
    for key in ("low", "null", "high"):
        for n in (12, 24, 48):
            tag = f"{key}-{n}-128"
            a, b = [slopes[src+"-"+tag] for src in ("lapse", "strain")]
            prior = data["audit"]["comparisons"][tag]
            closure[tag] = abs(a+b-_signed(old["bare-"+tag], True))
            if (max(abs(a-prior["lapse"]), abs(b-prior["strain"])) >= 1e-12
                    or closure[tag] >= 1e-7):
                raise ValueError(f"Lost conformal closure {tag}")
            if n == 48 and max(abs(b), abs(a-prior["target"])) >= 2e-6:
                raise ValueError(f"Continuum tolerance missed {tag}")
    box = {s: abs(slopes[s+"-null-24-128"]-slopes[s+"-null-24-256"])
           for s in ("lapse", "strain")}
    null = data["audit"]["comparisons"]["null-48-128"]
    expected = null["predicted_strain"]
    frozen = slopes["frozen-null-48-128"]
    if not (len(slopes) == 21 and max(box.values()) < 2e-6 and frozen > .01
            and slopes["lapse-low-48-128"] > 0 > slopes["lapse-high-48-128"]
            and abs(null["strain"]/expected-1) < .1
            and abs(null["lapse"]-null["target"]) < .1*abs(expected)
            and all(abs(v["fine"]-v["coarse"]) < 1e-7
                    for k, v in data["results"].items() if k != "tests")):
        raise ValueError("Missing or unresolved metric control")
    return dict(doublets=len(slopes)*7, closure=max(closure.values()), volume=box,
                lapse=null["lapse"], strain=null["strain"], frozen=frozen)
