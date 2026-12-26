"""Run one predeclared comparison or review the complete set of receipts."""
from pathlib import Path
import numpy as np
from flint import arb
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import certificate, crosscheck, receiver, source

HERE = Path(__file__).parent
CLOCK = HERE.parent
FILES = [*(HERE/f for f in ("certificate.py", "crosscheck.py", "receiver.py", "source.py",
                             "test_response.py", "protocol.md", "forecast-push.json", "intervals.json")),
         *(CLOCK/f for f in ("protocol.md", "source-protocol.md", "poles.py", "beat.py",
                              "neutral.py", "source_study.py", "packets.py", "interval.py",
                              "test_source.py", "test_clock.py", "test_interval.py", "test_fall.py",
                              "records/source.json")),
         *(CLOCK.parent/f for f in ("rule.py", "metric.py", "spectrum.py"))]
PARTS = ["tests", "integer", "certificate", "quadrature", "folded", "inactive",
         "source1", "source2", "source3", "moving320", "moving640"] + [
             key+"-"+grid for key in receiver.CASES for grid in receiver.GRIDS]


def evaluate(part):
    if part == "tests":
        package = __package__.rsplit(".", 1)[0]
        return tests(__package__+".test_response",
                     *(package+".test_"+k for k in ("source", "clock", "fall", "interval")))
    if part.startswith("source"):
        return source.limits(int(part[-1]))
    if part.startswith("moving"):
        return crosscheck.moving(int(part[6:]))
    if "-" in part:
        return receiver.run(*part.split("-"))
    return {"integer": crosscheck.supplied, "certificate": certificate.summary,
            "quadrature": crosscheck.quadrature, "folded": source.separated,
            "inactive": receiver.inactive}[part]()


def midpoint(ball):
    return float(arb(ball))


def check_algebra(rows, flags):
    proof, numeric = rows["certificate"], rows["quadrature"]
    errors = dict(period=0., mass=0., coarse=0., sensitivity=0., optimum=0., source=0.)
    for a, b in zip(proof["pairs"], numeric["pairs"]):
        errors["period"] = max(errors["period"], abs(midpoint(a["period"])-b["period"]))
        for p, q in zip(a["levels"], b["levels"]):
            for key in ("coarse", "mass"):
                errors[key] = max(errors[key], abs(midpoint(p["mass"])-q[key]))
            for key in ("x", "y"):
                errors["sensitivity"] = max(errors["sensitivity"], abs(midpoint(p[key])-q[key]))
    for p, q in zip(proof["minimax"], numeric["programs"]):
        errors["optimum"] = max(errors["optimum"], abs(midpoint(p["error"])-q["error"]),
                                max(abs(midpoint(x)-y) for x, y in zip(p["weights"], q["weights"])))
    for k, (factor, ratios) in enumerate(proof["critical"], 1):
        row = rows["source"+str(k)]
        errors["source"] = max(errors["source"], abs(midpoint(factor)-row["factor"]),
                               np.max(abs(np.subtract(row["ratios"], list(map(midpoint, ratios))))))
    for key, limit in dict(period=1e-4, mass=1e-9, coarse=1e-9, sensitivity=1e-8,
                           optimum=1e-8, source=1e-6).items():
        if errors[key] >= limit:
            flags.append(key)
    return errors


def prediction(key, rows):
    count, held, i, mode = receiver.CASES[key]
    if mode == "scale":
        return 1.
    if mode == "density":
        return midpoint(rows["certificate"]["equal"])
    return rows["source"+str(count)]["ratios" if mode == "critical" else "regular"][held][i]


def review(rows):
    flags, comparison = [], {}
    algebra = check_algebra(rows, flags)
    for key in receiver.CASES:
        target = prediction(key, rows)
        grids = {grid: rows[key+"-"+grid] for grid in receiver.GRIDS}
        fine = grids["long2"]
        estimates = {}
        for name in ("stationary", "sudden", "dressed"):
            values = {k: r["ratios"][name][-1] for k, r in grids.items()}
            d = values["long2"]
            length = abs(values["short2"]/d-1)
            pitch = abs(values["long1"]/d-1)
            discrepancy = abs(d/target-1)
            if discrepancy >= .01 or max(length, pitch) >= .005:
                flags.append(key+"-"+name)
            estimates[name] = dict(value=d, length=length, pitch=pitch, relative=discrepancy,
                                   unit_residual=d-1, steps=abs(fine["ratios"][name][1]/d-1))
        comparison[key] = dict(expected=target, mean=fine["mean"][-1], estimates=estimates,
                               rate=fine["rates"]["sudden"][-1],
                               compatible_with_unit=bool(abs(estimates["sudden"]["unit_residual"]) < .01))
    moving = max(np.max(abs(np.subtract(r["slopes"], s["slopes"])))
                 for k, cases in rows["moving640"]["cases"].items()
                 for r, s in zip(cases, rows["moving320"]["cases"][k]))
    if moving > 1e-6:
        flags.append("moving")
    trials = [r for key, row in rows.items() if "-" in key for r in row["trials"]]
    costs = {k: max(t["audit"][k] for t in trials) for k in trials[0]["audit"]}
    return dict(algebra=algebra, moving=moving, comparisons=comparison, costs=costs,
                fringe=min(row["fringe"] for key, row in rows.items() if "-" in key), flags=flags)


if __name__ == "__main__":
    run("bound-receiver", PARTS, FILES, evaluate, review)
