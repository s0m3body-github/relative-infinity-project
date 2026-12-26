"""Audit the analytic signs and compare the two physical probes."""
import json
from math import hypot, sqrt
from pathlib import Path
from . import clock_bounds
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
PARTS = ["tests", "static", "two-tones"]+[f"cells-{i}" for i in range(8)]
FILES = [HERE/name for name in (
    "clock_bounds.py", "test_clock_bounds.py", "clock_fourth.py", "clock_fourth_results.json",
    "moment_tangent_results.json", "clock_directions_results.json", "clock_bounds_protocol.md")]
FILES += list(map(Path, ("rip_queue/recipes/clock-bounds-run.json", "rip_queue/recipes/clock-bounds-score.json",
                         "rip_queue/studies/clock-bounds.json")))


def static():
    from flint import arb, ctx
    from . import clock_fourth as f
    ctx.prec = 128
    old = json.loads((HERE/"moment_tangent_results.json").read_bytes())["rows"]
    result = dict(flags=[], comparisons={}, negative={})
    for label, x in zip("ABC", (".6", ".85", "1.29877495384")):
        a = arb(x)
        row = old[label+"_bare_long"]
        for length in (32, 64, 128):
            # Logarithmic derivative of the force integral, physical length fixed.
            z = 1/(2*length*a.sin())
            u = arb.pi()*z
            cot = a.cos()/a.sin()
            gradient = -cot*(1-u/u.tan())-(a*z).tan()*z*(1-a*cot)
            R = f.force(a, length)
            C = R*(1+gradient/cot)
            data = row[str(length)]
            key = label+str(length)
            result["comparisons"][key] = dict(R=R.str(20), C=C.str(20),
                force_error=float(R)-data["ratio"], clock_error=float(C)-data["clock"],
                moment_error=float(C)-data["moment"], wrong_probe=float(R)-data["clock"])
            if not (abs(float(R)-data["ratio"]) < 1e-9 and
                    abs(float(C)-data["clock"]) < 1e-9 and abs(float(C)-data["moment"]) < 1e-9
                    and abs(float(R)-data["clock"]) > 1e-5):
                result["flags"].append(key)
        # Omitting the binding potential's field dependence changes uniform calibration.
        omitted = old[label+"_omit_long"]["uniform"]
        result["negative"][label] = omitted
        if not (abs(omitted["clock"]-1) > 1e-6 and abs(omitted["error"]) < 1e-7):
            result["flags"].append("potential "+label)
    return result


def two_tones():
    panel = json.loads((HERE/"clock_directions_results.json").read_bytes())["panels"]["matched_384"]
    rows = {}
    flags = []
    for k in ("0.16", "0.08", "0.04", "0.02", "0.01", "0.005", "0.0025"):
        a, b = [panel[k][key] for key in ("target", "lower")]
        if not (a["slope"] == .2659597554 and b["slope"] == .24):
            raise ValueError("unexpected path")
        v, w = a["delta"], .01*b["delta"]
        resolved = bool(a["resolved"] and b["resolved"])
        row = dict(tangent=v, contamination=w, resolved=resolved, rms=hypot(v, w)/sqrt(2))
        if resolved and rows:
            previous = next(reversed(rows.values()))
            if previous["resolved"]:
                row["pure_ratio"] = previous["tangent"]/v
                row["mixed_ratio"] = previous["rms"]/row["rms"]
        rows[k] = row
    if not (rows["0.04"]["contamination"] > -rows["0.04"]["tangent"] > 0
            and 15 < rows["0.01"]["mixed_ratio"] < 18 < 60 < rows["0.01"]["pure_ratio"]
            and not rows["0.005"]["resolved"] and not rows["0.0025"]["resolved"]):
        flags.append("two tones or resolution")
    return dict(flags=flags, rows=rows)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_clock_bounds")
    if part == "static":
        return static()
    if part == "two-tones":
        return two_tones()
    i = int(part.split("-")[1])
    return clock_bounds.prove(8*i, 8*i+8)


def review(rows):
    cells = {}
    for i in range(8):
        r = rows[f"cells-{i}"]
        if (r["order"], r["count"]) != (24, 64) or set(r["thousandths"]) != {str(j) for j in range(8*i, 8*i+8)}:
            raise ValueError("incorrect rational cover")
        cells.update(r["thousandths"])
    first = json.loads((HERE/"clock_fourth_results.json").read_bytes())
    mins = [min(column) for column in zip(*cells.values())]
    ok = not first["flags"] and first["audit"]["covered"] and len(mins) == 2 and min(mins) > 0
    return dict(flags=[] if ok else ["unproved"], lower_thousandths=mins, cells=len(cells))


if __name__ == "__main__":
    run("clock-bounds", PARTS, FILES, evaluate, review)
