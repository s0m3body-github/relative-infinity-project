"""Queue adapter for the fourth-order susceptibility checks."""
import json
from pathlib import Path
import flint
from flint import arb, ctx
from . import clock_fourth as f
from . import clock_sidebands as side
from . import clock_fourth_checks as checks
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
RECIPE = Path("rip_queue/recipes/clock-fourth-run.json")
PARTS = json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"]
REGRESSION = ("moment_response", "clock_directions", "clock_path_order", "moment_tangent",
              "slow_history", "spatial_history", "charge_shift", "clock_digits", "clock_branch",
              "frequency", "moment_link")
FILES = [RECIPE, Path("rip_queue/recipes/clock-fourth-score.json"), Path("rip_queue/studies/clock-fourth.json")]
FILES += [HERE/name for name in (
    "clock_fourth_protocol.md", "clock_fourth.py", "test_clock_fourth.py", "clock_sidebands.py",
    "clock_fourth_checks.py", "moment_response.py", "moment_response_results.json",
    "clock_directions_results.json", "moment_tangent_results.json", "analytic_response.md",
    "frequency.py", "cancellation.py", "clock_digits.py", "clock_directions.py",
    "extended_forecast.md", "turning_forecast.md")]
FILES += [HERE/("test_"+name+".py") for name in REGRESSION]


def evaluate(part):
    ctx.prec = 128
    if part == "tests":
        return tests(__package__+".test_clock_fourth")
    if part == "regression":
        return tests(*[__package__+".test_"+k for k in REGRESSION])
    if part == "comparison":
        return checks.comparisons()
    if part == "profiles":
        return checks.stationary()
    mode, arg = part.split("-", 1)
    if mode == "example":
        ctx.prec = int(arg)
        return dict(flags=[], version=flint.__version__,
                    enclosure={k: v.str(32) for k, v in f.example().items()})
    if mode == "sign":
        ctx.prec = 88
        return f.cover(int(arg), 16)
    return side.trial(arg, mode == "fine")


def review(rows):
    flags = []
    audit = dict(flags=flags, sidebands={})
    signs = [rows[f"sign-{i}"] for i in range(16)]
    audit["covered"] = all(r.get("segment") == [i, 16] for i, r in enumerate(signs))
    audit["boxes"] = sum(r["passed"] for r in signs)
    ctx.prec = 160
    lo, hi = [rows["example-"+b]["enclosure"] for b in ("128", "224")]
    for name in hi:
        if not arb(lo[name]).overlaps(arb(hi[name])):
            flags.append("precision "+name)
    if not (0 < arb(hi["J"]) < arb(hi["A"]) and
            arb(hi["far_dR"]) < arb(hi["near_dR"]) < arb(hi["exact_dR"]) < arb(hi["original_dR"]) < 0
            and arb(hi["printed_dK"]) < 0 and arb(hi["near_dK"]) < 0):
        flags.append("signs or controls")
    panels = json.loads((HERE/"clock_directions_results.json").read_bytes())["panels"]
    for part in ("uniform", "uniform-half", "diagonal", "0.16", "0.08", "0.04"):
        coarse, fine = [rows[mode+"-"+part] for mode in ("coarse", "fine")]
        v = fine["values"]
        change = max(abs(x-coarse["values"][k]) for k, x in v.items())
        row = audit["sidebands"][part] = dict(change=change)
        if not (change < 5e-8 and fine["leakage"] < 2e-8):
            flags.append(part+" refinement")
        if part == "diagonal":
            row["worst"] = max(abs(x-1) for x in v.values())
            if not row["worst"] < 5e-9:
                flags.append("diagonal")
        elif part.startswith("uniform"):
            row["error"] = fine["fourth"]-float(arb(hi["A"]))
            if not abs(row["error"]) < .05:
                flags.append(part+" extrapolation")
        else:
            old = panels["matched_384"][part]
            expected = {k: old[k]["delta"] for k in ("lower", "upper", "target")}
            expected["ordinary"] = panels["base_384"][part]["target"]["delta"]
            row["errors"] = {k: v[k]-x for k, x in expected.items()}
            if not (max(map(abs, row["errors"].values())) < 3e-10
                    and v["lower"]*v["upper"] < 0 and v["target"] < 0
                    and abs(v["near"]) > abs(v["target"])):
                flags.append(part+" direction")
    return audit


if __name__ == "__main__":
    run("clock-fourth", PARTS, FILES, evaluate, review)
