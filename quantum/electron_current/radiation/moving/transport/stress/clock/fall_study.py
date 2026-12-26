"""Score signed motion, reciprocal work and the small-splitting limit separately."""
from math import pi
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .packets import hold, release
from .poles import M0

HERE = Path(__file__).parent
FILES = [HERE.parent/"rule.py", *(HERE/f for f in (
    "poles.py", "packets.py", "test_fall.py", "protocol.md", "forecast-push.json"))]
EXPS = (2, 3, 4)
PARTS = ["tests", *(f"hold-{e}-{v}" for e in EXPS for v in (0, 1, 2))]
PARTS += [f"ramp-{e}-{v}-{s}-{n}" for e in EXPS for v in (0, 2)
          for s in (64, 128) for n in (256, 512, 1024)
          if n < 1024 or (s == 128 and e == 2)]


def plateaus(e, v):
    result = hold(10.**-e, v)
    a, b, r = result["measured"]
    flags = []
    if v == 2 and max(abs(x-1) for x in (a, b, r)) >= 1e-5:
        flags.append("universal")
    if v == 0:
        if e == 2 and max(abs(a-1.00073620), abs(b-.99927495), abs(r+.99997916)) >= 1e-5:
            flags.append("frozen")
        if e != 2 and abs(r+1) >= .0001:
            flags.append("sign")
        if e == 4 and abs(result["product"]-4*pi/M0) >= .001:
            flags.append("limit")
    if abs(result["product"]-result["identity"]) >= .001 or result["check"] >= 1e-5:
        flags.append("identity")
    if v != 1 and result["force_error"] >= 1e-5:
        flags.append("work")
    return dict(result, flags=flags)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_fall")
    mode, *data = part.split("-")
    e, v, *grid = map(int, data)
    if mode == "hold":
        return plateaus(e, v)
    row = release(10.**-e, v, *grid)
    flags = []
    if row["reversal"] > 1e-6 or any(h[1]["even"] >= 0 or h[2]["even"] <= 0
                                      for h in row["samples"]):
        flags.append("sign")
    if row["conservation"] >= 1e-8 or row["inertia_error"] >= 1e-5:
        flags.append("flat")
    return dict(row, flags=flags)


def review(rows):
    flags, comparison = [], {}
    for e in EXPS:
        for v in (0, 2):
            label = f"{e}-{v}"
            hold_row = rows["hold-"+label]
            slopes = hold_row["alpha"]
            ramp = rows[f"ramp-{label}-128-512"]
            relative = ramp["split"]/(slopes[1]-slopes[0])-1 if not v else None
            error = max(abs(a-b) for a, b in zip(slopes, ramp["alpha"]))
            if error >= .0002 or (not v and abs(relative) >= .02):
                flags.append(label)
            comparison[label] = dict(R=hold_row["measured"][-1], fall=ramp["alpha"],
                                     error=error, split=ramp["split"], relative=relative,
                                     product=hold_row["product"], work=hold_row["force_error"])
    ramps = [r for k, r in rows.items() if k.startswith("ramp")]
    return dict(comparison=comparison, inertia=max(r["inertia_error"] for r in ramps),
                budget=max(r["conservation"] for r in ramps),
                reversal=max(r["reversal"] for r in ramps), flags=flags)


if __name__ == "__main__":
    run("bound-fall", PARTS, FILES, evaluate, review)
