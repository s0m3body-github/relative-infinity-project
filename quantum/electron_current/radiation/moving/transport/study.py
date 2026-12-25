"""One study with a complete reduction. The data in reference/ are external inputs."""
from contextlib import redirect_stdout
import csv
from io import StringIO
from pathlib import Path
import runpy
import sys
import tempfile
import traceback

from . import model, precision
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
REFERENCE = HERE/"reference"
GRID = REFERENCE/"RI_binding_grid.csv"
CHECKER = REFERENCE/"RI_binding_check.py"
FILES = [GRID, CHECKER, HERE/"precision.py", HERE/"model.py", HERE/"test_transport.py",
         HERE.parent/"transport-protocol.md", HERE.parent/"transport-push.json"]
MASS = (.2, .5, .8)
BINDING = (.005, .02)
LAWS = {"second": (2, "plain"), "fourth": (4, "plain"),
        "sixth": (6, "plain"), "space": (6, "space")}
SERIES = {"four-low": ("light", "fourth", ".35"), "four-high": ("light", "fourth", "1"),
          "six-low": ("light", "sixth", ".35"), "six-high": ("light", "sixth", "1"),
          "equal": ("equal", "sixth", "1"), "charge": ("light", "charge", ".25")}
PARTS = ["tests", "replay", *SERIES, *(f"grid-{i}-{j}-{n}" for i in range(3)
         for j in range(2) for n in range(2, 7)), *(f"current-{n}" for n in range(2, 7))]


def read_grid(path):
    rows = {}
    with path.open(newline="") as src:
        for record in csv.DictReader(src):
            r = {k: float(v) for k, v in record.items()}
            key = tuple(r[k] for k in ("m1", "B", "inv_h", "c", "P"))
            if key in rows or r["m2"] != 1-r["m1"]:
                raise ValueError("ambiguous reference")
            rows[key] = r
    if len(rows) != 120:
        raise ValueError("incomplete reference")
    return rows


def replay():
    output, args = StringIO(), sys.argv
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"repeat.csv"
        try:
            sys.argv = [str(CHECKER), "--csv", str(path)]
            with redirect_stdout(output):
                runpy.run_path(str(CHECKER), run_name="__main__")
        except Exception:
            return dict(lines=output.getvalue().splitlines(), flags=[traceback.format_exc()])
        finally:
            sys.argv = args
        issued, repeat = read_grid(GRID), read_grid(path)
        errors = {k: max(abs(r[k]-repeat[key][k]) for key, r in issued.items())
                  for k in next(iter(issued.values()))}
    return dict(lines=output.getvalue().splitlines(), changes=errors,
                flags=[k for k, v in errors.items() if not v < 1e-9])


def grid(i, j, n):
    m, B, inv = MASS[i], BINDING[j], 2**n
    original = read_grid(GRID)
    row = dict(m=m, B=B, inv=inv, flags=[])
    for key, (order, term) in LAWS.items():
        pair = model.Pair(m, B, inv, order, term)
        states = []
        for p in (.35, 1.):
            try:
                state = pair.state(p)
            except ValueError as exc:
                states.append(dict(p=p, missing=str(exc)))
                row["flags"].append([key, p, str(exc)])
                continue
            if order <= 4:
                ref = original[m, B, inv, 0. if order == 2 else 1/6, p]
                state["difference"] = [v-ref[k] for v, k in zip(
                    [state["energy"], *state["rates"]], ("energy", "charged", "neutral", "binding_rate"))]
                if not max(map(abs, state["difference"])) < 1e-9:
                    row["flags"].append([key, p, "reference"])
            if not state["probe_error"] < 1e-7 or state["matched"] is None:
                row["flags"].append([key, p, "probe or velocity"])
            states.append(state)
        row[key] = dict(coupling=pair.lam, states=states)
        if key == "fourth" and (i, j, inv) == (0, 1, 16):
            row["controls"] = pair.controls(1.)
    return row


def currents(n):
    inv = 2**n
    rows, flags = [], []
    for name in ("fourth", "sixth", "space", "both"):
        order, term = (6, "both") if name == "both" else LAWS[name]
        pair = model.Pair(.2, .02, inv, order, term)
        for Q in (0., .2, .5, 1.):
            goal = model.triangle(Q)
            for rest in (False, True):
                try:
                    row = pair.current(Q, rest)
                except ValueError as exc:
                    flags.append([name, Q, rest, str(exc)])
                    continue
                row.update(law=name, Q=Q, rest=rest, target=goal, error=row["form"]-goal)
                if (not abs(row["ward"]) < 1e-9 or (Q == 0 and not abs(row["form"]-1) < 1e-10)
                        or (inv == 64 and not abs(row["error"]) < 1e-7)):
                    flags.append([name, Q, rest, "current"])
                rows.append(row)
    return dict(inv=inv, currents=rows, flags=flags)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_transport")
    if part == "replay":
        return replay()
    if part in SERIES:
        return precision.series(*SERIES[part])
    if part.startswith("current-"):
        return currents(int(part.split("-")[1]))
    return grid(*map(int, part.split("-")[1:]))


def review(rows):
    flags, sums = [], {}
    groups = [v for k, v in rows.items() if k.startswith("grid-")]
    all_states = []
    for key in LAWS:
        by_inv = {}
        for inv in (4, 8, 16, 32, 64):
            states = [r for g in groups if g["inv"] == inv for r in g[key]["states"] if "missing" not in r]
            if len(states) != 12:
                flags.append([key, inv, "count"])
            if states:
                by_inv[str(inv)] = dict(
                    count=len(states), split=max(abs(r["split"]) for r in states),
                    mass=max(max(map(abs, r["residuals"][:2])) for r in states),
                    binding=max(abs(r["residuals"][2]) for r in states),
                    continuum=max(abs(r["dE_continuum"]) for r in states),
                    matched=max((abs(t-r["matched"]) for r in states if r["matched"] is not None
                                 for t in r["rates"]), default=None))
            all_states.extend(states)
        sums[key] = by_inv
    compared = [r for r in all_states if "difference" in r]
    currents = [r for k, v in rows.items() if k.startswith("current-") for r in v["currents"]]
    if (len(compared), len(all_states), len(currents)) != (120, 240, 160):
        flags.append("missing readings")
    return dict(grid=sums, cases=len(compared), probes=3*len(all_states), currents=len(currents),
                discrepancy=max((max(map(abs, r["difference"])) for r in compared), default=None),
                probe_error=max((r["probe_error"] for r in all_states), default=None),
                ward=max((abs(r["ward"]) for r in currents), default=None),
                bare=max((abs(r["bare"]) for r in currents), default=None),
                form=max((abs(r["error"]) for r in rows["current-6"]["currents"]), default=None),
                flags=flags)


if __name__ == "__main__":
    run("emitter-transport", PARTS, FILES, evaluate, review)
