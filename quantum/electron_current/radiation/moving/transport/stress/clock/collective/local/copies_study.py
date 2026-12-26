"""Compare constituent interference to the same exposed and reference clocks."""
from pathlib import Path
import json
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..cavity.resolution import HERE as CAVITY, FILES as EARLIER, ORDERS
from . import copies as c

HERE = Path(__file__).parent
FILES = [*EARLIER, *(HERE/f for f in ("protocol.md", "forecast-push.json", "copies.py", "test_copies.py",
         "../cavity/resolution.py", "../cavity/resolved.json"))]
PARTS = ["tests", "control"]+[f"{kind}-{i}-{n}" for kind in ("local", "internal")
         for i in range(3) for n in ORDERS]
WITNESS = "local-shared-1-prepared-32"


def evaluate(part):
    if part in ("control", "tests"):
        name = __package__+".test_copies" if part == "tests" else __package__.rsplit(".", 1)[0]+".cavity.test_resolution"
        return tests(name)
    kind, i, n = part.split("-")
    i, n = int(i), int(n)
    pair, work, p = c.apparatus(kind, i, n)
    gap = pair[1]["e"][0]-pair[0]["e"][0]
    previous = json.loads((CAVITY/"resolved.json").read_bytes())["results"][part]
    history = json.loads((CAVITY/"motion.json").read_bytes())["results"]
    controls = {key: c.read(pair, p, c.control(pair, key)) for key in ("sudden", "multiplier", "frozen")}
    controls["same"] = c.read(pair, p, c.control(pair, "sudden"), c.control(pair, "sudden"))
    cases, diffs, flags = {}, [], []
    for key, old in previous["cases"].items():
        scale = old[0]["scale"]
        probe, reference = c.responses(pair, history[key], scale)
        a = c.read(pair, p, probe, detailed=key == WITNESS)
        b = c.read(pair, p, reference, detailed=False)
        ab = c.read(pair, p, probe, reference, detailed=key == WITNESS)
        entry = dict(flat=a, far=b, relative=ab, scale=scale, shots=c.shots(ab, gap, scale))
        cases[key] = entry
        for row, control in zip((a, b), old):
            diag = control["results"]["8"]["values"]["diagonal"]
            diffs.append(max(abs(np.subtract(row["joint"], diag))))
        diffs.append(max(abs(np.subtract(a["joint"], b["joint"])-ab["joint"])))
    readings = [case[label] for case in cases.values() for label in ("flat", "far", "relative")]
    err = np.max([c.errors(r) for r in [*readings, *controls.values()]], axis=0)
    if max(*err, *diffs) > 1e-6 or len(cases) != 8:
        flags.append("replay")
    if any(w["energy"] < w["threshold"] or w["mass"] >= w["threshold"] for w in work):
        flags.append("quench")
    if (max(abs(v) for v in controls["same"]["joint"]) > 1e-7 or
            any(r[gate] is not None for r in readings for gate in ("charged", "blocked"))):
        flags.append("contrast")
    if kind == "local" and i == 2:
        prior = previous["cases"][WITNESS][0]["results"]["8"]["values"]
        if prior["ordinary"][-1] <= .01 or cases[WITNESS]["flat"]["joint"][-1] >= -.01:
            flags.append("sign")
    return dict(order=n, kind=kind, receiver=i, gap=gap, work=work, cases=cases, controls=controls,
                errors=err.tolist(), parent=max(diffs), flags=flags)


def review(rows):
    selected, flags, work = {}, [], {}
    for n in ORDERS:
        r = rows[f"local-2-{n}"]
        v = r["cases"][WITNESS]
        selected[n] = dict(flat=v["flat"]["joint"], far=v["far"]["joint"], relative=v["relative"]["joint"],
                           dark=v["relative"]["dark"]["111"], shots=v["shots"], shifted=v["flat"]["displaced"],
                           neutral=v["flat"]["neutral"], tilted=v["flat"]["tilted"],
                           sudden=r["controls"]["sudden"]["joint"], frozen=r["controls"]["frozen"]["joint"])
        work[n] = {k.rsplit("-", 1)[0]: sum(s["energy"]-s["mass"] for s in rows[k]["work"])
                   for k in PARTS if k.endswith("-"+str(n))}
    changes = []
    for lo, hi in zip(ORDERS, ORDERS[1:]):
        pairs = [(rows[k.rsplit("-", 1)[0]+"-"+str(lo)], rows[k]) for k in PARTS if k.endswith("-"+str(hi))]
        changes.append({op: max(max(abs(np.subtract(a["cases"][key]["relative"][op],
                                                      b["cases"][key]["relative"][op])))
                                for a, b in pairs for key in a["cases"])
                        for op in ("joint", "tilted", "neutral", "displaced")})
    return dict(selected=selected, changes=changes, work=work,
                maximum=max(max(*rows[k]["errors"], rows[k]["parent"]) for k in PARTS[2:]), flags=flags)


if __name__ == "__main__":
    run("scale-copies", PARTS, FILES, evaluate, review)
