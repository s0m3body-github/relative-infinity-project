"""Launch each phase and pitch independently. Keep signed differences from the inputs."""
from pathlib import Path
import csv
import json
from . import field
from synthesis.consolidation.returns.pattern.compact.balls import wave
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(__file__).parent
PRIOR = Path(wave.__file__).parent
MESH = {"second": (10, 20, 40, 80), "fourth": (15, 30, 60, 90)}
PARTS = ["tests", "old-wave", "old-balls"] + [
    f"{method}-{m}-{i}" for method in ("fourth", "second")
    for m in reversed(MESH[method])
    for i in ((26, 28, 30) if method == "second" else (26, 27, 28, 29, 30, 0))]
FILES = [*(HERE/f for f in ("protocol.md", "field.py", "test_flight.py")),
         *(PRIOR/f for f in ("wave.py", "test_wave.py", "spectral.py", "test_balls.py", "field.json")),
         *sorted((HERE/"input").glob("*.csv")),
         "rip_queue/recipes/phase-flight-run.json","rip_queue/recipes/phase-flight-score.json",
         "rip_queue/studies/phase-flight.json"]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_flight")
    if part.startswith("old-"):
        return tests(wave.__package__+".test_"+part[4:])
    method, m, i = part.split("-")
    return field.trial(method, int(m), int(i), 600 if int(i) else 40)


def review(rows):
    flags, comparison, refinement = [], {}, {}
    archive = json.loads((PRIOR/"field.json").read_text())["results"]
    for m in (10, 20, 40):
        for suffix in (("", "b") if m > 10 else ("",)):
            with (HERE/"input"/f"hp{m}{suffix}.csv").open() as f:
                for r in csv.DictReader(f):
                    i = int(r["phase_units_pi_over_16"])
                    target = [float(r[f"X{x}"]) for x in field.SITES]
                    reading = (archive[f"{i}-{m}"]["sites"] if suffix else
                               rows[f"second-{m}-{2*i}"]["snapshots"][-1]["trap"])
                    diff = [u-v for u,v in zip(reading,target,strict=True)]
                    comparison[f"{m}{suffix}-{i}"] = diff
                    if max(map(abs,diff)) > 1e-7:
                        flags.append(f"comparison {m}{suffix}-{i}")
    exact = [rows[f"fourth-{m}-0"]["relative"] for m in MESH["fourth"]]
    if not all(x>y for x,y in zip(exact,exact[1:])) or exact[-1] >= .002:
        flags.append("travelling wave")
    for i in range(26,31):
        values = [rows[f"fourth-{m}-{i}"]["snapshots"][-1]["right"] for m in MESH["fourth"]]
        diff = [[a-b for a,b in zip(u,v)] for u,v in zip(values, values[1:])]
        refinement[i] = diff
        if max(map(abs,diff[-1])) >= .00006:
            flags.append(f"refinement {i}")
    return dict(flags=flags, errors=exact, input_signed=comparison, successive=refinement,
                worst_charge=max(t.get("drift",0.) for t in rows.values()),
                worst_symmetry=max(t.get("symmetry",0.) for t in rows.values()),
                tests={k:rows[k]["tests"] for k in PARTS[:3]})


if __name__ == "__main__":
    run("phase-flight", PARTS, FILES, evaluate, review)
