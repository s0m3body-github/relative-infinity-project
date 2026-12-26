"""Check the direct scattering data without reading the first certificate."""
import json
from pathlib import Path
import flint
from . import spectral as s

PARTS = (["tests", "input"]+[f"disk-{i}" for i in range(s.DFT//4)]
         +[f"axis-{i}" for i in range(s.AXES)])
HERE = Path(__file__).parent
FILES = [HERE/k for k in ("spectral.py", "test_balls.py", "protocol.md", "forecast-push.json", "field.json")]


def evaluate(part):
    if part == "tests":
        from synthesis.consolidation.world.relational.reflector.batch import tests
        return tests(__package__+".test_balls")
    row = dict(flags=[], version=flint.__version__)
    if part == "input":
        row.update(K=s.normalize().str(24), labels=s.linear())
    else:
        task, ix = part.split("-")
        i = int(ix)
        row["data"] = s.axis(i) if task == "axis" else [s.disk(j) for j in range(4*i, 4*i+4)]
    return row


def review(rows):
    flags = []
    versions = {row["version"] for key, row in rows.items() if key != "tests"}
    if len(versions) != 1 or rows["input"]["labels"] != [149, 10]:
        flags.append("input")
    result = dict(flags=flags)
    try:
        count = s.winding([rows[f"axis-{i}"]["data"] for i in range(s.AXES)])
        result["winding"] = count
        if count != 2:
            flags.append("winding")
    except ArithmeticError as e:
        flags.append(str(e))
    try:
        data = [z for i in range(s.DFT//4) for z in rows[f"disk-{i}"]["data"]]
        result["panels"], result["endpoints"] = s.branch(data)
        field = json.loads((HERE/"field.json").read_text())
        if field["flags"]:
            flags.append("field controls")
        result["differences"] = {}
        for j, reading in result["endpoints"].items():
            trial = field["results"][j+"-80"]
            speed = s.arb(trial["speed"])-s.arb(reading["speed"])
            charge = s.arb(trial["history"][-1][-1])-s.arb(reading["charge"])
            result["differences"][j] = [speed.str(12), charge.str(12)]
            if not (abs(speed) < s.arb(".002") and abs(charge) < s.arb(".04")):
                flags.append("direct evolution "+j)
    except ArithmeticError as e:
        flags.append(str(e))
    return result


if __name__ == "__main__":
    from synthesis.consolidation.world.relational.reflector.batch import run
    run("hidden-balls", PARTS, FILES, evaluate, review)
