"""Identify the precise future erasures or live returns for which an old sign is useful."""
import json
from pathlib import Path
from fractions import Fraction as F
from .batch import plain,submit,tests
from .channel import PAIR
from .backup import check

PARTS = [str(x)+m for x in range(1,9) for m in ("fast","slow","unknown")]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_backup","foundations.agency.uncalibrated.test_trace")
    mode = k[1:]
    old = json.loads(Path(__file__).with_name("lawtrace.json").read_text())["results"]
    out = {}
    for y in range(1,9):
        name = k[0]+str(y)
        row = check((int(k[0]),y),{"fast":PAIR[:1],"slow":PAIR[1:],"unknown":PAIR}[mode])
        ref = list(map(F,old["1"+mode]["data"][name]))
        if (row["intact"],row["donor"])!=tuple(ref[1:3]) or max(row["intact"],row["wait"])!=ref[0]:
            raise ArithmeticError("controller disagreement")
        out[name] = row
    return plain(dict(flags=[],data=out))


def review(rows):
    states = {k:r for key in PARTS if key.endswith("unknown") for k,r in rows[key]["data"].items()}
    wins = [k for k,r in states.items() if F(r["intact"])>F(r["wait"])]
    return plain(dict(flags=[],tests=rows["tests"]["tests"],wins=wins,
                      same=[k for k in wins if states[k]["same"]],
                      backup=[k for k in wins if states[k]["backup"]==states[k]["intact"]],
                      use={k:sum(F(row["masks"][k])>0 for row in states.values())
                           for k in ("00","01","10","11")},
                      peak=states["38"],gain=format(float(F(states["38"]["intact"])-F(states["38"]["wait"])),".11g")))


if __name__=="__main__":
    submit("lawbackup",PARTS,["backup.py","body.py","trace.py","test_backup.py","test_trace.py",
                           "price-plan.md","lawtrace.json"],evaluate,review)
