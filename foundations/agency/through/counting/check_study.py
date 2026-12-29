"""Interleave old two-reader controls with new comparisons, then check every digest."""
import json
from pathlib import Path
from .batch import submit
from .reproduce import STUDIES,prior,calculate,verify
from ..imprint.check_study import SHARDS as OLD

SHARDS = dict(window=22,rate=12,walk=12,risk=10,**OLD)
PARTS = [(k,i) for k in SHARDS for i in range(SHARDS[k])]
LABELS = ["tests", *map(str,range(len(PARTS)-1))]


def check_manifest():
    root = Path("rip_queue")
    study = json.loads((root/"studies/agency-countingcheck.json").read_text())
    recipe = json.loads((root/"recipes/agency-countingcheck-run.json").read_text())
    if (study["stages"][0]["grid"]["part"] != LABELS or
            recipe["parameters"]["part"]["choices"] != LABELS):
        raise ValueError("the scheduler must name every shard exactly once")


def evaluate(part):
    name,i = PARTS[LABELS.index(part)]
    rows = calculate(name,i,SHARDS[name])
    return dict(flags=[k for k,v in rows.items() if v["flags"]],name=name,rows=rows)


def review(arms):
    checked = {}
    for key in SHARDS:
        rows = {}
        for trial in arms.values():
            if trial["name"]==key:
                if set(rows)&set(trial["rows"]):
                    raise ValueError("repeated part")
                rows.update(trial["rows"])
        checked[key] = verify(key,rows)
    return dict(flags=[k for k,v in checked.items() if v["flags"]],studies=checked,
                comparisons=sum(r["arms"] for r in checked.values()),
                tests=sum(r["tests"] for r in checked.values()))


if __name__=="__main__":
    check_manifest()
    files = ["counting"+k+".json" for k in STUDIES]
    files += ["../imprint/imprint"+k+".json" for k in prior.STUDIES]
    files += ["../keeper/keep"+k+".json" for k in prior.prior.STUDIES]
    files += ["../twins/twin"+k+".json" for k in prior.prior.prior.STUDIES]
    submit("check",LABELS[1:],
           ["reproduce.py","../reproduce.py","../twins/replay_study.py",
            "../twins/reproduce.py","../twins/batch.py",
            "../keeper/check_study.py","../keeper/batch.py","../keeper/reproduce.py",
            "../imprint/check_study.py","../imprint/batch.py","../imprint/reproduce.py",*files],evaluate,review)
