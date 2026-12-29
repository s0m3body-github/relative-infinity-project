"""Replay each registered experiment on separate workers, publish checks only."""
from .batch import submit
from .reproduce import STUDIES, calculate, verify

SHARDS = dict(gain=3,split=12,lamp=7,echo=16,drift=7,bounds=4,turns=10,spectrum=10)
PARTS = [(k,i) for k in STUDIES for i in range(SHARDS[k])]


def evaluate(part):
    name,i = PARTS[0 if part=="tests" else int(part)]
    rows = calculate(name,i,SHARDS[name])
    return dict(flags=[k for k,v in rows.items() if v["flags"]],name=name,rows=rows)


def review(arms):
    checked = {}
    for key in STUDIES:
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
    files = ["loop"+k+".json" for k in STUDIES]
    submit("loopreplay",[str(i) for i in range(1,len(PARTS))],
           ["reproduce.py","../reproduce.py",*files],evaluate,review)
