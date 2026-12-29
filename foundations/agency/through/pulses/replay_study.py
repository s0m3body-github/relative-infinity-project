"""Replay each registered experiment on separate workers, publish checks only."""
from .batch import submit
from .reproduce import STUDIES, calculate, verify
from .verify_design import check

SHARDS = dict(pairs=12,lags=8,cost=2,precision=1,design=4,sleep=5)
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
                independent_bound=check(),
                comparisons=sum(r["arms"] for r in checked.values()),
                tests=sum(r["tests"] for r in checked.values()))


if __name__=="__main__":
    files = ["pulse"+k+".json" for k in STUDIES]
    submit("pulsereplay",[str(i) for i in range(1,len(PARTS))],
           ["reproduce.py","../reproduce.py","verify_design.py",*files],evaluate,review)
