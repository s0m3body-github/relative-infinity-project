"""Registered challenge on two sets of N2 windows, without a report comparison."""
from collections import Counter
import json
from rip_queue.science import dataset
from .batch import submit,tests
from .turns import average,person
from ..pulses.acquire import INDEX

FILES = json.loads(INDEX.read_text())
PARTS = sorted({key.split("-")[0] for key in FILES})


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.feedback.test_turns",
                     "foundations.agency.through.pulses.test_sleep")
    keys = [(key,v) for key,v in FILES.items() if key.split("-")[0]==k]
    return person(keys,dataset("agency-n2"))


def cohort(rows,keys):
    rates = average(rows[k]["rates"] for k in keys)
    pairs = list(zip(rates[::2],rates[1::2]))
    spaced = average(pairs[1:])
    adjacent = pairs[0]
    return dict(people=len(keys),runs=sum(rows[k]["runs"] for k in keys),spaced=spaced,
                adjacent=adjacent,rejected=[v[1]>=40 for v in (spaced,adjacent)],
                by_gap=[list(x) for x in pairs])


def review(rows):
    counts = Counter(v["edf"] for v in FILES.values())
    reject = {key.split("-")[0] for key,v in FILES.items() if counts[v["edf"]]>1}
    full = cohort(rows,PARTS)
    primary = cohort(rows,[k for k in PARTS if k not in reject])
    flags = [] if (full["people"],full["runs"],primary["people"])==(39,287,37) else ["cohort"]
    return dict(flags=flags,tests=rows["tests"]["tests"],primary=primary,full=full)


if __name__=="__main__":
    submit("loopturns",PARTS,["turns.py","test_turns.py","screen.md","../pulses/windows.json",
            "../pulses/acquire.py","../pulses/sleep.py","../pulses/test_sleep.py","../screen.py",
            "../audit.py","../../../../rip_queue/datasets/agency-n2.sha256"],evaluate,review)
