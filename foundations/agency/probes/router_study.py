"""Check every paid improvement by installing the extremal physical strategies."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .router import GROUPS, DATA, compare, deterministic


PARTS = [k for k in sorted(DATA) if k!="tests"]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.probes.test_router","foundations.agency.probes.test_station")
    recorded = {}
    for t,z in DATA[k]["records"].items():
        for label in GROUPS:
            if F(z[label+"free"])<F(z[label+"pool"]):
                recorded[t+label] = compare(k,t,label)
    single = deterministic(k,"171") if k in ("1200","1400") else None
    return plain(dict(flags=[],records=recorded,single=single))


def review(rows):
    records = [(k,t,z) for k in PARTS for t,z in rows[k]["records"].items()]
    report = {}
    for label in GROUPS:
        active = [(k,t,z) for k,t,z in records if t[3:]==label]
        report[label or "selector"] = dict(cases=len(active),
            cut=sum(F(z["cut_loss"])>0 for k,t,z in active),
            survival=sum(min(map(F,z["survival"]))>0 for k,t,z in active),
            peak=max((F(z["birth"]),k,t) for k,t,z in active),
            bits=sorted(set(z["bits"][0] for k,t,z in active if z["bits"])))
    return plain(dict(flags=[],tests=rows["tests"]["tests"],report=report,
                 single={k:rows[k]["single"]["window"] for k in PARTS if rows[k]["single"]}))


if __name__ == "__main__":
    submit("proberouter",PARTS,["questions.py","price.py","router.py","test_router.py",
           "test_station.py","route-plan.md","probeprice.json"],evaluate,review)
