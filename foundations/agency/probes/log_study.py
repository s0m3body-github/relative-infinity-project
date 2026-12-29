"""Replay all three output interfaces on the same initial reserves and calibrations."""
from fractions import Fraction as F
from pathlib import Path
import json

from .batch import plain, submit, tests
from .log import assay

PARTS = list(map(str,range(33)))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.probes.test_log","foundations.agency.probes.test_memory")
    old = json.loads(Path(__file__).with_name("probememory.json").read_text())["results"][k]["rows"]
    data = plain({str(t):assay(F(int(k),32),t) for t in (0,1)})
    for t in "01":
        for tag in ("fixed","locked"):
            for key,prior in (("full","full"),("label","tag"),("blank","blank")):
                if data[t][tag][key]!=old[t][tag][prior]:
                    raise ArithmeticError("earlier receipt")
    return dict(flags=[],rows=data)


def review(rows):
    report = {}
    for family in ("fixed","equal","locked","both"):
        data = [(k,t,rows[k]["rows"][t][family]) for k in PARTS for t in "01"]
        def count(a,c):
            return sum(F(z[a])<F(z[c]) for k,t,z in data)
        report[family] = dict(exact_use=count("exact","label"),exact_loss=count("full","exact"),
            hidden_use=count("bare","blank"),peak=max((F(z["label"])-F(z["exact"]),k,t)
                                                       for k,t,z in data))
    return plain(dict(flags=[],tests=rows["tests"]["tests"],report=report))


if __name__ == "__main__":
    submit("probelog",PARTS,["questions.py","price.py","memory.py","log.py","test_log.py",
           "test_memory.py","probememory.json","route-plan.md","freeze-plan.md"],evaluate,review)
