"""Separate a retained bit from the question as an external memory."""
from fractions import Fraction as F
from .batch import plain, submit, tests
from .memory import scores

PARTS = list(map(str,range(33)))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.probes.test_memory","foundations.agency.probes.test_price")
    return plain(dict(flags=[],rows={str(t):scores(F(int(k),32),t) for t in (0,1)}))


def review(rows):
    report = {}
    for name in ("selector","locked","fixed"):
        records = [rows[k]["rows"][t][name] for k in PARTS for t in "01"]
        def count(a,c):
            return sum(F(z[a])<F(z[c]) for z in records)
        report[name] = dict(need_bit=count("bit","blank"),need_full=count("full","bit"),
            tag_use=count("tag","blank"),tag_loss=count("full","tag"),
            bare_use=count("bare","blank"),bare_loss=count("tag","bare"),
            tag_beats_open=count("tag","open"),bit_beats_open=count("bit","open"))
    return dict(flags=[],tests=rows["tests"]["tests"],report=report)


if __name__ == "__main__":
    submit("probememory",PARTS,["questions.py","price.py","memory.py","test_memory.py",
           "test_price.py","route-plan.md","probeprice.json"],evaluate,review)
