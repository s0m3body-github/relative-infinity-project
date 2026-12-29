"""Faults, duplicate-world controls and the required reliability of the working bit."""
from fractions import Fraction as F
from .batch import plain, submit, tests
from .freeze import published, frozen, center, GATES
from .latch import cycle
from .router import combine

MODES = ("normal","write","wire","read","match","within")
PARTS = [k+w+t for k in ("1200","1400") for w in "01" for t in MODES]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.probes.test_latch","foundations.agency.probes.test_freeze")
    args = k[:4],int(k[4]),k[5:]
    x = cycle(*args,False)
    if x!=cycle(*args,True):
        raise ArithmeticError("ticket reproduction")
    return plain(dict(flags=[],out=x))


def review(rows):
    report = {}
    for k in ("1200","1400"):
        q = center(k)[0]
        limit = F(published(k)["reference"])
        def pair(mode):
            return [tuple(map(F,rows[k+w+mode]["out"])) for w in "01"]
        data = {t:combine(*pair(t),q) for t in MODES}
        base = data["normal"]
        if base[0]<=limit or data["match"][0]>limit:
            raise ArithmeticError("unlinked")
        for u,v in zip(pair("normal"),pair("within")):
            if u[2:]!=v[2:]:
                raise ArithmeticError("wrong regime")
        if data["match"][2:]!=base[2:] or any(v[2]!=base[2] for v in data.values()):
            raise ArithmeticError("unmatched")
        effects = {}
        for tag,v in data.items():
            delta = base[0]-v[0]
            cut = (base[0]-limit)/delta if delta>0 else None
            effects[tag] = dict(loss=delta,survival=v[1]-base[1],cut=cut,
                                display=float(cut) if cut else None,
                                gain=float(GATES*(v[0]-limit)))
        report[k] = dict(rows=data,margin=base[0]-limit,effects=effects,entries=len(frozen(k)))
    return plain(dict(flags=[],tests=rows["tests"]["tests"],report=report))


if __name__ == "__main__":
    submit("probebit",PARTS,["questions.py","price.py","router.py","route-plan.md",
           "probeprice.json","proberouter.json","freeze-plan.md","freeze.py","test_freeze.py",
           "probefreeze.json","bit-plan.md","latch.py","test_latch.py"],evaluate,review)
