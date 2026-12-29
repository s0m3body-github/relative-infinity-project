"""Compare every corner with a recalibrated competing family and export the rules."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .freeze import box, frozen, transfer, published

DESIGNS = ("1200","1400")
PARTS = [k+str(j) for k in DESIGNS for j in range(4,18)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.probes.test_freeze","foundations.agency.probes.test_router")
    return plain(box(k[:4],int(k[4:])))


def review(rows):
    report = {}
    for k in DESIGNS:
        valid = [j for j in range(4,18) if rows[k+str(j)]["positive"]]
        if valid and valid!=list(range(min(valid),18)):
            raise ArithmeticError("nested boxes")
        t = transfer(k)
        if list(t[k])!=list(map(F,published(k)["window"])):
            raise ArithmeticError("training interval")
        report[k] = dict(powers=valid,transfer=t,table=frozen(k))
    return plain(dict(flags=[],tests=rows["tests"]["tests"],report=report,
                      identical=frozen("1200")==frozen("1400")))


if __name__ == "__main__":
    submit("probefreeze",PARTS,["questions.py","price.py","router.py","test_router.py",
           "route-plan.md","probeprice.json","proberouter.json","freeze-plan.md",
           "freeze.py","test_freeze.py"],evaluate,review)
