"""Instrument and reference checks on both actual visits and coherent returns."""
from math import pi
from .batch import submit,tests
from .slot import check,history,arbitrary

PARTS = [str(n) for n in range(49)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.imprint.test_slot")
    i = int(k)
    a = check(pi*i/96)
    probe = arbitrary(3300+i,3+i%3,192)
    visit = history(1+i//7,i%7)
    error = max(a["error"],probe["gap"])
    return dict(flags=visit["flags"]+([] if error<1e-11 else ["slot"]),instrument=a,
                visits=visit,general=probe,error=error)


def review(rows):
    a = [rows[k] for k in PARTS]
    return dict(flags=[],tests=rows["tests"]["tests"],cases=len(a),
                split=sum(x["general"]["tests"] for x in a),
                histories=sum(x["visits"]["branches"] for x in a),
                scores=a[0]["visits"]["scores"],error=max(x["error"] for x in a),
                controls=[x["instrument"] for x in a[::24]])


if __name__=="__main__":
    submit("slot",PARTS,["slot.py","test_slot.py","../keeper/audit.py","../keeper/wire.py",
           "../keeper/bit.py","../twins/route.py","../twins/spin.py","../feedback/echo.py",
           "../photons/pixels.py"],evaluate,review)
