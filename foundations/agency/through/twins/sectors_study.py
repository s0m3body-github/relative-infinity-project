"""Repeat a read, switch the setting or measure the occupied sector."""
from .batch import submit,tests
from .sectors import allocation,sequence

PARTS = [str(n) for n in range(41)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.twins.test_sectors")
    i = int(k)
    return allocation(i,24) if i<24 else sequence(i-24)


def review(rows):
    v = [rows[k] for k in PARTS]
    def total(key):
        return [sum(r[key][j] for r in v[:24]) for j in range(5)]
    both = total("support")
    return dict(flags=[] if both==[0,0,0,0,24] else ["capacity"],tests=rows["tests"]["tests"],
                configurations=total("counts"),both=both,examples=rows["32"]["examples"],
                error=max(r["error"] for r in v),tilts=17*65,resets=17)


if __name__=="__main__":
    submit("twinsectors",PARTS,["spin.py","sectors.md","sectors.py","test_sectors.py",
                               "forecast.md"],evaluate,review)
