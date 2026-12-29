"""Audit the order obstruction independently of the discovery search."""
from .batch import submit,tests
from .depth import exhaust,family

PARTS = [str(n) for n in range(44)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_depth")
    n = int(k)
    return exhaust(*divmod(n,7)) if n<35 else family(n-33)


def review(rows):
    a = [rows[k] for k in PARTS[:35]]
    b = [rows[k] for k in PARTS[35:]]
    scans = sum(v["maps"] for v in a)
    def total(key):
        return [sum(r[key][j] for r in a) for j in (0,1)]
    d = total("ambiguous")
    return dict(flags=[] if scans==65536 and d[0] and not d[1] else ["depth"],
                tests=rows["tests"]["tests"],maps=scans,ambiguous=d,
                profiles=total("profiles"),cases=b)


if __name__=="__main__":
    submit("lightdepth",PARTS,["challenge.md","depth.py","test_depth.py"],evaluate,review)
