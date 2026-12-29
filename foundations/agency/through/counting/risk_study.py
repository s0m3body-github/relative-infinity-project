"""Check a fair-source shortcut, rare failures and ordered unitary products."""
from .batch import submit,tests
from .risk import risk,stress

SIZES = (8,16,24,32,48,64,96,128,192,256,384,512,768,1024,1536,2048,3072,4096,6144,8192)
PARTS = list(map(str,range(len(SIZES)+40)))


def evaluate(part):
    if part=="tests":
        return tests("foundations.agency.through.counting.test_risk")
    i = int(part)
    if i<len(SIZES):
        rec = risk(SIZES[i])
    else:
        checks = [stress(4+2*(i%4),12800+10*i+j) for j in range(10)]
        rec = dict(error=max(r["error"] for r in checks),words=sum(r["words"] for r in checks),
                   xor=max(r["xor"] for r in checks),order=max(r["order"] for r in checks))
    return dict(flags=["bound"] if rec["error"]>1e-10 else [],**rec)


def review(rows):
    a = [rows[k] for k in PARTS]
    checks = a[len(SIZES):]
    return dict(flags=[] if all(r["xor"]>.01 and r["order"]>.001 for r in checks) else ["order"],
                tests=rows["tests"]["tests"],cases=len(SIZES)*7,words=sum(r["words"] for r in checks),
                error=max(r["error"] for r in a),primary=a[SIZES.index(1024)])


if __name__=="__main__":
    submit("risk",PARTS,["risk.py","test_risk.py","errors.md"],evaluate,review)
