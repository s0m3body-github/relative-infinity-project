"""Price the single cell at different deadlines and near the exact corruption boundary."""
from fractions import Fraction as F

from .batch import plain, submit, tests
from .codes import edge, enumerate_codes
from .reset import B, strategy
from ..reliance.channel import EVENT, CORRECT

SLIPS = ([edge()*F(i,8) for i in range(17)]+
         [edge()-F(1,10**18),edge()+F(1,10**18),F(1,1000),F(1,100),F(1,2)])
PARTS = [f"e{i}" for i in range(len(SLIPS))]+[
    f"{n}{h}" for h in range(16,24) for n in range(1,4)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.calibration.test_codes")
    if k[0]=="e":
        n,h,slip = 2,18,SLIPS[int(k[1:])]
    else:
        n,h,slip = int(k[0]),int(k[1:]),F(0)
    flags = []
    z = enumerate_codes(h,n,slip)
    name,act = z["accuracy"],z["delivery"]
    ref = strategy(h,"full",True)
    if not name[0]<=ref["range"][1] or not name[1]<=act[1]<=ref["value"]:
        flags.append("upper")
    if h==18:
        if bool(z["win_count"])!=(n>1 and slip<edge()):
            flags.append("threshold")
        if not slip and n>1 and (act[1]!=ref["value"] or z["joint"]!=(n==3)):
            flags.append("joint")
    return plain(dict(flags=flags,h=h,n=n,slip=slip,**z,full=ref["value"],
                      price=1-B**(h+2)/act[1],delivery_difference=float((act[1]-name[1])*EVENT*CORRECT)))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = {}
    for h in range(16,24):
        levels = [rows[f"{n}{h}"] for n in range(1,4)]
        values = [F(z["delivery"][1]) for z in levels]
        if values!=sorted(values):
            flags.append(["storage",h])
        report[h] = [z["joint"] for z in levels]
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),
                threshold=str(edge()),approx=float(edge()),joint=report,binary=rows["218"],
                ternary=rows["318"],programs=sum(rows[k]["programs"] for k in PARTS))


if __name__=="__main__":
    submit("bituse",PARTS,["signmix.json","bit-plan.md","reset-plan.md","reset.py",
                            "test_codes.py","codes.py"],evaluate,review)
