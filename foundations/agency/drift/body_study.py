"""What can a paid receiver afford before it must deliver through the actuator?"""
from itertools import product
from pathlib import Path
from fractions import Fraction as F
import json

from .batch import plain, submit, tests
from .body import Life
from ..actuator.budget import waiting

PARTS = ["".join(map(str,row)) for row in product((7,8),(0,6,7,8),(6,8),(0,1),(0,1))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.drift.test_body","foundations.agency.actuator.test_budget")
    a,g,c,h,loop = map(int,k)
    life = Life((a,g,c,7),h,loop)
    old = {}
    if a==g==8 and h:
        fn = Path(__file__).parent.parent/"actuator"/"motorcost.json"
        old = json.loads(fn.read_text())["results"][str(c)+"1"+str(loop)]["rows"]
    rows = {}
    for n,e,m in product(range(1,5),range(1,9),range(1,9)):
        z,t = (e,m),f"{e}{m}{n}"
        blind = waiting(z,n,loop)
        seq = life.read(z,n,"IO","signed")
        seq_live = life.read(z,n,"IO","live")
        both = life.read(z,n,"IOB","signed")
        live = life.read(z,n,"IOB","live")
        paired = life.read(z,n,"B","signed")
        extra = life.read(z,n,"IO","signed",0)
        if (not both[0]>=live[0]>=seq_live[0]>=blind or not both[0]>=seq[0]>=seq_live[0]
                or not both[0]>=paired[0]>=blind or extra[0]<seq[0]
                or max(seq[6],both[6],paired[6])>blind):
            raise ArithmeticError(("access",k,t))
        if old and (list(map(str,seq[:5]))!=old[t]["active"] or str(blind)!=old[t]["skip"][0]
                    or str(seq_live[0])!=old[t]["available"][0]):
            raise ArithmeticError(("changed previous",k,t))
        rows[t] = [blind,seq_live[0],seq[0],paired[0],live[0],both[0],extra[0]]
        if n>1 and e==m==8 or seq[0]>seq_live[0] or both[0]>live[0]:
            rows[t].append(dict(seq=seq,both=both,extra=extra,
                            first=life.solve(z,n,life.home,"IOB","signed",1)[1]))
    return plain(dict(flags=[],rows=rows))


def review(rows):
    report = {}
    for suffix in ("00","01","10","11"):
        tab = [(k,t,list(map(F,v[:7]))) for k in PARTS if k.endswith(suffix)
               for t,v in rows[k]["rows"].items()]
        data = {}
        for label,i,j in [("seq",2,0),("messages",2,1),("parallel",5,2),("react",5,4),
                          ("mix",5,3),("power",6,2),("any",5,0)]:
            deltas = [(v[i]-v[j],k,t) for k,t,v in tab]
            data[label] = [sum(x>0 for x,k,t in deltas),max(deltas)]
        report[suffix] = data
    return plain(dict(flags=[],tests=rows["tests"]["tests"],cases=sum(
                  len(rows[k]["rows"]) for k in PARTS),report=report))


if __name__=="__main__":
    submit("driftbody",PARTS,["design.py","body.py","test_body.py","../actuator/test_budget.py"],
           evaluate,review)
