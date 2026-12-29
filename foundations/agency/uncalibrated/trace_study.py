"""Preserve or discard the individual sign. Separately supply or conceal the law."""
from fractions import Fraction as F
from .batch import plain,submit,tests
from .body import STARTS,forward,table
from .channel import PAIR
from .trace import Operator,agreement

MODES = ("relative","unknown","fast","slow")
PARTS = [str(n)+m for n in range(1,6) for m in MODES]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_trace","foundations.agency.uncalibrated.test_body")
    n,op = int(k[0]),Operator(k[1:])
    data = {}
    for z in STARTS:
        values = op.plan(z,(),n)
        if not (values[3]>=values[0]>=values[1]>=values[2]):
            raise ArithmeticError("access order")
        base = [sum((p*table(s)[i] for s,p in forward(z,"-"*n,0)[0].items()),F(0)) for i in (0,1)]
        data["".join(map(str,z))] = (*values,*base)
    return plain(dict(flags=[],data=data))


def review(rows):
    counts = {}
    for n in range(1,6):
        w = [rows[str(n)+m]["data"] for m in MODES]
        data = {}
        for k in w[0]:
            rel,raw,f,s = (list(map(F,v[k])) for v in w)
            oracle = [(x+y)/2 for x,y in zip(f,s)]
            if not all(rel[i]<=raw[i]<=oracle[i] for i in (0,1,3)):
                raise ArithmeticError("forgotten sign or type")
            if n==1 and raw[4]!=rel[3]:
                raise ArithmeticError("one mark supplied a label")
            data[k] = (rel[0]-raw[4],raw[0]-raw[4],oracle[0]-raw[5],
                       raw[1]-rel[1],raw[1]-raw[2],raw[3]-raw[5])
        labels = ("relativePaid","rawPaid","knownPaid","oneStream","donor","beatsGivenLaw")
        def describe(i):
            top = max(data,key=lambda k:data[k][i])
            return sum(r[i]>0 for r in data.values()),top,data[top][i]
        counts[n] = {label:describe(i) for i,label in enumerate(labels)}
    return plain(dict(flags=[],tests=rows["tests"]["tests"],cases=counts,
                      signed={s:agreement(PAIR,(s,)) for s in (-1,1)}))


if __name__=="__main__":
    submit("lawtrace",PARTS,["trace.py","body.py","test_trace.py","test_body.py","price-plan.md",
                            "lawbody.json"],evaluate,review)
