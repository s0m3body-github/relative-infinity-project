"""An optimum over every two-state program with time-dependent updates."""
from fractions import Fraction as F
from .batch import submit,tests
from .bit import ceiling, full, optimal, verify, exhaustive

CONTRAST = tuple(F(i,10) for i in range(11))
PERSIST = (F(-1),F(-3,4),F(0),F(1,2),F(3,4),F(9,10),F(19,20),F(99,100),F(1))
PARTS = [str(n) for n in range(len(CONTRAST)*len(PERSIST))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.keeper.test_bit")
    i,j = divmod(int(k),len(PERSIST))
    v,c = CONTRAST[i],PERSIST[j]
    vals = optimal(v,c,16)
    upper = full(v,c,16)
    lim = ceiling(v,c)
    flags = []
    if exhaustive(v,c,4)!=vals[3][0]:
        flags.append("programs")
    rows = []
    for t,((d,word,n),bayes) in enumerate(zip(vals,upper),1):
        if not v<=d<=min(bayes,lim) or verify(v,c,word)!=d:
            flags.append(t)
        rows.append(dict(n=t,vertex=n,best=str(d),value=float(d),word=word,
                         all_records=float(bayes),exact=str(bayes)))
    return dict(flags=flags,v=str(v),c=str(c),limit=str(lim),rows=rows)


def review(rows):
    a = [rows[k] for k in PARTS]
    base = next(x for x in a if x["c"]=="1" and x["v"]=="7/10")
    return dict(flags=[] if base["limit"]=="14/17" else ["ceiling"],
                tests=rows["tests"]["tests"],cases=len(a),depth=16,
                vertices=max(w["vertex"] for x in a for w in x["rows"]),
                four_per_case=16**4,base=base["rows"][-1])


if __name__=="__main__":
    submit("bit",PARTS,["bit.py","test_bit.py"],evaluate,review)
