"""Compare a single external boundary signal with untimed internal counters."""
from fractions import Fraction as F
from .batch import submit,tests
from .three import machine,counter,closed,run_boundary,correspondence
from .bit import ceiling

PERSIST = tuple(F(x) for x in ("0","1/2","3/4","9/10","19/20","99/100","1"))
V = tuple(F(x) for x in ("1/10","1/4","1/2","7/10","9/10"))
PARTS = [str(n) for n in range(len(PERSIST)*len(V))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.keeper.test_three")
    i,j = divmod(int(k),len(PERSIST))
    v,c = V[i],PERSIST[j]
    flags = []
    data = []
    for n in (4,8,12,16,24,32,64):
        blocks = []
        for step in range(1,min(11,n)+1):
            d = machine(v,c,n,step)
            if (d!=machine(v,c,n,step,-1) or
                    (c==1 and d!=closed(v,n//step,step))):
                flags.append([n,step])
            blocks.append(float(d))
        values = [float(counter(v,c,n,size)) for size in (2,3,4,5,8)]
        data.append(dict(n=n,pointer=correspondence(v,c,n),blocks=blocks,counters=values))
    value = machine(v,c,16,3)
    if c==1 and value!=run_boundary(v,16,3):
        flags.append("histories")
    if c==1 and v==F(7,10) and value<=max(ceiling(v,c),data[3]["pointer"]):
        flags.append("challenge")
    return dict(flags=flags,v=str(v),c=str(c),rows=data,three=str(value))


def review(rows):
    a = [rows[k] for k in PARTS]
    base = next(x for x in a if x["c"]=="1" and x["v"]=="7/10")
    return dict(flags=[],tests=rows["tests"]["tests"],cases=len(a),base=base["rows"][3],
                exact=base["three"],static_words=len(V)*2**17,
                drift=[[x["c"],x["rows"][3]["blocks"][2],x["rows"][3]["pointer"]]
                       for x in a if x["v"]=="7/10"])


if __name__=="__main__":
    submit("three",PARTS,["three.py","test_three.py","bit.py","clock.md","pointer.py",
                           "../twins/spin.py"],evaluate,review)
