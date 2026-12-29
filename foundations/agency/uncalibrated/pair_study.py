"""Two histories can imply the same law for all adjacent records and opposite purchases."""
from fractions import Fraction as F
from itertools import product
from .batch import plain,submit,tests
from .channel import PAIR,OLD,SIGNS,R,law,tv,likelihood,printed,decision,contrast

CATALOGUE = {"F":PAIR[0],"S":PAIR[1],"M":OLD[0],"P":OLD[1],
             "E":law(0,1),"T":law(1,1),"B":law(1,0)}
PARTS = [name+str(d) for name in CATALOGUE for d in range(1,9)]


def histories(v,first,program,a):
    rows = {}
    for x,y in product((-1,0,1),repeat=2):
        second = program[x+1]
        ticks,marks = [],[]
        prob = F(1)
        for t,(side,mark) in enumerate(((first,x),(second,y))):
            if mark:
                ticks.append(t)
                marks.append(mark*(a if side else 1))
                prob *= R
            else:
                prob *= 1-R
        rows[x,y] = prob*likelihood(v,ticks,marks)[0]
    if sum(rows.values())!=1:
        raise ArithmeticError("record mass")
    return rows


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.uncalibrated.test_channel","foundations.agency.drift.test_latch")
    name,d = k[0],int(k[1])
    v = CATALOGUE[name]
    counts = 0
    for times in ((0,d),(0,d,d+1),(0,1,d+1,d+2),(0,d,d,2*d),(0,1,2,2+d,3+d,4+d)):
        sums = {}
        for signs in product(SIGNS,repeat=len(times)):
            p,z = likelihood(v,times,signs)
            if p!=printed(v,times,signs):
                raise ArithmeticError("tape")
            rel = tuple(x*signs[0] for x in signs[1:])
            sums[rel] = sums.get(rel,F(0))+z
            counts += 1
        if any(sums.values()):
            raise ArithmeticError("residual polarity")
    joints = {}
    for signs in product(SIGNS,repeat=4):
        q = (signs[0]*signs[1],signs[2]*signs[3])
        joints[q] = joints.get(q,F(0))+likelihood(v,(0,d,d+1,2*d+1),signs)[0]
    if any(p!=(1+x*contrast(v,d))*(1+y*contrast(v,d))/4 for (x,y),p in joints.items()):
        raise ArithmeticError("shared reference")
    controls = 0
    if d==1 and name in "FM":
        other = PAIR[1] if name=="F" else OLD[1]
        for a,b,plan in product(SIGNS,(0,1),product((0,1),repeat=3)):
            if histories(v,b,plan,a)!=histories(other,b,plan,a):
                raise ArithmeticError("control")
            controls += 1
    return plain(dict(flags=[],records=counts,programs=controls,lag=contrast(v,d),
                      variation=tv(d),matched=tv(d,OLD),agree=decision(v),opposite=decision(v,s=-1)))


def review(rows):
    vals = {i:F(rows["F"+str(i)]["variation"]) for i in range(1,9)}
    return plain(dict(flags=[],tests=rows["tests"]["tests"],best=[i for i in vals if vals[i]==max(vals.values())],
                     tape=sum(rows[k]["records"] for k in PARTS),
                     programs=sum(rows[k]["programs"] for k in PARTS),
                     delta={z:rows[z+"1"]["agree"]["delta"] for z in CATALOGUE}))


if __name__=="__main__":
    submit("lawpair",PARTS,["test_channel.py"],evaluate,review)
