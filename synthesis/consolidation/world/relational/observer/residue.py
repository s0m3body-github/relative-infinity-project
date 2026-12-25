"""One predicate on a ten-bit residue. Precision costs of an analog alternative."""
from fractions import Fraction as F
from math import gcd
from . import queries, program as p
from ..reflector.batch import run, tests

HERE = p.HERE
FILES = p.FILES+[HERE/f for f in ("program.py","test_residue.py","observer-program.json",
    "regeneration-protocol.md","regeneration-push.json","observer-fabrication.json")]
R = queries.ordered(1024)
UNIT = 100000
LOW,MID,HIGH = 1041070,1041074,1041078
PARTS = ["tests","beyond","ideal","stage-survival","control","jitter"]+[f"counts-{i}" for i in range(50)]


def advance(s,p,q):
    s += p
    return s-q if s>=q else s


def hit(s,q):
    return int(25*s<=q or 337*(q-s)<=6*q)


def angle(s,q):
    return ((360*s+176*q)%(360*q)-180*q)*UNIT


def distances(d,q,lo,hi):
    if abs(d)<lo*q:
        return lo*q+d,lo*q-d
    if abs(d)<=hi*q:
        raise ArithmeticError("unresolved angular sign")
    opposite = (360*UNIT-hi)*q-abs(d)
    forward = abs(d)-hi*q
    return (forward,opposite) if d>0 else (opposite,forward)


def record(i):
    f = R[i]
    p0,q = f.numerator,f.denominator
    s = 0
    limits = [[1,1,None] for _ in range(6)]
    fragile = []
    failures = []
    for n in range(p.H+1):
        d = angle(s,q)
        y = int(queries.c.bit(p0,q,n))
        if s!=n*p0%q or y!=hit(s,q):
            failures.append(n)
        if 25*s==q or 337*(q-s)==6*q:
            fragile.append([n,s,25*s==q])
        if n>0:
            den = 20*UNIT*n*q
            opts = distances(d,q,LOW,HIGH)+distances(d,q,MID,MID)
            other = (distances(d,q,HIGH,HIGH) if y else distances(d,q,LOW,LOW))
            for z,a in enumerate(opts+other):
                b,c,_ = limits[z]
                if a*c<b*den:
                    limits[z]=[a,den,n]
        s = advance(s,p0,q)
    return dict(rank=i,p=p0,q=q,limits=limits,fragile=fragile,failures=failures)


def outside():
    examples = []
    for q in range(1025,2049):
        choices = [p for p in range(11*q//200,101*q//1800+1)
                   if 200*p>=11*q and gcd(p,q)==1]
        if not choices:
            continue
        for s in (q//25+1,q-6*q//337-1):
            d = abs(angle(s,q))
            if d<LOW*q and not hit(s,q):
                p0 = choices[0]
                n = next(i for i in range(q) if i*p0%q==s)
                examples.append([p0,q,n,s])
    return dict(examples=examples,flags=[] if examples else ["scope"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_residue")
    if part=="beyond":
        return outside()
    if part in ("control","jitter","ideal","stage-survival"):
        return queries.evaluate(part)
    rows = [record(i) for i in range(int(part.split("-")[1]),len(R),50)]
    return dict(rows=rows,flags=[a["rank"] for a in rows if a["failures"]])


def review(rows):
    a = sorted((t for z in rows.values() for t in z.get("rows",[])),key=lambda t:t["rank"])
    def limit(i):
        gap,r,n = min((F(u,v),t["rank"],n) for t in a for u,v,n in [t["limits"][i]])
        return dict(rank=r,n=n,exact=str(gap),gain=float(gap))
    return dict(trials=len(a)*(p.H+1),cycles=sum(t["q"] for t in a),
                equality=[sum(t[2]==b for z in a for t in z["fragile"]) for b in (True,False)],
                negative=[limit(i) for i in (0,2,4)],positive=[limit(i) for i in (1,3,5)],
                flags=[] if len(a)==353 and sum(t["q"] for t in a)==241169 else ["size"])


if __name__=="__main__":
    run("observer-residue",PARTS,FILES,evaluate,review)
