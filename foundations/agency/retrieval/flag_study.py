"""Check attainable decision value and price the second line including failed returns."""
from fractions import Fraction as F
from itertools import product

from .line import Route, optimize
from .batch import plain, submit, tests
from .flag import source, codes, decide, run

PLANS = [(F(1),v,F(1)) for v in (F(0),F(6,7)-F(1,65536),F(6,7),F(6,7)+F(1,65536),
                                 F(48,49),F(-1))]
PLANS += list(product((F(1),F(63,64),F(15,16)),(F(1),),
                      (F(1),F(255,256),F(127,128),F(63,64),F(31,32),F(3,4))))
GRID = list(product((F(0),F(1,8),F(1,4),F(1,2)),range(len(PLANS))))
PARTS = [f"r{i}" for i in range(len(GRID))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.retrieval.test_flag")
    z,idx = GRID[int(k[1:])]
    rho,v,s = PLANS[idx]
    path = Route(1,1,s=s,retention=rho)
    raw = source(path,v,0,0)
    flags = []
    for sign,b in product((0,1),repeat=2):
        if raw!=source(path,v,sign,b):
            flags.append("original polarity or sign leaked")
    x = abs(v)*rho**3
    bonus = F(7,256)*max(0,7*x-6)
    readings = [codes(raw,k) for k in (1,2,3)]
    for j,c in enumerate(readings):
        if c["guess"]!=(1+(F(7,8)*x if j else 0))/2 or c["live"]!=F(7,8)+j*bonus:
            flags.append(["ceiling",j])
    if bonus and len(readings[1]["attain"])!=4:
        flags.append("binary winners")
    if any((sum(w for (b,_,letter),w in raw.items() if b==bit and letter==0)!=F(1,16))
           for bit in (0,1)):
        flags.append("status correlation")
    arms = {}
    for name,n,double in (("constant",1,False),("binary",2,False),("flag",3,False),("priced",3,True)):
        w = decide(z,path,readings[n-1],double)
        record = run(w,z,path,v,0,5,double)
        if any(run(w,z,path,v,sign,m,double)!=record for sign,m in product((0,1),(5,6))):
            flags.append(["sign",name])
        if record["score"]!=w["score"] or record["paid"]!=w["paid"]:
            flags.append(["forward",name])
        arms[name] = dict(**record,trip=w["trip"])
        if name=="priced":
            policy = w
    ref = optimize(z,Route(1,1,s=s,turn=v*rho,retention=rho))
    if arms["binary"]["score"]!=ref["score"] or arms["flag"]["score"]<arms["binary"]["score"]:
        flags.append("binary reference")
    return plain(dict(flags=flags,z=z,case=idx,rho=rho,v=v,s=s,readings=readings,
                      arms=arms,policy=policy))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    def wins(a,b,field):
        return [k for k in PARTS if F(rows[k]["arms"][a][field])>F(rows[k]["arms"][b][field])]
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),
                strict={a+" over "+b+" "+f:wins(a,b,f) for a,b,f in
                        (("flag","binary","score"),("priced","binary","score"),
                         ("binary","priced","score"),("binary","priced","trip"),
                         ("binary","constant","score"))})


if __name__=="__main__":
    submit("replyflag",PARTS,["fold-plan.md","flag-plan.md","flag.py","test_flag.py"],
           evaluate,review)
