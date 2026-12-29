"""Check delayed reconstruction, later measurements and reset obstruction."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product, islice
from math import factorial
from .batch import submit,tests
from .lags import history_law, lost, moments, move, wire, solve

PARTS = [str(i) for i in range(30)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.pulses.test_lags")
    counts,uniform = Counter(),Counter()
    seen = {}
    starts = [(1,1,1,1,1,1),(3,2,1,0,1,4),(0,0,0,0,1,0)]
    for perm in islice(permutations(range(6)),int(k),None,len(PARTS)):
        for stay,start,rate in product((0,2,3),starts,(F(1),F(1,2),F(1,8))):
            p = move(perm,stay,4 if stay==3 else None)
            obs = wire(p,start,rate,16)
            if obs!=moments(p,start,rate,16):
                raise ArithmeticError("physical comparison")
            result = solve(obs[:12])
            if result!=solve(obs) or result[0]!=F(sum(start[4:]),sum(start)):
                raise ArithmeticError((perm,stay,start,rate,result))
            counts[str(result[1])] += 1
            if stay!=3:
                uniform[str(result[1])] += 1
            if result[1]==6 and not seen:
                seen = dict(order=perm,stay=stay,start=start,rate=str(rate),value=str(result[0]),
                            readings=list(map(str,obs)))
    paths = 0
    left,right = [lost(s) for s in (False,True)]
    for commands in islice(product(range(4),repeat=5),int(k),None,len(PARTS)):
        if history_law(*left,commands)!=history_law(*right,commands):
            raise ArithmeticError("singular control")
        paths += 1
    return dict(flags=[],ranks=counts,uniform=uniform,full=seen,commands=paths)


def review(rows):
    flags = []
    ranks = {str(r):sum(rows[p]["ranks"].get(str(r),0) for p in PARTS) for r in range(7)}
    total = sum(ranks.values())
    paths = sum(rows[p]["commands"] for p in PARTS)
    uniform = {str(r):sum(rows[p]["uniform"].get(str(r),0) for p in PARTS) for r in range(7)}
    if (total!=factorial(6)*27 or paths!=4**5 or not ranks["6"]
            or list(uniform.values())!=[0,1440,2736,2592,4608,1584,0]):
        flags.append("coverage")
    left,right = [lost(s) for s in (False,True)]
    signals = [solve(wire(p,v,F(1)))[0] for p,v in (left,right)]
    erased = [solve(wire(move(tuple(range(6)),0),v,F(0)))[0] for _,v in (left,right)]
    if signals!=[0,0] or erased!=[0,0]:
        flags.append("instant loss")
    example = next((rows[k]["full"] for k in PARTS if rows[k]["full"]),{})
    return dict(flags=flags,tests=rows["tests"]["tests"],ranks=ranks,uniform=uniform,
                ensembles=total,commands=paths,full=example,singular_truth=["0","1/2"],
                singular_fit=list(map(str,signals)),erased_fit=list(map(str,erased)))


if __name__=="__main__":
    submit("pulselags",PARTS,["challenge.md","lags.py","test_lags.py","../tag.py"],evaluate,review)
