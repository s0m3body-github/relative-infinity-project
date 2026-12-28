"""What does the movement add to knowing you survived an attempt?"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

from .batch import plain, submit, tests
from .channel import UNIT, WAIT, counts, physical, EVENT, CORRECT

DRIFT = (0,F(1,128),F(1,98),F(1,32),F(1,16),F(7,100),F(1,14),F(1,2))
ERROR = (0,F(1,64),F(1,16),F(1,8),F(1,4),F(3,8),F(1,2),1)
GRID = list(product(DRIFT,ERROR))
PARTS = [f"p{i}" for i in range(len(GRID))]


def posterior():
    right,wrong = (counts(3,d)[1,0] for d in (0,1))
    return tuple(F(x,x+y) for x,y in ((sum(right),sum(wrong)),*zip(right[::-1],wrong[::-1])))


def payoff(a,d):
    cells = counts(3,d)
    return F(sum(cells[0,WAIT])+sum(cells[1,a]),UNIT)


def choice(pop):
    return max((sum(m*payoff(a,d) for d,m in enumerate(pop)),-a)
               for a in (WAIT,0,1))


def comparison(w,e):
    bank = defaultdict(lambda:[F(0),F(0)])
    for d,y,t,flip in product((0,1),repeat=4):
        cells = counts(3,d)[y,0 if y else WAIT]
        for j,mass in enumerate(cells):
            weight = F(mass,2*UNIT)*(w if t else 1-w)*(e if flip else 1-e)
            bank[y,(j^flip)*y][d^t] += weight
    def merge(bank,read):
        bins = defaultdict(lambda:[F(0),F(0)])
        for k,row in bank.items():
            dest = bins[read(*k)]
            for d in (0,1):
                dest[d] += row[d]
        return bins
    gate = merge(bank,lambda y,m:y)
    replay = {k:[v*sum(row)/sum(gate[k[0]]) for v in gate[k[0]]] for k,row in bank.items()}
    policy = {k:-choice(row)[1] for k,row in bank.items()}
    def score(data):
        return sum(choice(row)[0] for row in data.values())
    def frozen(data):
        return sum(v*payoff(policy[k],d) for k,row in data.items() for d,v in enumerate(row))
    return dict(full=score(bank),one=score(merge(bank,lambda y,m:m)),erased=score(gate),
                replayed=frozen(replay),reoptimized=score(replay),passive=F(7,8)**2,
                actuate=[list(k) for k in bank if policy[k]!=WAIT],
                mass=[bank[k] for k in sorted(bank)],birth=EVENT*CORRECT*frozen(bank))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.reliance.test_mark")
    w,e = GRID[int(k[1:])]
    z = comparison(w,e)
    flags = []
    for d in (0,1):
        for route in (0,2,3):
            if physical(route,d,5+int(e>0),int(w>0),d)!=counts(route,d):
                flags.append([route,d])
    if not z["replayed"]<=z["erased"]==z["reoptimized"]<=z["full"]<z["passive"]:
        flags.append("order")
    if z["full"]<z["one"] or z["birth"]!=EVENT*CORRECT*z["full"]:
        flags.append("projection")
    if e==0 and ((z["full"]>z["erased"])!=(w<F(1,14)) or z["full"]!=z["one"]):
        flags.append("ceiling")
    if e==F(1,2) and z["full"]!=z["erased"]:
        flags.append("uninformative")
    return plain(dict(flags=flags,w=w,e=e,**z))


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                cases=len(PARTS),posterior=plain(posterior()),baseline=rows["p0"],
                gains=[k for k in PARTS if F(rows[k]["full"])>F(rows[k]["erased"])],
                one_suffices=[k for k in PARTS if rows[k]["one"]==rows[k]["full"]])


if __name__=="__main__":
    submit("portlesson",PARTS,["test_mark.py"],evaluate,review)
