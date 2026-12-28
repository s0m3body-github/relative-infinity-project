"""Endpoint mixtures, living calibration and pairs of indistinguishable histories."""
from fractions import Fraction as F
from math import comb
from .batch import plain, submit, tests
from .priors import Paths, matched

WEIGHTS = (F(0),F(1,1000),F(1,100),F(1,10),F(1,2),F(9,10),F(1))
BUDGETS = (6,8,95,96,97,128,192)
CHALLENGES = (1,2,3,4,5,6,8,12,16,24,32,48,64,95,96,97,128)
RISKS = (F(0),F(1,2**110),F(1,2**105),F(1,10**6),F(1,10000))
PARTS = [f"m{n}" for n in CHALLENGES]+[f"h{i}" for i in range(len(WEIGHTS)*len(BUDGETS))]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_priors")
    if k[0]=="m":
        return plain(matched(int(k[1:])))
    i,j = divmod(int(k[1:]),len(BUDGETS))
    weight,h = WEIGHTS[i],BUDGETS[j]
    paths = Paths(max(96,h),weight)
    flags = []
    for n,row in enumerate(paths.w[:-1]):
        if sum(comb(n,t)*w for t,w in enumerate(row))!=paths.scale:
            flags.append(["mass",n])
        if any(paths.edge(n,t)*row[n]>paths.edge(n,n)*w for t,w in enumerate(row)):
            flags.append(["order",n])
        if weight==0:
            direct = F(n,n+2)+F(n+1,(n+2)*(2**(n+1)-1))
            if direct!=2*F(paths.w[n+1][-1],row[-1])-1:
                flags.append(["formula",n])
    gains = [paths.gain(h,d) for d in RISKS]
    if gains[0]!=paths.fixed(h) or gains!=sorted(gains,reverse=True):
        flags.append("stopping")
    return plain(dict(flags=flags,h=h,weight=weight,first=paths.first(),gain=gains[0],
                      match_mean=2*F(paths.w[h+1][-1],paths.w[h][-1])-1,
                      buy=[k for k in range(h+1) if paths.edge(h,k)>0],
                      positive=[g>0 for g in gains]))


def review(rows):
    results = [rows[k] for k in PARTS if k[0]=="h"]
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                first={r["weight"]:r["first"] for r in results},
                uniform=[r for r in results if r["weight"]=="0"],
                risks=list(map(str,RISKS)), example=rows["m6"])


if __name__=="__main__":
    submit("priors",PARTS,["replacement-plan.md","prior-plan.md","priors.py","test_priors.py"],
           evaluate,review)
