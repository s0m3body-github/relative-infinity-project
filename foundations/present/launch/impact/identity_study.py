"""Cross a hidden velocity mode, a relative phase reference and a return path."""
from itertools import product, combinations
from math import isfinite
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .assess import HERE as D, binary

FILES = [*(D/f for f in ("__init__.py","follow.md","follow-push.json","assess.py",
                         "review/launch_check.cpp","identity.cpp","test_identity.py")),
         f"rip_queue/studies/present-identity.json", f"rip_queue/recipes/present-identity-run.json",
         f"rip_queue/recipes/present-identity-score.json"]
N=(16,32,64)
PARTS=["tests", *(f"{n}_{w}_{m}_{p}" for n,w,m,p in product(N,(0,1),(-1,0,1),(-1,0,1,2)))]
WINDOWS=("early","late")


def vector(r):
    return [v for k in WINDOWS for v in r[k][1:4]]


def separation(a,b):
    return max(abs(v-w) for v,w in zip(vector(a),vector(b)))


def partition(group,base=None):
    """Report a partition only when the tolerance relation is transitive."""
    vectors=[vector(r) for r in group]
    if base:
        vectors=[[a-b for a,b in zip(x,vector(y))] for x,y in zip(vectors,base)]
    sets=[]
    for i,x in enumerate(vectors):
        matches=[j for j,y in enumerate(vectors) if max(abs(a-b) for a,b in zip(x,y))<=1e-5]
        if matches not in sets:
            sets.append(matches)
    return sets if sum(map(len,sets))==len(group) else None


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_identity")
    args=list(map(int,part.split("_")))
    raw=binary("identity.cpp",args)
    flags=[]
    out={"I":[],"F":[],"D":[]}
    for line in raw.splitlines():
        k,*z=line.split()
        row=list(map(float,z))
        if not all(map(isfinite,row)):
            raise ValueError("nonfinite reading")
        out[k].append(row)
    if list(map(len,out.values())) != [2,4,3]:
        raise ValueError("missing controls")
    for r in out["I"]:
        if max(abs(r[4]-r[7]),abs(r[6]-r[9]),abs(r[5]-r[8]-abs(args[2])*1e-4))>1e-9:
            flags.append("kick")
    if out["D"][0][0]!=0 or (args[3]==-1 and max(d[0] for d in out["D"])!=0):
        flags.append("matched matter")
    return dict(records=[dict(initial=r,early=out["F"][j],late=out["F"][j+2])
                         for j,r in enumerate(out["I"])], maximum=out["D"], flags=flags)


def review(rows):
    results,flags={},[]
    for n,w in product(N,(0,1)):
        def cases(p):
            return [r for m in (-1,1) for r in rows[f"{n}_{w}_{m}_{p}"]["records"]]
        base=cases(-1)
        past=[r["initial"][:7] for p in (-1,0,1,2) for r in cases(p)]
        mismatch=max(max(z)-min(z) for z in zip(*past))
        if mismatch>1e-9:
            flags.append(["matching",n,w])
        entries={}
        for p in (-1,0,1,2):
            z=cases(p)
            gaps=[separation(z[i],z[j]) for i,j in combinations(range(4),2)]
            d=[dict(zip(WINDOWS,[[a-b for a,b in zip(r[t][:4],s[t][:4])] for t in WINDOWS]))
               for r,s in zip(z,base)]
            entries[str(p)]=dict(records=partition(z),response=partition(z,base),gaps=gaps,
                                changes=d,phase=max(gaps[0],gaps[5]),internal=max(gaps[1],gaps[4]),
                                plain=separation(*rows[f"{n}_{w}_0_{p}"]["records"]))
            if w==1 and p==0 and entries[str(p)]["phase"]<=1e-5:
                flags.append(["no return witness",n])
        mirror=max(separation(a,b) for a,b in zip(cases(0),[cases(2)[i] for i in [1,0,3,2]]))
        if mirror>1e-9:
            flags.append(["common rotation",n,w])
        results[f"{n}_{w}"]=dict(mismatch=mismatch,mirror=mirror,pulses=entries)
    return dict(tests=rows["tests"]["tests"],groups=results,flags=flags)


if __name__=="__main__":
    run("present-identity",PARTS,FILES,evaluate,review)
