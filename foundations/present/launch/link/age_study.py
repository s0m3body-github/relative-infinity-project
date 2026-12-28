"""One turn through physical evolution. Score from the five local returns only."""
from itertools import product
from math import isfinite, tau
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .link_study import D, flight

FILES=[*(D/f for f in ("__init__.py","age-plan.md","age-push.json","contact.cpp","link.cpp",
                        "link_study.py","contact.json","test_age.py","age.cpp")),
       D.parent/"impact/assess.py", "rip_queue/studies/present-age.json",
       "rip_queue/recipes/present-age-run.json","rip_queue/recipes/present-age-score.json"]
PARTS=["tests",*(f"16_1_{i}_full" for i in range(104,137,2)),
       *(f"32_1_{i}_full" for i in range(104,137)),
       *(f"{n}_{s}_{i}_full" for (n,s),i in product(((16,2),(32,2),(64,1),(64,2)),(112,126))),
       *(f"{n}_1_{i}_{c}" for n,i,c in product((16,32),(112,126),
          ("quiet","half","reverse","wide","raw","reset")))]


def unpack(chunk):
    def row(line,label,size):
        name,*cols=line.split()
        ans=list(map(float,cols))
        if name!=label or len(ans)!=size or not all(map(isfinite,ans)):
            raise ValueError("missing numeric reading")
        return ans
    origin,source=[row(t,"A",5) for t in chunk[:2]]
    advance,angle,patch,amplitude=row(chunk[2],"I",4)
    history=[row(t,"A",5) for t in chunk[3:-1]]
    if [r[0] for r in history]!=list(range(0,145,8)):
        raise ValueError("accounts")
    count,bad,low,step,*samples=row(chunk[-1],"R",9)
    drift=[max(abs(r[j]-history[0][j]) for r in history) for j in (1,2,3)]
    return dict(origin=origin,source=source,archive=history,advance=advance,phase=angle,
                patch=patch,amplitude=amplitude,drift=drift,low=low,step=step,
                local=samples if count==16 and not bad else None)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_age")
    args=part.split("_")
    lines=flight("age.cpp",args).splitlines()
    if len(lines)!=46:
        raise ValueError("ages")
    a,b=unpack(lines[:23]),unpack(lines[23:])
    flags=[]
    patch=max(a["patch"],b["patch"])
    if patch or a["origin"]!=b["origin"]:
        flags.append("receiver or initial cost")
    if a["advance"] or abs(b["advance"]-tau)>.2:
        flags.append("turn")
    if args[-1]!="raw" and abs(b["phase"])>1e-12:
        flags.append("phase")
    if max(*a["drift"],*b["drift"])>=.005:
        flags.append("balance")
    if not a["local"] or not b["local"]:
        flags.append("counter")
    if args[-1]=="reset" and a["local"]!=b["local"]:
        flags.append("identical inputs")
    return dict(state=[a,b],patch=patch,assembly=b["archive"][0][1]-a["archive"][0][1],flags=flags)


def pair(fresh,older):
    a,b=fresh["state"][0]["local"],older["state"][1]["local"]
    return None if a is None or b is None else max(abs(x-y) for x,y in zip(a,b,strict=True))


def read_age(templates,observation,width):
    if observation is None or not all(templates.values()):
        return [None,None]
    d=[min(max(abs(x-y) for x,y in zip(observation[:width],z[:width],strict=True))
           for z in templates[m]) for m in (0,1)]
    return [None if d[0]==d[1] else int(d[1]<d[0]),d[1]-d[0]]


def local(row,m):
    r=row["state"][m]["local"]
    return [round(1e5*x) for x in r] if r else None


def templates(rows,stride,known=None):
    out={0:[],1:[]}
    for l in range(52*8,68*8+1,stride):
        if known is not None and l!=4*known:
            continue
        low,k=divmod(l,8)
        for m in out:
            a=local(rows[f"16_1_{2*low}_full"],m)
            b=local(rows[f"16_1_{2*min(68,low+1)}_full"],m)
            if a is not None and b is not None:
                out[m].append([round(((8-k)*x+k*y)/8) for x,y in zip(a,b,strict=True)])
    return out


def review(rows):
    flags,tests_by_group,decisions,gaps=[],{},{},{}
    bank={k:templates(rows,k) for k in (1,8)}
    if len(bank[8][0])+len(bank[8][1])!=34:
        flags.append("missing calibration")
    for p,r in rows.items():
        if p=="tests":
            continue
        n,s,l,kind=p.split("_")
        l=int(l)
        near=pair(r,r)
        other=rows.get(f"{n}_{s}_{l+14}_{kind}")
        far=pair(r,other) if other else None
        gaps[p]=[near,far]
        if p in ("16_1_112_full","32_1_112_full") and any(x is None or x<=1e-4 for x in (near,far)):
            flags.append(["forecast",p])
        if n=="16" and s=="1" and kind=="full":
            continue
        subset=f"{n}_{s}_{kind}"+("_half" if l%2 else "_whole")
        group=tests_by_group.setdefault(subset,dict(total=0,correct=[0]*4,margin=[None]*4))
        decisions[p]=[]
        for m in (0,1):
            obs=local(r,m)
            out=[read_age(t,obs,width) for t,width in
                 ((bank[8],1),(bank[8],5),(bank[1],5),(templates(rows,1,l),5))]
            group["total"]+=1
            for i,(label,signed) in enumerate(out):
                group["correct"][i]+=int(m==label)
                if signed is not None:
                    old=group["margin"][i]
                    margin=(1-2*m)*signed
                    group["margin"][i]=margin if old is None else min(old,margin)
            decisions[p].append(out)
    # Minimum distance between histories of different ages on the actual test grid.
    grid=[f"32_1_{i}_full" for i in range(104,137)]
    closest=min(([pair(rows[a],rows[b]),a,b] for a,b in product(grid,repeat=2)
                 if pair(rows[a],rows[b]) is not None),default=None)
    return dict(tests=rows["tests"]["tests"],separations=gaps,scores=tests_by_group,
                closest=closest,decisions=decisions,flags=flags)


if __name__=="__main__":
    run("present-age",PARTS,FILES,evaluate,review)
