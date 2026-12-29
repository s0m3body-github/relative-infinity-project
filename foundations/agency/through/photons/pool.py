"""Explore a different target, giving a whole acquisition file one vote."""
from collections import defaultdict
from math import expm1, fsum, log, log1p, sqrt
from pathlib import Path
from statistics import mean
from .trials import GROUPS,ITEMS,read
from .choice import scales,spectral
from .overlap import bounds


def observed(values):
    # Unknown responses count against the intended contrast.
    left = [y==49 for side,y in values if side==1]
    right = [y!=50 for side,y in values if side==2]
    if not left or not right or len(values)!=len(left)+len(right):
        return -1.
    return mean(left)-mean(right)


def blocks(k,root):
    folder = GROUPS[int(k)]
    task,subject = folder.split("/")[1:3]
    files = []
    levels = set()
    invalid = 0
    for name in ITEMS:
        if str(Path(name).parent)!=folder:
            continue
        data = read(name,root,["session_struct"])["session_struct"]["session_matrix"]
        runs = defaultdict(list)
        for i,row in enumerate(data):
            v,x,y = map(float,row[1:4])
            invalid += (x not in (1,2) or y not in (49,50))
            after = float(data[i+1,3]) if i+1<len(data) else 0
            runs[v].append((x,y,after))
            levels.add(v)
        files.append(runs)
    base = min(levels)
    mu = {v:scales(subject,v,task=="Detection" and v==base)[0] for v in levels}
    if mu[base]<0 or mu[base]!=min(mu.values()):
        raise ValueError("calibration order")
    out = []
    for runs in files:
        out.append([dict(low=mu[base],high=mu[v],trials=len(votes),
                         gap=observed([(x,y) for x,y,z in votes]),
                         shifted=observed([(x,z) for x,y,z in votes]))
                    for v,votes in runs.items()])
    return dict(flags=[],task=task,files=out,invalid=invalid)


def bound(scores,alpha):
    if not scores:
        return (0.,0.)
    n = len(scores)
    if min(scores)<-1 or max(scores)>1:
        raise ValueError("file range")
    hoeffding = mean(scores)-sqrt(2*log(1/alpha)/n)
    product = expm1((fsum(log1p(.75*x) for x in scores)+log(alpha))/n)/.75
    return max(0.,hoeffding),max(0.,product)


def allocate(weighted,contrast,leak):
    """Minimize the average cost under an average contrast and bounded shortcuts."""
    if contrast<=leak:
        return 0.
    need = (contrast-leak)/(1-leak)
    segments = []
    for w,g in weighted:
        for (x,a),(y,b) in zip(g,g[1:]):
            segments.append(((b-a)/(y-x),w*(y-x)))
    cost = 0.
    for slope,dx in sorted(segments):
        take = min(need,dx)
        cost += take*slope
        need -= take
        if need<=0:
            break
    return None if need>2e-12 else (1-leak)*cost


def summarize(arms):
    groups = defaultdict(list)
    cache = {}

    def curves(z,scale):
        key = z["high"]*scale,z["low"]*scale
        if key not in cache:
            cache[key] = bounds(*key)
        return cache[key]

    for arm in arms:
        key = arm["task"]
        for file in arm["files"]:
            ordinary = [z for z in file if z["low"]!=z["high"]]
            groups["equal"].append([z for z in file if z["low"]==z["high"]])
            groups[key].append(ordinary)
            groups[key+"Middle"].append([z for z in ordinary if .2<=curves(z,1.)[0][-1][0]<=.8])
            if key=="Discrimination":
                groups["adjacent"].append(ordinary)
    result = {}
    factors = {"retina":1., "half":.5,"double":2.,"cornea":1/spectral()}
    for key,allfiles in groups.items():
        field = "shifted" if key=="adjacent" else "gap"
        files = [file for file in allfiles if file]
        scores = [mean(z[field] for z in file) for file in files]
        lo = bound(scores,.05/(2*len(groups)))
        relative = {}
        for factor,scale in factors.items():
            weighted = [(1/(len(files)*len(file)),curves(z,scale)) for file in files for z in file]
            ceiling = fsum(w*c[0][-1][0] for w,c in weighted)
            costs = {}
            for leak in (0.,.05,.2,1.):
                costs[str(leak)] = [allocate([(w,c[j]) for w,c in weighted],max(lo),leak)
                                   for j in (0,1)]
            relative[factor] = dict(ceiling=ceiling,costs=costs)
        result[key] = dict(files=len(files),votes=sum(len(file) for file in files),
                           trials=sum(z["trials"] for file in files for z in file),
                           average=mean(scores) if scores else None,limits=lo,models=relative)
    return dict(groups=result,invalid=sum(a["invalid"] for a in arms),
                files=sum(len(a["files"]) for a in arms))
