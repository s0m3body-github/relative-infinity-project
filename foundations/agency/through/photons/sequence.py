"""A causal score conditional on the remaining labels in a shuffled block."""
from collections import defaultdict
from math import expm1,fsum,log,sqrt
from pathlib import Path
from .trials import GROUPS,ITEMS,read
from .choice import scales
from .overlap import bounds,entropy

MODES = (0,4,2,1)  # 0 means the whole file at that voltage, 1 reveals every label
TILT = .125
LOG = log(80/.05)


def ceiling(high,low):
    return sqrt(-expm1(-2*(sqrt(high)-sqrt(low))**2))


def report(votes,k):
    total = past = weight = known = widths = 0.
    fixed = 0
    size = k or len(votes)
    for start in range(0,len(votes),size):
        group = votes[start:start+size]
        if any(x not in (1,2) for x,y in group):
            # No assignment comparison for a damaged block.
            fixed += len(group)
            continue
        left = sum(x==1 for x,y in group)
        for i,(side,y) in enumerate(group):
            p = left/(len(group)-i)
            x = int(side==1)
            left -= x
            if p==0 or p==1:
                fixed += 1
                continue
            v = x-p
            signed = 1 if y==49 else (-1 if y==50 else 1-2*x)
            total += signed*v
            past += (1 if p>=.5 else -1)*v
            weight += 2*p*(1-p)
            known += abs(v)
            widths += max(p,1-p)**2
    return total,past,weight,known,widths,fixed


def collect(rows):
    return [fsum(column) for column in zip(*rows,strict=True)] if rows else [0]*6


def reduce_tape(sums,upper):
    score,forecast,w,clairvoyant,widths,fixed = sums
    margin = LOG/TILT+TILT*widths/2
    def lower(x):
        return max(0.,(x-margin)/w) if w else 0.
    def costs(leak):
        d = max(0.,lower(score)-leak)
        if not upper or upper==1:
            return [0.,0.]
        if d>(1-leak)*upper+1e-10:
            return None
        return [d*entropy(upper)/(2*upper),d*(1-upper)]
    return dict(predictable=int(fixed),weight=w,sum=score,past=forecast,
                informed=clairvoyant,margin=margin,lower=lower(score),
                past_lower=lower(forecast),fresh=costs(0.),five_percent=costs(.05),
                unrestricted=costs(1.))


def assemble(k,root):
    folder = GROUPS[int(k)]
    task,subject = folder.split("/")[1:3]
    files = []
    levels = set()
    for path in ITEMS:
        if str(Path(path).parent)!=folder:
            continue
        mat = read(path,root,["session_struct"])["session_struct"]["session_matrix"]
        runs = defaultdict(list)
        for row in mat:
            v,x,y = map(float,row[1:4])
            runs[v].append((x,y))
            levels.add(v)
        files.append(runs)
    base = min(levels)
    mu = {v:scales(subject,v,task=="Detection" and v==base)[0] for v in levels}
    out = []
    for v in sorted(levels):
        top = ceiling(mu[v],mu[base])
        flags = ["equal"] if v==base else [task]
        if task=="Discrimination" and v!=base:
            if top<=.8:
                flags.append("analytic")
            if .2<=bounds(mu[v],mu[base])[0][-1][0]<=.8:
                flags += ["middle",subject]
        tapes = [runs[v] for runs in files if v in runs]
        out.append(dict(selected=flags,upper=top,n=sum(map(len,tapes)),
                        bad=sum(x not in (1,2) for seq in tapes for x,y in seq),
                        models=[collect([report(seq,m) for seq in tapes]) for m in MODES]))
    return dict(flags=[],rows=out)


def analyze(data):
    a = [z for r in data for z in r["rows"]]
    groups = {}
    for task in ("Detection","Discrimination","equal","analytic","middle",
                 "S1","S2","S3","S4","S5"):
        chosen = [z for z in a if task in z["selected"]]
        top = max((z["upper"] for z in chosen),default=0.)
        cap = .8 if task=="analytic" else top
        cuts = {str(m):reduce_tape(collect([z["models"][j] for z in chosen]),cap)
                for j,m in enumerate(MODES)}
        groups[task] = dict(trials=sum(z["n"] for z in chosen),ceiling=top,models=cuts)
    return dict(trials=sum(z["n"] for z in a),missing_side=sum(z["bad"] for z in a),groups=groups)
