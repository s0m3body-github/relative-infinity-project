"""Independent source laws at the port, a controller in front and local collection."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import numpy as np
from . import action as a, cone, audit
from ..regulation import choice as old
from ..recognition import return_study, tracking_study, ring_study, extent_study
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-questions"
PRIOR = [(return_study,"returns"),(tracking_study,"tracking"),(ring_study,"ring"),
         (extent_study,"extent")]
FILES = [*(D/x for x in ("__init__.py","protocol.md","plan-push.json","action-plan.md",
                         "action-plan-push.json","action.py","test_action.py",
                         "audit-plan.md","audit.py","test_audit.py",
                         "issued/questions.json","issued/action_study.py.txt",
                         "recurrence.py","test_recurrence.py","cone.py","test_cone.py","cone.json")),
         *(x for mod,name in PRIOR for x in (mod.D/(name+".json"),mod.__file__,*mod.FILES)),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
REGIMES = [f"{d}-{s}" for d in old.BLOCKS for s in (0,1)]
PARTS = ["tests",*(f"goals-{i}" for i in range(32)),*(f"prior-{i}" for i in range(32)),
         *(f"direct-{i}" for i in range(1,10)),"shared","raw","fast","constant","finite",*REGIMES]


def prior(chunk):
    flags = []
    deltas, mixture = {}, {}
    sizes = {}
    for mod,name in PRIOR:
        record = json.loads((mod.D/(name+".json")).read_text())["results"]
        keys = mod.PARTS[1+chunk::32]
        for k in keys:
            now = json.loads(json.dumps(mod.evaluate(k)))
            if name=="returns":
                failed, diff = audit.compare(record[k],now)
                if diff:
                    deltas[k] = diff
                if record[k]["mode"].startswith("mix"):
                    mixture[k] = audit.check(record[k],now)
                    failed |= mixture[k]["worst"]>1e-12
            else:
                failed = now!=record[k]
            if failed:
                flags.append([name,k])
        sizes[name] = len(keys)
    return dict(replay=sizes,flags=flags,deltas=deltas,mixture=mixture)


def pairs(values):
    """Two independent preparations enumerated via multiplicities."""
    counts = np.bincount(values)
    return F(int(counts@counts),len(values)**2)


def goals(chunk):
    flags = []
    best = a.collision(a.fast(12),12)
    nbest = [0]*13
    all_best = 0
    last = both = 0
    for target in range(chunk,4096,32):
        outcomes = old.react(target,old.TAPES)["action"]
        exact = a.collision(target,12)
        for t in range(13):
            p = pairs(outcomes & ((1<<t)-1))
            if p!=exact[t] or p<best[t]:
                flags.append([target,t])
            nbest[t] += p==best[t]
        all_best += exact==best
        p = audit.final(outcomes)
        if p>F(1,2) or (target==1<<10 and p!=F(1,2)):
            flags.append(["terminal",target])
        last += p==F(1,2)
        both += p==F(1,2) and exact==best
    return dict(minimizers=nbest,joint=all_best,flags=flags,last=last,both=both)


def direct(n):
    flags = []
    seen = 0
    h = (n+1)//2
    for target in (0,a.fast(h)):
        # Every pair of local input words, combined only after the actual decisions.
        sources = list(product((0,1),repeat=h))
        outputs = [a.history(target,z) for z in sources]
        counts = Counter(((x^y)&-(x^y)).bit_length()-1 for x,y in product(outputs,repeat=2))
        options = []
        for i in range(n):
            col = Counter()
            for t,weight in counts.items():
                col[t if 0<=t<=min(i,n-1-i) else -1] += weight
            options.append(list(col.items()))
        bins = [0]*(n+1)
        for choice in product(*options):
            hits = set()
            multiplicity = 1
            for i,(t,count) in enumerate(choice):
                if t>=0:
                    hits.add((i,t))
                multiplicity *= count
            bins[cone.read(n,hits)] += multiplicity
            seen += 1
        if [F(z,1<<(2*h*n)) for z in bins]!=a.spectrum(n,a.collision(target,h)):
            flags.append(target)
    return dict(n=n,patterns=seen,flags=flags)


def policy(key):
    flags = []
    target = a.fast(12)
    if key in REGIMES:
        target = old.target(*map(int,key.split("-")))
    mode = {"raw":"open","constant":"shut"}.get(key,"live")
    source = old.finite() if key=="finite" else old.TAPES
    bit = old.react(target,source,mode=mode)["action"]
    # Replacing the complete tape leaves feedback active. Compare every
    # scalar path with the earlier vector implementation and a changed target.
    if mode=="live":
        for goal in (target,target^1):
            trial = old.react(goal,source)["action"]
            for tape,actual in zip(source.tolist(),trial.tolist()):
                if a.history(goal,((tape>>i)&1 for i in range(12)))!=actual:
                    flags.append(["replay",goal,tape])
                    break
    s = [pairs(bit & ((1<<i)-1)) for i in range(13)]
    if key=="shared":
        other = np.array([a.history(target,((word>>i)&1 for i in range(12)))
                          for word in source.tolist()],dtype=np.int64)
        s = [F(int(np.count_nonzero(((bit^other)&((1<<i)-1))==0)),len(bit))
             for i in range(13)]
    if key not in ("raw","shared","constant","finite") and s!=a.collision(target,12):
        flags.append("original")
    law = a.spectrum(23,s)
    if sum(law)!=1 or min(law)<0:
        flags.append("mass")
    if key=="raw":
        if law!=[F(num,1<<144) for num in cone.blocks(23)]:
            flags.append("raw")
    if key in ("shared","constant","0-0") and law[0]!=1:
        flags.append("closed")
    if key=="fast" and any(4*s[j+2]!=s[j+1]+s[j] for j in range(11)):
        flags.append("recurrence")
    risk = {}
    for f in (0,1,2,3,4,6,8,11):
        miss = sum(law[:f+1])
        risk[str(f)] = dict(exact=str(miss),probability=float(miss))
    return dict(target=target,matched=list(map(str,s)),miss=risk,score=list(map(str,law)),
                last_mismatch=str(audit.final(bit) if key!="shared" else F(0)),flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(*[__package__+".test_"+k for k in ("recurrence","cone","action","audit")],
                     *(m.__package__+".test_"+name for m,name in zip(
                         (return_study,tracking_study,ring_study,extent_study),
                         ("return","tracking","ring","extent"))),
                     old.__package__+".test_choice")
    name,arg = part.split("-",1) if "-" in part else (part,None)
    if name in ("prior","goals","direct"):
        return {"prior":prior,"goals":goals,"direct":direct}[name](int(arg))
    return policy(part)


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Incomplete controls")
    flags = [p for p,v in rows.items() if v["flags"]]
    groups = [v for v in rows.values() if "minimizers" in v]
    replay = {k:sum(r["replay"][k] for r in rows.values() if "replay" in r) for _,k in PRIOR}
    if any(replay[k]!=len(m.PARTS)-1 for m,k in PRIOR):
        flags.append("predecessors")
    for p in REGIMES:
        for i in range(24):
            if sum(map(F,rows[p]["score"][:i]))<sum(map(F,rows["fast"]["score"][:i])):
                flags.append([p,i])
    if not sum(v["joint"] for v in groups):
        flags.append("no optimum")
    original = json.loads((D/"issued/questions.json").read_text())["results"]
    repeated = 0
    for k in PARTS:
        if k!="tests" and not k.startswith("prior-"):
            if any(rows[k].get(field)!=v for field,v in original[k].items()):
                flags.append(["issued",k])
            repeated += 1
    mixtures = {k:v for r in rows.values() for k,v in r.get("mixture",{}).items()}
    deltas = {k:v for r in rows.values() for k,v in r.get("deltas",{}).items()}
    return dict(flags=flags,tests=rows["tests"]["tests"],prior=replay,
                repeated=repeated,mixtures=len(mixtures),deltas=deltas,
                worst=max(v["worst"] for v in mixtures.values()),
                last=sum(v["last"] for v in groups),both=sum(v["both"] for v in groups),
                direct=sum(v.get("patterns",0) for v in rows.values()),
                minimizers=list(map(sum,zip(*(v["minimizers"] for v in groups)))),
                joint=sum(v["joint"] for v in groups),
                misses={k:[rows[k]["miss"][str(f)]["probability"] for f in (0,1,3,6)]
                        for k in ("raw","fast","0-0","finite","shared")})


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
