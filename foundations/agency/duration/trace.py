"""Verify the mapping from ordered increments to event counts without reports."""
from collections import defaultdict
import numpy as np

from .archive import HERE, FILES, REGIONS, rows, region_files, disjoint, pair_indices
from synthesis.consolidation.world.relational.reflector.batch import run, tests

STUDY = "agency-increments"
PARTS = ["tests","design",*REGIONS]+[f"fold{p}" for p in range(1,41)]
COLS = ("subj","rawSubjID","run","trial","isCity","veridicalDuration",
        "movieID","movieStartFrame","movieEndFrame")
BASE_FILES = [HERE/"data"/p for p in FILES]+[HERE/p for p in
    ("archive.py","__init__.py","test_archive.py","trace-plan.md","sources.md","test_trace.py")]


def design():
    table = np.array([[int(r[k]) for k in COLS] for r in rows("master.csv",COLS)])
    if len(set(map(tuple,table[:,1:4])))!=len(table) or np.any(table[:,7] > table[:,8]):
        raise ValueError("movie interval or duplicate key")
    keys = [tuple(row[[0,2,4,5]]) for row in table]
    pairs = np.array([sorted(pair,key=lambda i: table[i,3]) for pair in pair_indices(keys)])
    return table, pairs


def split(table, pairs, person):
    held = table[:,0]==person
    banned = held.copy()
    for movie, left, right in table[held,6:]:
        banned |= (table[:,6]==movie) & (table[:,7]<=right) & (table[:,8]>=left)
    return ~banned[pairs].any(axis=1), held[pairs[:,0]]


def persistent(x,threshold):
    """Signed increments. Check the displacement from just before the crossing."""
    d = x[:,1:-2]
    crossed = (abs(x[:,:-3])<threshold) & (abs(d)>=threshold) & np.isfinite(x[:,3:])
    first = d+x[:,2:-1]
    second = first+x[:,3:]
    stays = np.minimum(np.sign(d)*first,np.sign(d)*second)
    retained = crossed & (stays >= .5*abs(d))
    return crossed.sum(axis=1),retained.sum(axis=1)


def fold_audit(person):
    t,pairs = design()
    train,test = split(t,pairs,person)
    frames = [tuple(row[6:]) for row in t if row[0]==person]
    safe = [row[0]!=person and all(disjoint(tuple(row[6:]),f) for f in frames) for row in t]
    independent = np.all(np.array(safe)[pairs],axis=1)
    extra = t.copy()
    extra[t[:,0]==person,7] -= 60
    extra[t[:,0]==person,8] += 60
    buffered,_ = split(extra,pairs,person)
    signal,flags,_ = read_region(t,"rVO")
    threshold = np.nanpercentile(abs(signal[1,pairs[train].ravel()]),75)
    a,b = persistent(signal[1],threshold)
    da,db = (v[pairs[test,1]]-v[pairs[test,0]] for v in (a,b))
    return dict(informative=int((db!=0).sum()),opposite=int((da*db<0).sum()),
                threshold=float(threshold),buffered=int(buffered.sum()),
                flags=[] if np.array_equal(independent,train) and test.any() and train.any()
                and not (buffered & ~train).any() and not flags and np.all(a>=b)
                else ["purge"], train=int(train.sum()), test=int(test.sum()),
                people=len(set(t[pairs[train,0],0])), removed=int((~(train|test)).sum()))


def match_blocks(master, archive):
    index = {v:k for k,v in archive.items()}
    if len(index)!=len(archive) or len(set(master.values()))!=len(master) or set(index)!=set(master.values()):
        raise ValueError("ambiguous or missing block signature")
    mapping = {k:index[v] for k,v in master.items()}
    people = {(k[0],v[0]) for k,v in mapping.items()}
    if len(people)!=len(set(i for i,_ in people)) or len(people)!=len(set(i for _,i in people)):
        raise ValueError("mixed participant")
    return mapping


def align(table,files):
    master, archived, blocks = defaultdict(list),{},{}
    for _,raw,block,trial,scene,duration,*_ in table:
        master[raw,block].append((trial,scene,duration))
    for key,group in master.items():
        master[key] = tuple((s,d) for _,s,d in sorted(group))
    for raw,mat in files.items():
        for b,block in enumerate(mat["subjData"],1):
            seq = [v for v in block if hasattr(v,"duration")]
            blocks[raw,b] = seq
            archived[raw,b] = tuple((float(v.isCity),float(v.duration)) for v in seq)
    try:
        join = match_blocks(master,archived)
    except ValueError:
        print("Signatures", len(master),len(archived),len(set(master.values())&set(archived.values())),
              "Example pair",next(iter(master.values())),next(iter(archived.values())),flush=True)
        raise
    return join,blocks


def read_region(table, region, release="salient"):
    files = dict(region_files(release,region))
    join,blocks = align(table,files)
    # Row-major matrix padded *after* each clip. The physical unit is one 0.8 s step.
    data = np.full((2,len(table),30),np.nan)
    flags = defaultdict(int)
    for i,(_,raw,block,trial,scene,duration,*_) in enumerate(table):
        item = blocks[join[raw,block]][trial-1]
        if not hasattr(item,"duration"):
            flags["missing"]+=1
            continue
        if float(item.duration)!=duration or float(item.isCity)!=scene:
            flags["design"]+=1
        for j,k in enumerate(("euclideanDistance","signedDifference")):
            v = np.asarray(getattr(item,k),float).reshape(-1)
            if len(v)*4!=duration*5 or not np.isfinite(v).all():
                flags["step count"]+=1
            data[j,i,:len(v)] = v
    return data,dict(flags),join


def counts(z,layer,noise=None):
    """Released update with the random value added to the running threshold."""
    baseline = (-1.,-.5,0.)[layer-1]
    slope = 1.5+baseline
    step = np.zeros(len(z),int)
    c = np.zeros(len(z))
    out = np.zeros(len(z),int)
    for j,x in enumerate(z.T):
        ok = x < 2.5
        step += ok
        trial = np.where(step==1,1.5,c-slope*np.exp(-step)+baseline)
        if noise is not None:
            trial += noise[:,j]
        c = np.where(ok,trial,c)
        hit = ok & (x>=c)
        out += hit
        step[hit] = 0
    return out


def published(region):
    i = REGIONS.index(region)
    layer = i%3+1
    prefix = ("vis","aud","som")[i//3]+"_salientEvents_"+str(layer)+"_"
    fields = [prefix+k for k in ("ED","SD")]
    return np.array([[float(r[k]) for k in fields] for r in rows("master.csv",fields)]).T


def compare(x,y):
    mask = np.isfinite(y)
    x,y = x[mask],y[mask]
    return dict(n=len(x), mae=float(abs(x-y).mean()), signed=float((x-y).mean()),
                match=int((x==y).sum()), corr=float(np.corrcoef(x,y)[0,1]))


def mapping(region):
    table,_ = design()
    level = REGIONS.index(region)%3+1
    x,flags,join = read_region(table,region)
    old,extra,other = read_region(table,region,"original")
    if join!=other:
        flags["join differs"]=1
    if extra:
        flags["original"] = extra
    diff = int((~((x==old)|(np.isnan(x)&np.isnan(old)))).sum())
    if diff:
        flags["release differences"] = diff
    target = published(region)
    blocks = defaultdict(list)
    for i,row in enumerate(table):
        blocks[tuple(row[[0,2]])].append(i)
    reverse = np.arange(len(table))
    z = x.copy()
    for ids in blocks.values():
        reverse[ids] = ids[::-1]
        part = x[:,ids]
        z[:,ids]=(part-np.nanmean(part,(1,2),keepdims=True))/np.nanstd(
            part,(1,2),ddof=1,keepdims=True)
    evidence = {}
    deltas = []
    rng = np.random.default_rng(20261228+REGIONS.index(region))
    for k in range(17):
        noise = None if k==0 else rng.normal(0,.05,x[0].shape)
        pred = np.array([counts(a,level,noise) for a in z])
        same = [compare(a,b) for a,b in zip(pred,target)]
        swapped = [compare(a,b) for a,b in zip(pred[::-1],target)]
        wrong = [compare(a[reverse],b) for a,b in zip(pred,target)]
        if k==0:
            evidence = dict(same=same,swapped=swapped,reversed=wrong)
        deltas.append(float(np.mean([b["mae"]-a["mae"] for a,b in zip(same,swapped)])))
    return dict(flags=list(flags), problems=dict(flags), increments=int(np.isfinite(x[0]).sum()),
                matches=len(join), relabelled=int(sum(a!=b for a,b in join.items())),
                different_person=int(sum(a[0]!=b[0] for a,b in join.items())),
                same_across_releases=not diff, clean=evidence,
                advantage=deltas[0], noisy_range=[min(deltas[1:]),max(deltas[1:])])


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_trace",__package__+".test_archive")
    if k.startswith("fold"):
        return fold_audit(int(k[4:]))
    if k=="design":
        t,p = design()
        ann = list(rows("network.csv",["videoType","veridicalDuration"]))
        aligned = len(t)==len(ann) and all(
            int(a["veridicalDuration"])==r[5] and a["videoType"]==("office","city")[r[4]]
            for a,r in zip(ann,t))
        return dict(flags=[] if len(p)==1164 else ["pairs"],pairs=len(p),ann_order=aligned,
                    frame_rate=sorted(set((t[:,8]-t[:,7])/t[:,5])))
    return mapping(k)


def review(res):
    folds = [res[k] for k in PARTS if k.startswith("fold")]
    primary = [res[k] for k in REGIONS]
    vals = [v for r in primary for v in [r["advantage"],*r["noisy_range"]]]
    closer = "same" if min(vals)>0 else ("swapped" if max(vals)<0 else "mixed")
    pairs = sum(r["test"] for r in folds)
    return dict(flags=[] if pairs==res["design"]["pairs"] and closer!="mixed" else ["review"],
                closer=closer, range=[min(vals),max(vals)], pairs=pairs,
                informative=sum(r["informative"] for r in folds),
                opposite=sum(r["opposite"] for r in folds),
                train=[min(r["train"] for r in folds),max(r["train"] for r in folds)],
                buffered=[min(r["buffered"] for r in folds),max(r["buffered"] for r in folds)],
                min_people=min(r["people"] for r in folds),
                identical=all(r["same_across_releases"] for r in primary))


if __name__=="__main__":
    run(STUDY,PARTS,BASE_FILES,evaluate,review)
