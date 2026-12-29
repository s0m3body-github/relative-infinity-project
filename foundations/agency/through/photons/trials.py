"""Read the documented fields of the interval sessions. Keep private rows local."""
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean
from hashlib import sha256
from .acquire import PACK,INDEX
from .choice import scales,tally,score

ITEMS = json.loads(INDEX.read_text())
MANIFEST = Path("rip_queue/datasets/agency-flashes.sha256")
DIGEST = {Path(path).name:value for value,path in
          (line.split() for line in MANIFEST.read_text().splitlines())}
GROUPS = sorted({str(Path(key).parent) for key in ITEMS if key.startswith("Psychophysics Data/")})
LEVELS = ("retina","half","double","cornea")


def read(key,root,names):
    from scipy.io import loadmat
    file = root/PACK/ITEMS[key]
    if sha256(file.read_bytes()).hexdigest()!=DIGEST[file.name]:
        raise ValueError("archive mismatch")
    return loadmat(file,variable_names=names,simplify_cells=True)


def flashes(idx,root):
    folder = GROUPS[int(idx)]
    task,subject,*ref = folder.split("/")[1:]
    by_voltage = defaultdict(list)
    files = accepted = skipped = 0
    baselines,durations = set(),set()
    fingerprints = []
    for path in ITEMS:
        if str(Path(path).parent)!=folder:
            continue
        data = read(path,root,["session_struct"])["session_struct"]
        matrix = data["session_matrix"]
        files += 1
        fingerprints.append(DIGEST[ITEMS[path]])
        durations.add(str(data.get("stim_duration","absent"))[:48])
        baselines.add(str(data.get("stim_baseline","absent"))[:48])
        bins = defaultdict(list)
        for k,r in enumerate(matrix):
            volts,side,key = map(float,r[1:4])
            if side not in (1,2) or key not in (49,50):
                skipped += 1
                continue
            accepted += 1
            later = float(matrix[k+1,3]) if k+1<len(matrix) else None
            bins[volts].append((int(side),int(key),int(later) if later in (49,50) else None))
        for v,block in bins.items():
            by_voltage[v].append(block)
    rows = []
    refv = min(by_voltage)
    base = scales(subject,refv,task=="Detection")[0]
    for v,blocks in sorted(by_voltage.items()):
        measure,photons = scales(subject,v,task=="Detection" and v==refv)
        pairs = [(i,y) for chunk in blocks for i,y,_ in chunk]
        adjacent = [(i,z) for chunk in blocks for i,_,z in chunk if z is not None]
        stats = tally(pairs)
        if abs(sum(x==y-48 for x,y in pairs)/len(pairs)-stats["raw"])>1e-14:
            raise ArithmeticError("raw comparison")
        ds = [tally([(i,y) for i,y,_ in chunk])["gap"] for chunk in blocks]
        valid = [x for x in ds if x is not None]
        rows.append(dict(high=measure,low=base,photons=photons,voltage=v,
                         session=mean(valid) if valid else None,session_pairs=len(valid),
                         adjacent=tally(adjacent),**stats))
    return dict(flags=[],files=files,trials=accepted,rejected=skipped,rows=rows,
                subject=subject,task=task,ref=ref[0] if ref else "dark",
                baselines=sorted(baselines),durations=sorted(durations),objects=fingerprints)


def summarize(rows,field,calibration):
    values = [r["estimates"][calibration][field] for r in rows]
    valid = [x for x in values if x is not None]
    peaks = []
    for j in (0,1,2,3):
        optimum = max((x[j] for x in valid),default=None)
        best = next((r for r,x in zip(rows,values) if x is not None and x[j]==optimum),None)
        peaks.append(dict(value=optimum,condition={key:best[key] for key in
                          ("low","high","gap","lower","balanced","first","second")} if best else None))
    return dict(outside=len(values)-len(valid),positive=sum(x[0]>0 for x in valid),
                best=peaks[0],change=peaks[1]["value"],basic=peaks[2]["value"])


def analyze(items):
    family = sum(len(z["rows"]) for z in items)
    allrows = []
    for z in items:
        for r in z["rows"]:
            allrows.append(dict(subject=z["subject"],task=z["task"],**score(r.copy(),family)))
    raw = Counter(x for z in items for x in z["objects"])
    selected = [r for r in allrows if r["high"]!=r["low"]]
    tasks = {}
    for task in ("Detection","Discrimination"):
        keep = [r for r in selected if r["task"]==task]
        tasks[task] = {key:{mode:summarize(keep,mode,key) for mode in ("point","trial","by_file")}
                       for key in LEVELS}
        tasks[task]["nominal"] = []
        for s in ("S1","S2","S3","S4","S5"):
            group = [r for r in keep if r["subject"]==s]
            tasks[task]["nominal"].append([summarize(group,mode,"retina")["best"]["value"]
                                           for mode in ("point","trial","by_file")])
    return dict(files=sum(z["files"] for z in items),repeated=sum(x>1 for x in raw.values()),
                trials=sum(z["trials"] for z in items),skipped=sum(z["rejected"] for z in items),
                groups=len(items),family=family,missing=sum(r["gap"] is None for r in allrows),
                controls=family-len(selected),nonzero=sum(r["lower"]>0 for r in selected),
                shifted=sum(r["adjacent_lower"]>0 for r in allrows),
                equal=sum(r["lower"]>0 and r["high"]==r["low"] for r in allrows),
                max_bias=max(abs(r["bias"] or 0.) for r in allrows),tasks=tasks)
