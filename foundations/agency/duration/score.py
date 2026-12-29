"""One independent held-out person per job. Only aggregate errors leave the job."""
import hashlib
from collections import Counter
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .archive import HERE, REGIONS, rows, region_files
from .trace import (BASE_FILES, design, split, fold_audit, read_region, published, align)
from .prediction import (fit, shared_features, primary, increment, comparison, permute,
                         motion, contrast, uncertainty, mean)

STUDY = "agency-duration-report"
PARTS = ["tests","key"]+[f"held{p}" for p in range(1,41)]


def responses():
    vals = [r["humanReport"] for r in rows("master.csv",["humanReport"])]
    x = np.array([float(v) if v and v!="NA" else np.nan for v in vals])
    return np.where((x>=0)&(x<=40),x,np.nan)


def check_key():
    table,pairs = design()
    join,blocks = align(table,dict(region_files("salient","rVO")))
    master = responses()
    check = np.array([float(blocks[join[raw,block]][trial-1].report)
                      for _,raw,block,trial,*_ in table])
    check = np.where((check>=0)&(check<=40),check,np.nan)
    mismatch = int((~np.isclose(master,check,rtol=0,atol=.0001,equal_nan=True)).sum())
    people = len(set(map(tuple,table[:,:2])))
    return dict(flags=[] if not mismatch and people==40 else ["response key"],
                mismatch=mismatch,max_difference=float(np.nanmax(abs(master-check))),
                people=people,trials=len(table),unmatched=len(table)-2*len(pairs),
                unavailable=int(np.isnan(master).sum()),blocks=len(join))


def read_signals(t):
    signals = []
    matches = None
    for region in (*REGIONS[:3],"rBA22","rBA2"):
        a,flags,join = read_region(t,region)
        if flags or (matches is not None and matches!=join):
            raise ValueError(f"{region} alignment failed")
        matches = join
        signals.append(a)
    return signals


def sign_counts(x,y):
    mask = x!=0
    prod = x[mask]*y[mask]
    return dict(agreed=int((prod>0).sum()),opposed=int((prod<0).sum()),
                tied=int((prod==0).sum()))


def evaluate_person(person):
    t,pairs = design()
    signals = read_signals(t)
    visual = signals[:3]
    shared = shared_features(t,pairs,visual)
    reference = fold_audit(person)
    y = contrast(responses(),pairs)
    good = np.isfinite(y)
    train,test = split(t,pairs,person)
    train &= good
    test &= good
    people = t[pairs[:,0],0]
    if not train.any() or not test.any() or person in people[train]:
        raise ValueError("unscorable fold")
    base,extra,raw,changes,threshold = primary(shared,visual,pairs,train)
    if train.sum()==reference["train"] and threshold!=reference["threshold"]:
        raise ValueError("threshold")
    primary_result = comparison(base,extra,y,train,test)
    flags = list(reference["flags"])
    # The outcome vector is not supplied to any feature constructor.
    altered = y.copy()
    altered[~train] = 100000
    full = np.column_stack([base,extra])
    if not np.array_equal(fit(full,y,train,test)[0],fit(full,altered,train,test)[0]):
        flags.append("held-out outcome leakage")
    summaries = {"primary":primary_result}
    design_only,activity = shared
    errors = dict(zero=mean(abs(y[test])))
    models = dict(design=design_only,activity=np.column_stack(shared),
                  counts=np.column_stack([design_only,changes]),
                  uncounted=base[:,:-1])
    for label,X in models.items():
        prediction,_ = fit(X,y,train,test)
        errors[label] = mean(abs(prediction-y[test]))
    # Competing regions, time reversal and a permutation of signed increments.
    # Only the added counter and its corresponding crossing count change.
    x = visual[-1][1]
    controls = {"auditory":(signals[3][1],75),"somatic":(signals[4][1],75),
                "back":(permute(x,"back"),75),"shuffle":(permute(x,"shuffle"),75),
                "q65":(x,65),"q85":(x,85)}
    for label,(trace,percentile) in controls.items():
        all_events,retained,_ = motion(trace,pairs[train].ravel(),percentile)
        design_alt = np.column_stack([base,contrast(all_events,pairs)])
        if label in ("q65","q85"):
            design_alt = np.column_stack([base[:,:-1],contrast(all_events,pairs)])
        summaries[label] = comparison(design_alt,contrast(retained,pairs),y,train,test)
    # Sensitivity checks that deliberately use archival summary features.
    net = np.array([float(r["predictedDuration"]) for r in rows("network.csv",["predictedDuration"])])
    archive = np.column_stack([published(k).T for k in REGIONS[:3]])
    for label,stored in (("network",net),("archive",archive)):
        if not np.isfinite(stored).all():
            flags.append(label+" nonfinite")
            continue
        z = np.column_stack([base,contrast(stored,pairs)])
        summaries[label] = comparison(z,extra,y,train,test)
    guarded = t.copy()
    guarded[t[:,0]==person,7] -= 60
    guarded[t[:,0]==person,8] += 60
    window,_ = split(guarded,pairs,person)
    window &= good
    X,W,*_ = primary(shared,visual,pairs,window)
    summaries["guard"] = comparison(X,W,y,window,test)
    shifted = y.copy()
    shifted[train] = np.roll(y[train],1)
    summaries["misaligned"] = comparison(base,extra,shifted,train,test)
    summaries["injection"] = comparison(base,extra,3.*extra,train,test)
    if summaries["injection"]["slope"]<=0:
        flags.append("injected slope")
    # Delete one other person and recalibrate each training feature and fit.
    deletion = {}
    for other in range(1,41):
        if person!=other:
            keep = train & (people!=other)
            xx,ee,*_ = primary(shared,visual,pairs,keep)
            deletion[str(other)] = increment(xx,ee,y,keep,test)[0]
    clash = test & (raw*extra<0)
    return dict(flags=flags,train=int(train.sum()),test=int(test.sum()),
                ties=int((y[test]==0).sum()), threshold=threshold,errors=errors,
                disagreements=sign_counts(extra[clash],y[clash]),
                all_differences=sign_counts(extra[test],y[test]),summaries=summaries,
                deletion=deletion,signature=hashlib.sha256(
                    np.ascontiguousarray(full[test],dtype="<f8").tobytes()).hexdigest())


def evaluate(part):
    if part=="tests":
        return tests(*[__package__+".test_"+k for k in ("archive","trace","prediction")])
    if part=="key":
        return check_key()
    return evaluate_person(int(part[4:]))


def summarize(rows,metric):
    entries = [r["summaries"][metric] for r in rows]
    avg = {k:mean([z[k] for z in entries]) for k in entries[0]}
    avg.update(interval=uncertainty([z["gain"] for z in entries]),
               positive_slopes=sum(z["slope"]>0 for z in entries),
               improved=sum(z["gain"]>0 for z in entries))
    return avg


def review(results):
    rows = [results[k] for k in PARTS[2:]]
    flags = [k for k in PARTS if results[k]["flags"]]
    metrics = set.intersection(*(set(r["summaries"]) for r in rows))
    summary = {k:summarize(rows,k) for k in sorted(metrics)}
    simple = {k:mean([r["errors"][k] for r in rows]) for k in rows[0]["errors"]}
    paired = {key:dict(sum((Counter(r[key]) for r in rows),Counter()))
              for key in ("disagreements","all_differences")}
    main = summary["primary"]
    deletes = [mean([r["deletion"][p] for r in rows if p in r["deletion"]])
               for p in map(str,range(1,41))]
    se = float(np.std(deletes)*np.sqrt(len(deletes)-1))
    jack = [main["gain"]-1.96*se,main["gain"]+1.96*se]
    support = min(main["interval"][0],jack[0])>0 and main["slope"]>0
    loss = max(main["interval"][1],jack[1])<=0
    status = "supported" if support else ("defeated" if loss else "unresolved")
    total = sum(r["test"] for r in rows)
    valid = results["key"]
    if len(set(r["signature"] for r in rows))!=40 or total>1164 or total<1164-valid["unavailable"]:
        flags.append("coverage")
    return dict(flags=flags,decision="withhold" if flags else status,
                units="report difference in seconds",people=len(rows),pairs=total,
                dropped=1164-total, ties=sum(r["ties"] for r in rows),simple=simple,
                comparisons=summary,paired=paired,jackknife=jack,
                jackknife_replicates=deletes,tests=results["tests"]["tests"])


if __name__=="__main__":
    files = BASE_FILES+[HERE/f for f in ("trace.py","protocol.md","test_prediction.py","prediction.py")]
    run(STUDY,PARTS,files,evaluate,review)
