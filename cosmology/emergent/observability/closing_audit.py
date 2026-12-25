"""Check archived values without changing trajectories, thresholds or labels."""
from fractions import Fraction as F
import itertools
import json
from pathlib import Path
import sys
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict

AREA = Path(__file__).parent


def read(name):
    return json.loads((AREA/name).read_bytes())


def relation(word):
    return ("p" if word[0]==word[1] else "n")+("p" if word[1]==word[2] else "n")


def nearest(value,target,centres,extra):
    # Positive iff some same-class centre is strictly closer than all rivals.
    # An additional uniform template displacement is allowed independently.
    distances = [(abs(value-c),s==target) for c,s in centres]
    good = min(x for x,ok in distances if ok)
    bad = min(x for x,ok in distances if not ok)
    return bad-good-2*extra


def terminal(study):
    previous = read("restore_results.json")["records"]
    base = read("sequence_untreated.json")["grids"]["free_3"]["details"]
    centres = []
    for key in base:
        word = key.split("_")[-1]
        z = previous[key[:-3]+word[0]+"_fine"]["rows"][word]
        centres.append((F(z["wave"]["samples"][-1][1]),relation(word)))
    extra = max(F(a["radii"][-1]) for a in base.values())
    assert len(centres)==16 and len(set(tag for _,tag in centres))==4
    ordered = sorted(centres)
    boundaries = [(l+r)/2 for (l,a),(r,b) in zip(ordered,ordered[1:]) if a!=b]
    assert len(boundaries)>0
    values,wrong,unclear,blocked,risk = {},[],[],[],[]
    truth = {}
    recycled = {}
    method = ("fine","fd","space","time","separate")
    for a,d,h,signs in itertools.product("ab","id","id",itertools.product("pn",repeat=3)):
        word = "".join(signs)
        key = "_".join((a,d,h,word))
        tag = h+"_"+word
        records = [study["records"]["_".join((a,d,word[0],m))]["records"] for m in method]
        rows = [r[tag]["samples"] for r in records]
        if any(records[0][k]["blocked"] for k in (word[0],word[:2],tag)):
            blocked.append(key)
        def spread(row):
            return max(abs(F(x)-F(y)) for s,t in zip(rows[0],row) for x,y in zip(s[:2],t[:2]))
        e = F(10001,10**10)+4*max(map(spread,rows[1:4]))
        v = F(rows[0][-1][1])
        cls = relation(word)
        truth[key] = v,e,cls
        margin = nearest(v,cls,centres,0)
        clear = margin-2*e
        if margin< -2*e:
            wrong.append(key)
        elif clear<=0:
            unclear.append(key)
        if nearest(v,cls,centres,extra)<=2*e:
            risk.append(key)
        side = min(abs(v-b) for b in boundaries)
        values[key] = dict(clearance=float(clear),with_template_error=float(clear-2*extra),
                           boundary=float((side if margin>0 else -side)-e),
                           replica=float(spread(rows[4])),e=float(e))
        # Under replacement the only input to shot three is the first-installation
        # rotor in frame a and the third sign. Reuse the measured first output.
        terminal_value = previous[f"free_{a}_{word[-1]}_fine"]["rows"][word[-1]]["wave"]["samples"][-1][1]
        assert terminal_value==study["details"][key]["after_reset"]
        cell = recycled.setdefault(str(terminal_value),{})
        cell[cls] = cell.get(cls,0)+1
    assert len(values)==64 and all(len(c)==4 and len(set(c.values()))==1 for c in recycled.values())
    gaps = ((abs(x-y)-p-q,a,b) for (a,(x,p,k)),(b,(y,q,l)) in itertools.combinations(truth.items(),2)
            if k!=l)
    least,pair1,pair2 = min(gaps)
    flags = []
    if any(sorted(a)!=sorted(study[k]) for k,a in
           (("blocked",blocked),("wrong",wrong),("unclear",unclear))):
        flags.append("grade disagreement")
    if abs(float(least)-study["worst"]["margin"])>1e-14:
        flags.append("pair disagreement")
    assert nearest(F(1),"p",[(F(0),"p"),(F(2),"n")],0)==0
    return dict(flags=flags,wrong=wrong,unclear=unclear,blocked=blocked,template_risk=risk,
                min_gap=float(least),pair=[pair1,pair2],template_allowance=float(extra),
                max_replica=max(v["replica"] for v in values.values()),reset_classes=recycled,
                cuts=list(map(float,boundaries)),values=values,
                minima={k:min((v[k],s) for s,v in values.items())
                        for k in ("clearance","boundary","with_template_error")})


def refinement(study):
    archived = read("sequence_archive.json")["signed"]
    exact,levels,flags = {},{},[]
    for n,z in study["levels"].items():
        rows = z["items"]
        if len(rows)!=44:
            flags.append("coverage "+n)
        if n=="128":
            for k,v in rows.items():
                ref = archived[k]
                exact[k] = max(abs(v["peak"][1]-ref["peak"][1]),abs(v["full"]-ref["full"]),
                               abs(v["impulse"][1]-ref["impulse"][1]))
                if exact[k]>1e-10 or bool(v["blocked"])!=bool(ref["blocked"]):
                    flags.append("old "+k)
        if rows:
            key = max(rows,key=lambda k:abs(rows[k]["peak"][1]))
            levels[n] = dict(blocked=z["blocked"],signed=rows[key],key=key,
                             initial_failed=sum(v["original"] for v in rows.values()),
                             unresolved_after=sum(v["original"] and bool(v["blocked"]) for v in rows.values()),
                             new_failures=sum(not v["original"] and bool(v["blocked"]) for v in rows.values()),
                             worst_account=max(v["unexplained"] for v in rows.values()))
    return dict(flags=flags,levels=levels,replay=exact,max_delta=max(exact.values(),default=None))


def main(name):
    inputs = ["closing_audit.py"]
    rows,ids = parents("observability-"+name+"-score")
    assert len(rows)==1
    study = rows[0][1]["summary.json"]
    if study["lost"]:
        result = dict(flags=["missing evidence"],lost=study["lost"])
    elif name=="memory":
        inputs += ["sequence_untreated.json","restore_results.json"]
        result = terminal(study)
    else:
        inputs += ["sequence_archive.json"]
        result = refinement(study)
    evidence("summary",dict(**result,inputs=ids,sources={k:sha(AREA/k) for k in inputs}))
    verdict("gap" if result["flags"] else "diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
