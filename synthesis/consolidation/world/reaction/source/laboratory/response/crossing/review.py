"""Re-read the original worker packets and evaluate untouched heights and detector controls."""
import json
import sys
from itertools import product

import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import common as c, fountain as f

INDEX = np.arange(24)
TRAIN = c.PRIORITY & (INDEX<20)
KEEP = dict(first_five=TRAIN,direct=TRAIN & (INDEX%4!=3),wide=TRAIN & (INDEX%4==0))


def phase_metrics(a):
    z = abs(c.pulls(a))
    stat = abs((c.combined(a)-c.Y)/c.SE)
    return dict(primary=z[:,c.PRIORITY].max(1),all=z.max(1),stat=stat[:,c.PRIORITY].max(1),
                last=c.switched(a)[:,-1],upper=c.pulls(a)[:,21],
                **{k:z[:,mask].max(1) for k,mask in KEEP.items()})


def limits(v):
    return [float(min(v)),float(max(v))] if len(v) else None


def selections(labels,a,sets):
    m = phase_metrics(a)
    out = {}
    for key,ids in sets.items():
        i = np.flatnonzero(ids)
        if not len(i):
            out[key] = dict(total=0)
            continue
        def snapshot(j):
            return dict(setting=labels[j],primary=float(m["primary"][j]),all=float(m["all"][j]),
                        statistical=float(m["stat"][j]),upper=float(a[j,5,1]),
                        pull=float(m["upper"][j]),second=float(m["last"][j]))
        j = i[m["primary"][i].argmin()]
        r = dict(total=len(i),best=snapshot(j),best_stat=snapshot(i[m["stat"][i].argmin()]),
                 accepted={k:int(np.sum(m[k][i]<=2)) for k in ("primary","stat","all")},
                 range=limits(a[i,5,1]),successful=[labels[j] for j in i if m["primary"][j]<=2][:10])
        if key.startswith("axis"):
            r["forecast"] = {}
            for mask in KEEP:
                loss = m[mask][i]
                best = i[loss<=loss.min()+1.e-9]
                good = i[loss<=2.]
                r["forecast"][mask] = dict(minimum=float(loss.min()),ties=len(best),
                    selected=snapshot(best[0]),selected_range=limits(a[best,5,1]),
                    compatible=len(good),upper_range=limits(a[good,5,1]),
                    retained=int(np.sum(m["primary"][good]<=2)))
        out[key] = r
    return out


def timing(rows,old):
    # The first full saved variation is zero time and speed offset, for all placements.
    labels,values = [],[]
    for k,row in rows.items():
        if not k.endswith("_fine"):
            continue
        data = np.array(row["check"])[:,0]
        np.testing.assert_allclose(c.pulls(data[0]),old["checks"][k]["control"],atol=1.e-10)
        values.extend(data)
        labels.extend(k[:-5]+"/"+str(i) for i in range(len(data)))
    a = np.stack(values)
    axis = np.array([k.endswith("/0") for k in labels])
    lab = np.array([not k.startswith("trace_") for k in labels])
    sets = {"axis":axis&lab,"axis_with_trace":axis,"survey":lab}
    for clock in ("nominal","fixed","brake","coast","trace"):
        sets["axis_"+clock] = axis & [k.startswith(clock+"_") for k in labels]
    sets["axis_mid"] = axis & lab & ["_mid/" in k for k in labels]
    summary = selections(labels,a,sets)
    examples = {x["best"]["setting"] for x in summary.values()}
    for x in summary["axis"]["forecast"].values():
        examples.add(x["selected"]["setting"])
    scored = {k:c.score(a[labels.index(k)]) for k in sorted(examples)}
    return dict(groups=summary,detail=scored)


def optical(rows,old,coupled):
    coarse,fine = ("low","fine") if coupled else ("first","fine")
    def unpack(k):
        if coupled:
            return rows[k]["readings"]
        return rows[k]
    # Group two independent scrambles by physical input, keeping the coarser estimates.
    sets = {}
    for k in sorted(rows):
        if k in ("tests","pilot"):
            continue
        if coupled:
            group,seed,grid = k.rsplit("_",2)
        else:
            grid,rest = k.split("_",1)
            group,seed = rest.rsplit("_",1)
        sets.setdefault(group,{coarse:[],fine:[]})[grid].append(unpack(k))
    gates,values,changes,amps = [],[],[],[]
    unresolved = 0
    for group,v in sets.items():
        assert len(v[coarse])==len(v[fine])==2
        records = v[coarse]+v[fine]
        for gate in records[0]:
            r = [y[gate] for y in records]
            if any(y["phase"] is None for y in r):
                unresolved += 1
                continue
            l,b,u,w = np.array([y["phase"] for y in r])
            avg = (u+w)/2
            gates.append(group+"/"+gate)
            values.append(avg)
            changes.append(max(abs(u-w).max(),abs(avg-(l+b)/2).max()))
            amps.append(float(np.min([y["coherence"] for y in r])))
    a = np.stack(values)
    x = np.asarray(changes)
    stable = x<=.001
    amp = np.asarray(amps)
    usable = stable & (amp>=.01) if coupled else stable
    axis = np.array(["_axis_" in k for k in gates])
    survey = np.array(["_clear_" not in k and not k.startswith("trace_") for k in gates])
    keep = dict(axis=axis&survey&usable,survey=survey&usable,all_axis=axis&survey)
    split = [k.split("/") for k in gates]
    if coupled:
        center = np.array([k[2]=="0" for k in split])
        same = np.array([k[-1]=="common" for k in split])
        keep.update(axis_centred=axis&usable&center,axis_common=axis&usable&same,
                    survey_centred=usable&center,survey_common=usable&same)
        for tag in ("main","start","ramp","fast","delay"):
            keep["axis_"+tag] = axis&usable&[k.startswith(tag+"_") for k in gates]
        nominal = "main_axis_launch/central/0/brake/open/common"
    else:
        correct = np.array([k.startswith("corrected_") for k in gates])
        open_mask = np.array([k.endswith("/open") for k in gates])
        keep.update(axis_corrected=axis&correct&stable,axis_open=axis&open_mask&correct,
                    survey_corrected=correct&survey&stable,axis_trace=axis&~survey&stable)
        nominal = "corrected_axis_launch/open"
        assert set(np.array(gates)[~stable])==set(old["flags"])
    summary = selections(gates,a,keep)
    chosen = {nominal,*(q["best"]["setting"] for q in summary.values() if q["total"])}
    def detail(k):
        i = gates.index(k)
        return dict(score=c.score(a[i]),change=float(x[i]),amplitude=float(amp[i]))
    return dict(groups=summary,detail={k:detail(k) for k in sorted(chosen)},
                total=len(gates),unresolved=unresolved,numerical_flags=int((~stable).sum()),
                flagged_passes=int(np.sum((~stable)&(phase_metrics(a)["primary"]<=2))),
                stable=int(usable.sum()),max_change=float(max(x)),nominal=nominal)


def reference_channels():
    return [f"{n}/{kind}" for n in f.ORDERS for kind,p in f.OBS[n].items()
            if "reference" in p and abs(p["pull"])<=2]


def fountain(rows,old):
    priority = reference_channels()
    points = {}
    for name in sorted(rows):
        if not name.endswith("_fine"):
            continue
        data = rows[name]["predictions"]
        for key in data["2"]:
            p = f.evaluate(data,key)
            assert p["priority"]==priority
            a = p["readings"]
            score = lambda tag: abs(a[tag]["pull"]) if a[tag] else 1.e6
            label = name+"/"+key
            points[label] = dict(reference=p["reference"],all=p["worst"],
                  count=max(score(k) for k in priority if k.endswith("/count")),
                  delay=max(score(k) for k in priority if k.endswith("/time")),
                  both=max(score("90/count"),score("90/time")),
                  triplet=max(score("90/"+k) for k in ("count","contrast","time")),
                  contrast=score("90/contrast"),width=data["90"][key]["width"])
    out = {}
    for topic in ("central","physical","all"):
        valid = [k for k in points if topic=="all" or (abs(int(k.split("/")[-1]))<=1 and
                 (topic=="physical" or k.split("/")[-2]=="75"))]
        out[topic] = {}
        for tag in ("reference","all","count","delay","both","triplet"):
            selected = min(valid,key=lambda k:points[k][tag])
            name,key = selected.split("/",1)
            out[topic][tag] = dict(setting=selected,stats=points[selected],
                passes=sum(points[k][tag]<=2 for k in valid),
                low=f.evaluate(rows[name[:-4]+"low"]["predictions"],key)["readings"],
                high=f.evaluate(rows[name]["predictions"],key)["readings"])
    return dict(settings=len(points),priority=priority,groups=out)


def reentry(rows,old):
    recorded = {}
    for tag in old["summary"]:
        for width in old["summary"][tag]:
            a = rows["90_"+tag+"_fine"]["results"][width]
            b = rows["90_"+tag+"_low"]["results"][width]
            recorded[tag+"/"+width] = (a,b)
    results = {}
    for mode,L in product(("all","middle","intended","dephased"),("55","75","95")):
        def value(k,idx=0):
            return recorded[k][idx][mode]["counts"][L]
        k = min(recorded,key=lambda k:abs(value(k)["pull"]))
        point = dict(best=k,high=value(k),low=value(k,1),
                     count=limits([value(v)["predicted"] for v in recorded]),
                     passes=sum(abs(value(v)["pull"])<=2 for v in recorded))
        if mode!="dephased":
            vis = {k:v[0][mode]["contrast"] for k,v in recorded.items()}
            near = min(vis,key=lambda k:abs(vis[k]["pull"]))
            point.update(contrast=limits([q["predicted"] for q in vis.values()]),
                         nearest=near,nearest_visibility=vis[near],
                         time=recorded[k][0].get("time") if mode=="all" else None)
        results[mode+"/"+L] = point
    differences = [v[0]["all"]["number"]-v[0]["intended"]["number"] for v in recorded.values()]
    return dict(comparisons=len(recorded),best=results,return_minus_intended=limits(differences),
                example=recorded["nominal_1000_locked/2.0"][0])


def review(key):
    source = c.HERE/(key+"_results.json")
    old = json.loads(source.read_text())
    packets,ids = parents("world-"+key+"-run")
    assert set(ids)==set(old["inputs"])
    rows = {}
    for parameters,files in packets:
        z = files["reading.json"]
        assert parameters==z["parameters"] and z["sources"]==old["sources"]
        rows[parameters["part"]] = z["row"]
    tests = c.tests("review")
    if key in ("cloud","coupled"):
        result = optical(rows,old,key=="coupled")
    else:
        result = {"steer":timing,"fountain":fountain,"reentry":reentry}[key](rows,old)
    changed = [job for job,digest in ids.items() if old["inputs"][job]!=digest]
    return dict(study=key,tests=tests,changed=changed,parents=len(ids),original=sha(source),
                result=result)


if __name__=="__main__":
    data = review(sys.argv[1])
    evidence("summary",data)
    verdict("diagnostic" if data["tests"]["ok"] and not data["changed"] else "gap")
