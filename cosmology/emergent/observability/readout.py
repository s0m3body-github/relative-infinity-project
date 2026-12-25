"""Retrospective memory and cost audit. Use only archived traces and error radii."""
import itertools
import json
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import sequence as q, anchor, rotor

FILES = ("readout.py","test_readout.py","sequence_results.json","sequence_archive.json",
         "sequence_untreated.json","restore_results.json")


def separation(record):
    # max_pairwise over all allowed coordinates, then worst opposing pair,
    # versus the best *common* single coordinate after taking the worst pair.
    pairs = [(a,b) for a,b in itertools.combinations(record,2)
             if q.products(a.split("_")[-1])!=q.products(b.split("_")[-1])]
    if not pairs:
        return None
    diff = np.array([record[a][0]-record[b][0] for a,b in pairs])
    r = np.array([np.add(record[a][1],record[b][1]) for a,b in pairs])
    margin = abs(diff)-r[:,:,None,None]
    def event(i,j,k,t):
        return dict(pair=list(pairs[i]),shot=j+1,time=2+k/8,channel=t,
                    signed=float(diff[i,j,k,t]),margin=float(margin[i,j,k,t]))
    def limiting(last):
        a = margin[:,-1:] if last else margin
        i = int(a.max(axis=(1,2,3)).argmin())
        j,k,t = map(int,np.unravel_index(a[i].argmax(),a[i].shape))
        return event(i,margin.shape[1]-1 if last else j,k,t)
    j = margin.shape[1]-1
    common = margin[:,j].min(axis=0)
    def coordinate(k,t):
        return event(int(margin[:,j,k,t].argmin()),j,k,t)
    k,t = map(int,np.unravel_index(common.argmax(),common.shape))
    times = np.flatnonzero(common.max(axis=1)>0)
    series = np.flatnonzero(np.minimum.accumulate(-margin[:,j].max(axis=2),axis=1).max(axis=0)<0)
    return dict(pairs=len(pairs),full=limiting(False),last=limiting(True),
                first_last=2+int(series[0])/8 if len(series) else None,
                single=coordinate(k,t),terminal=[coordinate(32,u) for u in range(2)],
                first_sample=coordinate(int(times[0]),int(common[times[0]].argmax())) if len(times) else None,
                margins=common.tolist())


def budgets(rows):
    fields = {}
    def collect(key,z):
        fields.setdefault(key,[]).append(z)
    for history in rows:
        stage,wave = history["stage"],history["wave"]
        for k in ("gross","recovered","work","clearance"):
            collect(k,stage[k])
        for k in ("relative","source"):
            collect(k,stage[k]["fraction"])
        for k,v in stage["residual"].items():
            collect("stage_"+k,v)
        for k,v in wave["flux"].items():
            collect("flux_"+k,v)
        for k,v in wave["peak"].items():
            collect("peak_"+k,v[1])
        for k,v in wave["full_error"].items():
            collect("full_"+k,v)
        collect("early",wave["early"])
    return {k:dict(low=min(v),mean=float(np.mean(v)),high=max(v)) for k,v in fields.items()}


def load(name):
    return json.loads((rotor.AREA/name).read_bytes())


def main():
    packets,ids = parents("observability-anchor-run")
    runs = {}
    for p,f in packets:
        key,row = p["part"],f["reading.json"]
        assert row["part"]==key and row["sources"]==anchor.sources()
        runs[key] = row
    assert sorted(runs)==sorted(anchor.grid())
    seq = load("sequence_results.json")
    free = load("restore_results.json")["records"]
    pilot = load("sequence_archive.json")
    assert set(ids)==set(pilot["inputs"])
    panels = {}
    for i in (2,3):
        panels["free_"+str(i)] = (load("sequence_untreated.json")["grids"]["free_"+str(i)],free)
        for w in (0,1,2,4,8,"pair"):
            name = f"{w}_{i}"
            panels[name] = (pilot["grids"][name],runs)
    for i in (1,2,3):
        panels["seq_"+str(i)] = (seq["uses"][str(i)],seq["records"])
    output,flags = {},[]
    for name,(result,table) in panels.items():
        rec,raw = {},[]
        for key,z in result["details"].items():
            path = key.split("_")[-1]
            parent = key[:-len(path)]+path[0]+"_fine"
            history = q.history(table[parent],path)
            assert all(not x["wave"]["blocked"] and not x["stage"]["blocked"] for x in history)
            rec[key] = (np.array([q.old.signals(x)[16:] for x in history]),z["radii"])
            raw.append(history[-1])
        check = separation(rec)
        if check:
            w = result["comparison"]["worst"]["margin"]
            if abs(w-check["full"]["margin"])>1e-12:
                flags.append("mismatch "+name)
        output[name] = dict(usable=len(rec),total=result["cases"],comparison=check,
                            physical=budgets(raw),max_radius=max(max(z[1]) for z in rec.values()))
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_"+k for k in ("readout","sequence","anchor","service")]))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(flags=flags,panels=output,inputs=ids,tests=tests.testsRun,
                             failures=[str(v[0]) for v in tests.errors+tests.failures],
                             sources={**q.sources(),**anchor.sources(),
                                      **{f:sha(rotor.AREA/f) for f in FILES}}))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main()
