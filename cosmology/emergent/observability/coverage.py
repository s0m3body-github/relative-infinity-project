"""Retrospective coverage across two resolutions. Never alter a registered score."""
import itertools
from collections import Counter
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import rotor, anchor, transfer, sequence as q, readout, memory, mesh


def main():
    packets,ids = parents("observability-anchor-run")
    runs = {p["part"]:files["reading.json"] for p,files in packets}
    assert sorted(runs)==sorted(anchor.grid())
    inputs = anchor.sources()
    assert all(r["sources"]==inputs for r in runs.values())
    original = readout.load("sequence_archive.json")
    assert set(ids)==set(original["inputs"])
    refinement = readout.load("mesh_results.json")
    assert refinement["sources"]==mesh.sources()
    extra = refinement["records"]
    final = readout.load("memory_results.json")
    assert final["sources"]==memory.sources()
    methods = {}
    for method in memory.METHODS:
        if method=="separate":
            continue
        waves = [row for key,run in final["records"].items() if key.endswith("_"+method)
                 for label,row in run["records"].items() if len(label)>2]
        assert len(waves)==64
        methods[method] = dict(blocked=sum(bool(row["blocked"]) for row in waves),
                               causes=dict(Counter(k for row in waves for k in row["blocked"])),
                               signed={k:max((row["peak"][k][1] for row in waves),key=abs)
                                       for k in ("P","matter_impulse","H","joint","charge")},
                               early=max(v["early"] for v in waves),
                               full=max((row["full_error"]["P"] for row in waves),key=abs))

    training = transfer.bank()
    reports,flags = {},[]
    for w in (0,1,2,4,8,"pair"):
        cases,grids = {},{}
        for k,a,s in itertools.product(anchor.keys(w),"ab",anchor.paths(3)):
            name = f"{k}_{a}_{s}"
            old = [q.history(runs[f"{k}_{a}_{s[0]}_{method}"],s) for method in rotor.METHODS]
            if name in mesh.keys():
                prefix = name[:-1]
                newer = [q.history(extra[f"{n}_{prefix}"],s) for n in (256,192)]
                cases[name] = newer+old
                grids[name] = 256
            else:
                cases[name] = old
                grids[name] = 128
        line = q.summarize(cases,training)
        before = original["grids"][str(w)+"_3"]
        for key,z in before["details"].items():
            if line["details"].get(key,{}).get("apparent")!=z["apparent"]:
                flags.append("changed old decision "+key)
        if line["missed"] or line["blocked"]:
            flags.append("missing "+str(w))
        values,absolute = {},[0,0]
        for key,row in line["details"].items():
            path = key.split("_")[-1]
            values[key] = (np.array([q.old.signals(z)[16:] for z in cases[key][0]]),row["radii"])
            call = transfer.decode(training[3],values[key][0][-1])
            grade = transfer.grade(call,path[-1],row["radii"][-1])["score"]
            absolute = [x+y for x,y in zip(absolute,grade)]
        reports[str(w)] = dict(grids=dict(Counter(grids.values())),final_sign=absolute,
                               intervals=readout.separation(values),**line)
    extra_files = ("coverage.py","memory_results.json","mesh_results.json","sequence_archive.json")
    evidence("summary",dict(flags=flags,panels=reports,memory=methods,inputs=ids,
                             sources={**mesh.sources(),**memory.sources(),
                                      **{f:sha(rotor.AREA/f) for f in extra_files}}))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main()
