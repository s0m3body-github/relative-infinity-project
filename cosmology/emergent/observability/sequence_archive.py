"""Apply a later relational question to earlier records without refitting the rule."""
import sys
import json
import itertools
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import anchor, rotor, restore, sequence as q, transfer


def timing(cases):
    # For every distinct-class pair find the first strict separation as time advances.
    # A previous shot is already complete at the beginning of a new shot.
    signals = {}
    for key,rows in cases.items():
        full = np.array([[q.old.signals(z) for z in run] for run in rows])
        radii = 1.e-6+1.e-10+4*abs(full[1:]-full[0]).max(axis=(0,2,3))
        signals[key] = full[0,:,16:],radii
    last = -1
    witness = None
    for a,b in itertools.combinations(signals,2):
        if q.products(a.split("_")[-1])==q.products(b.split("_")[-1]):
            continue
        x,r = signals[a]
        y,s = signals[b]
        feasible = (abs(x-y).max(axis=2)>(r+s)[:,None])
        j = np.flatnonzero(feasible)
        if not len(j):
            return None
        if j[0]>last:
            last = int(j[0])
            witness = [a,b]
    if last<0:
        return None
    return dict(shot=last//33+1,time=2+(last%33)/8,witness=witness)


def main(free):
    stem = "restore" if free else "anchor"
    packets,ids = parents("observability-"+stem+"-run")
    table,lost,flags = {},{},[]
    source = restore.sources() if free else anchor.sources()
    for p,f in packets:
        key,row = p["part"],f["reading.json"]
        if "lost" in row:
            lost[key] = row["lost"]
            continue
        assert row["sources"]==source and row["part"]==key
        table[key] = row
    expected = [k for k in restore.grid() if k.startswith("free_")] if free else anchor.grid()
    assert sorted(list(table)+list(lost))==sorted(expected)
    if lost:
        flags.append("missing parent")
    old = json.loads((rotor.AREA/"anchor_results.json").read_bytes())
    training = transfer.bank()
    grids,adverse = {},{}
    for size in (2,3):
        for width in (("free",) if free else (0,1,2,4,8,"pair")):
            angles = ["free"] if free else anchor.keys(width)
            cases = {}
            for k,a,s in itertools.product(angles,"ab",anchor.paths(size)):
                key = f"{k}_{a}_{s}"
                rows = [q.history(table[root],s) if root in table else []
                        for root in (f"{k}_{a}_{s[0]}_{m}" for m in rotor.METHODS)]
                cases[key] = rows
                if width==8 and rows[0] and size==3:
                    v = rows[0][-1]["wave"]
                    adverse[key] = dict(peak=v["peak"]["P"],impulse=v["peak"]["matter_impulse"],
                                        full=v["full_error"]["P"],blocked=v["blocked"])
            line = q.summarize(cases,training)
            name = f"{width}_{size}"
            if not free and sorted(line["blocked"])!=sorted(old["grids"][name]["blocked"]):
                flags.append("exclusions "+name)
            line["first_on_usable"] = timing({k:cases[k] for k in line["details"]})
            line["wrong"] = [k for k,z in line["details"].items() if z["minimum"]>0 and not z["correct"]]
            line["score_bounds"] = [line["robust"]/line["cases"],1-len(line["wrong"])/line["cases"]]
            if line["blocked"] or line["missed"]:
                flags.append("incomplete "+name)
            if line["comparison"]["unresolved"]:
                flags.append("unresolved "+name)
            grids[name] = line
    evidence("summary",dict(inputs=ids,grids=grids,lost=lost,flags=flags,signed=adverse,
                             sources={**source,**q.sources(),**{k:sha(rotor.AREA/k) for k in
                                      ("anchor_results.json","sequence_archive.py")}}))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main(sys.argv[1]=="untreated")
