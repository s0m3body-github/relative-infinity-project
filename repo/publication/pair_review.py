"""Check the fine graph change, the four panels and the independent embedding comparison."""
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents

base = Path("repo/publication/drafts/hidden-phase-review")
sys.path.insert(0,str(base.resolve()))
import all_pairs
import crossing_figure
import padding
from chromatic import check
from returns import load

def compare():
    parents_data,ids = parents("recurring-padding-score")
    check(len(parents_data)==1,"one independent comparison")
    result = parents_data[0][1]["summary.json"]
    rec = padding.score(result["rows"])
    check(all(rec[k]==result[k] for k in rec),"archived score")
    cases = {(r["j"],r["n"],r["mode"]):r for r in rec["rows"]}
    old = load("sensitive")
    drifts = []
    for i,j in enumerate(padding.PAIR):
        a,b = cases[j,8,"left"]["records"],old[str(i)]["records"]
        drifts.append(max(abs(m[k]-n[k]) for m,n in zip(a,b,strict=True) for k in n))
    audit = []
    for n in (4,8):
        for mode in padding.MODES:
            rows = [r for r in rec["changes"] if r["n"]==n and r["mode"]==mode]
            audit.append(dict(n=n,mode=mode,reflection=max(r["defect"] for r in rows),
               maximum_charge_error=max(abs(r["charge"]) for j in padding.PAIR for r in cases[j,n,mode]["records"]),
               difference=max(abs(d) for r in rows for d in r["to_fixed"]),terminal=rows[-1]["gap"]))
    return dict(inputs=ids,max_replay_difference=drifts,rows=audit,flags=rec["flags"],compatible=rec["compatible"])


if __name__=="__main__":
    drawing = crossing_figure.draw()
    ET.fromstring(drawing)
    evidence("graphic",dict(svg=drawing))
    evidence("pairs",all_pairs.audit())
    evidence("summary",compare())
    verdict("diagnostic")
