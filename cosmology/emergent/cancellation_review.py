"""Cross-study contrasts without fitting or replacing any of the detector readings."""
import json
from . import cancellation as p, composition as m
from rip_queue.data import sha
from rip_queue.science import evidence,verdict

HERE = p.r.HERE


def read(name):
    return json.loads((HERE/(name+".json")).read_bytes())


def at_inferred(L):
    first = read("cancellation_results")["matrix"][str(L)]
    rows = []
    for order in (112,160):
        grid = p.Grid(L,order)
        rows.append([grid.solve(tuple(record["pair"]),m.INFERRED).contrast for record in first])
    comparisons = []
    for rec,u,v in zip(first,*rows):
        limit = 4*max(abs(v-u),1.e-13)
        comparisons.append(dict(pair=rec["pair"],C=v,change=v-u,resolved=abs(v)>limit))
    return dict(rows=comparisons,unresolved=[r["pair"] for r in comparisons if not r["resolved"]],
                largest=max(comparisons,key=lambda x:abs(x["C"])),smallest=min(comparisons,key=lambda x:abs(x["C"])))


def run():
    inputs = ["cancellation_results","composition_results","inertia_results","frequency_results","frequency_first"]
    root,comp,impulse,freq,failed = map(read,inputs)
    if any(v["flags"] for v in (root,comp,impulse,freq)) or not failed["flags"]:
        raise ValueError("unexpected study verdict")
    base = root["primary"]["384"]["fine"]
    actual = base["roots"][0]["load"]
    frozen = dict(offset=actual-p.AT,relative=actual/p.AT-1,
        G_relative=base["energy"]/p.FORECAST["predicted_G"]-1,
        quadratic_offset=base["leading_root"]-actual)
    # Both the original and the passive readings are retained in the source files.
    values = {}
    for kind in ("inferred","forecast","old"):
        for slope in ("previous","weak","faint"):
            tag = f"{kind}_384_{slope}"
            if tag not in impulse["reports"]:
                continue
            active = impulse["reports"][tag]
            passive = impulse["reports"]["passive_384_"+slope]
            grids = {}
            for n in active.keys() & passive.keys():
                now,ref = active[n],passive[n]
                readings = {}
                for t in ("8","16","24","32","40"):
                    a,b = now[t],ref[t]
                    diff = {k:{obs:a[k][obs]-b[k][obs] for obs in a[k]} for k in ("shift","acc4","acc8")}
                    readings[t] = dict(impulse=a["impulse"],excess=a["impulse"]-b["impulse"],
                        excess_error=a["impulse"]-b["impulse"]-now["inertial"],delta=diff)
                grids[n] = readings
            values[tag] = grids
    spectrum = {}
    for level in ("inferred","passive","forecast","old"):
        series = {}
        for tag,v in freq["rows"].items():
            k,L,n,edge = tag.split("_")
            if k!=level or L!="384" or edge!="closed" or not float(n):
                continue
            y = v["fine"]
            series[n] = dict(coefficient=(y["difference"][0]-y["equilibrium"])/float(n)**2,
                shift=y["difference"][0],resolved=v["resolved"],grid=v["change"])
        spectrum[level] = series
    primary = comp["rows"]["match_384_inferred_160"]
    return dict(sources={k:sha(HERE/(k+".json")) for k in inputs},script=sha(HERE/"cancellation_review.py"),
        frozen=frozen,pairs={str(L):at_inferred(L) for L in (384,512)},matched=primary["items"]["0.4"],
        motion=values,spectrum=spectrum,prior_flags=len(failed["flags"]),
        old_tail=failed["rows"]["inferred_384_0_closed"]["fine"]["tail"])


if __name__=="__main__":
    evidence("summary",run())
    verdict("diagnostic")
