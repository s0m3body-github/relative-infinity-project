"""Cross the choice of temporal weighting with the frequency constraint, on identical events."""
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from .review import read
from . import weighting as w

REPORT = dict(spatial_percent=10.6717,ratio_percent=[10.67173,10.67893,10.68308],
              uniform_percent=[.902,.730,.657],hann_percent=[.467,.463,.465],
              final=[.965202,-.965210])
SUM = {"0":[.076875,.074224,.077377],"linear":[.017255,.008317,.005578]}


def evaluate():
    source = w.archive()
    rows,hashes = collect("recurring-weighting-run",w.GRID,lambda r:r["inputs"]==source)
    history = {(s["data"]["parameters"]["phase"],s["data"]["parameters"]["law"],
                s["data"]["parameters"]["resolution"]):s["data"] for s in read("first-receivers")}
    flags,changes = [],{}
    for (law,n),r in rows.items():
        key = law+"/"+n
        err = {k:r["last"][k]-v for k,v in r["first"].items()}
        if abs(err["Q"])>1.e-7 or abs(err["P"])>1.e-7 or abs(err["E"])>.001:
            flags.append([key,"conservation",err])
        for side,reading in r["sides"].items():
            for i,rec in enumerate(reading["windows"]):
                if not all(rec[tag][mode]["ok"] for tag in ("uniform","hann","hann_squared")
                           for mode in ("free","opposite")):
                    flags.append([key,side,i,"fit"])
                if ("16",law,n) in history:
                    old = history["16",law,n]["sides"][side]["array"][i]
                    if any(abs(rec["baseline"][k]-old[k])>1.e-7 for k in old):
                        flags.append([key,side,i,"original replay"])
        diffs = []
        for i,v in enumerate(r["sides"]["right"]["windows"]):
            a,b = v["uniform"]["free"],v["hann"]["free"]
            item = dict(weight_pp=100*(b["mismatch"]-a["mismatch"]),
                        solver_pp=100*(a["mismatch"]-v["baseline"]["locked_error"]),
                        constraint_pp={k:100*(v[k]["opposite"]["mismatch"]-v[k]["free"]["mismatch"])
                                       for k in ("uniform","hann","hann_squared")})
            if (law,n)==("1","32"):
                item["reported_delta_pp"] = dict(
                    uniform=100*a["mismatch"]-REPORT["uniform_percent"][i],
                    hann=100*b["mismatch"]-REPORT["hann_percent"][i],
                    ratio=100*a["ratio"]-REPORT["ratio_percent"][i])
                if i==2:
                    item["delta_omega"] = [a[t]-v0 for t,v0 in zip(("positive","negative"),REPORT["final"])]
            diffs.append(item)
        changes[key] = diffs
    sums = {}
    for law,ref in SUM.items():
        records = history["0",law,"16"]["sides"]["right"]["array"]
        sums[law] = [dict(unweighted=v["intensity"],weighted=4*v["intensity"],reported=s,
                          difference=v["intensity"]-s) for v,s in zip(records,ref,strict=True)]
    return dict(inputs=hashes,archive=source,flags=flags,reported=REPORT,changes=changes,
                old_array=sums,readings={a+"/"+n:r for (a,n),r in rows.items()})


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
