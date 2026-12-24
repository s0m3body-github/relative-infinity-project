"""Cross the two equilibrium solvers before applying either X-ray analysis."""
from itertools import product
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import material as m


def key(params):
    return params["strength"],params.get("gate","none"),params.get("speed","contact")


def inputs():
    packets,hashes = parents(["shell-contact","shell-core"])
    archive = m.archive()
    entries = {}
    for p,files in packets:
        r = files["reading.json"]
        if p!=r["parameters"] or archive!=r["inputs"]:
            raise ValueError("unmatched equilibrium")
        label = (*key(p),p["axis"])
        if label in entries:
            raise ValueError("duplicate material")
        entries[label] = r
    want = set(product(m.BASE,m.GATE,m.SPEED,m.AXES)) | set(product(m.CONSTANT,["none"],["contact"],m.AXES))
    if set(entries)!=want:
        raise ValueError("incomplete comparison")
    return entries,hashes


def inspect(x,y):
    # A missing peak or branch is unresolved. A missing target gives no support.
    issues = []
    peak = [r["upper"]["mass"] for r in (x,y)]
    if not x["peaks"] or not y["peaks"] or abs(peak[0]-peak[1])>5e-5:
        issues.append("peak")
    if x["max_defect"]>2e-5:
        issues.append("exterior")
    heavy = min(peak)>=1.94
    pairs = {}
    for tag,a in x["rows"].items():
        b = y["rows"][tag]
        if (a is None)!=(b is None):
            issues.append(tag+"/existence")
        if not a or not b:
            pairs[tag] = None
            continue
        case,offset,read = tag.split("/")
        radio = m.INPUT["radio"][case]
        target = radio["mass"]+int(offset)*radio["width"]
        km = [v["km"] for v in (a,b)]
        valid = all(v["valid"] for v in (a,b))
        if abs(km[0]-km[1])>.001 or max(abs(v["mass"]-target) for v in (a,b))>1.e-5:
            issues.append(tag+"/integral")
        if [v["errors"]==[0.,0.] for v in (a,b) if "errors" in v] in ([True,False],[False,True]):
            issues.append(tag+"/edge")
        status = dict(km=km,spin_ok=valid,
                      inside=[all(v["errors"][k]==0. for v in (a,b)) for k in range(2)] if "errors" in a else [],
                      delta=a.get("errors",[]),reference_delta=b.get("errors",[]))
        if "radial" in a:
            checks = [v["radial"] for v in (a,b)]
            lo = min(min(r["ref"],r["square"]) for r in checks)
            hi = max(max(r["ref"],r["square"]) for r in checks)
            if (lo<=0<=hi or max(r["residual"] for r in checks)>2.e-5
                or hi-lo>.1*max(abs(hi),abs(lo))):
                issues.append(tag+"/mode")
            status.update(modes=[lo,hi],stable=lo>0,
                          speed2=max(r["speed"] for r in checks))
        pairs[tag] = status
    def allowed(case,offset,read,k=None):
        v = pairs[f"{case}/{offset}/{read}"]
        return bool(v and v["spin_ok"] and (all(v["inside"]) if k is None else v["inside"][k]))
    def possible(case):
        return [i for i in (-1,0,1) if allowed(case,i,"spin")]
    def stable(tag):
        row = pairs[tag]
        return bool(row and row["stable"] and row["speed2"]<=1.)
    central = ["light","heavy"]
    low,high = [possible(z) for z in central]
    radial = all(stable(tag) for tag in ("light/0/spin","heavy/0/spin","triple/0/static"))
    controls = heavy and not issues
    return dict(peak=peak,peaks_found=[len(x["peaks"]),len(y["peaks"])],issues=issues,
        heavy=heavy,radial=radial,central=bool(controls and radial and 0 in low and 0 in high),
        first=bool(controls and radial and all(allowed(z,0,"spin",0) for z in central)),
        other=bool(controls and radial and all(allowed(z,0,"spin",1) for z in central)),
        static=bool(controls and all(allowed(z,0,"static") for z in central)),
        sampled=bool(controls and low and high),all_offsets=bool(controls and radial and len(low)==len(high)==3),
        light_offsets=low,heavy_offsets=high,
        anchor={tag:v for tag,v in pairs.items() if "/0/" in tag})


def score(entries):
    labels = sorted({key(row["parameters"]) for row in entries.values()})
    rows = {"/".join(k):inspect(*(entries[(*k,a)] for a in m.AXES)) for k in labels}
    summary = {}
    for name in ("contact","core"):
        group = {k:r for k,r in rows.items() if (k.endswith("/contact"))==(name=="contact")}
        summary[name] = dict(total=len(group),flags={k:r["issues"] for k,r in group.items() if r["issues"]},
            **{t:[k for k,r in group.items() if r[t]]
               for t in ("heavy","radial","central","first","other","static","sampled","all_offsets")})
    return dict(summary=summary,rows=rows)


if __name__=="__main__":
    entries,hashes = inputs()
    evidence("summary",dict(inputs=hashes,archive=m.archive(),**score(entries)))
    verdict("diagnostic")
