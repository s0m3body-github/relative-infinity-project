"""Preserve disagreements between the two detector fits and both low-spin intervals."""
from itertools import product
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import transfer as t

AXES = t.m.AXES


def get():
    packets,hashes = parents(["shell-binary","shell-third"])
    archive = t.archive()
    jobs = {}
    for p,files in packets:
        r = files["reading.json"]
        if p!=r["parameters"] or archive!=r["inputs"]:
            raise ValueError("unmatched transfer")
        k = p["name"],p["axis"],p.get("chirp"),p.get("ratio")
        if k in jobs:
            raise ValueError("duplicate choice")
        jobs[k] = r
    full = set(product(t.ARCHIVE,AXES,t.GW["chirps"],t.GW["ratios"])) | set(product(t.ARCHIVE,AXES,[None],[None]))
    if set(jobs)!=full:
        raise ValueError("missing input")
    return jobs,hashes


def evaluate(jobs):
    groups = {}
    flags = []
    for name in t.ARCHIVE:
        pairs = {}
        radii = {}
        for z,q in product(t.GW["chirps"],t.GW["ratios"]):
            a,b = [jobs[name,axis,z,q] for axis in AXES]
            key = z+"/"+q
            if ("effective" in a)!=("effective" in b):
                flags.append([name,key,"mass"])
            if not all("effective" in r for r in (a,b)):
                pairs[key] = None
                continue
            err = abs(a["effective"]/b["effective"]-1)
            surface = max(row["residual"] for r in (a,b) for row in r["rows"])
            if err>1e-4 or surface>1e-5:
                flags.append([name,key,"numerics"])
            pairs[key] = {field:[r[field] for r in (a,b)] for field in ("effective","signed","hpd","central")}
            pairs[key].update(error=err,surface=surface)
        for i,target in enumerate(t.PSR["masses"]):
            rows = [jobs[name,axis,None,None]["rows"][i] for axis in AXES]
            if any(row["target"]!=target for row in rows):
                raise ValueError("mass drift")
            for mode in ("spin","static"):
                key = str(target)+"/"+mode
                a,b = [row[mode] for row in rows]
                if bool(a)!=bool(b):
                    flags.append([name,key,"mass"])
                if not a or not b:
                    radii[key] = None
                    continue
                radial = [r["radial"] for r in (a,b)]
                if (abs(a["km"]-b["km"])>.001 or max(r["residual"] for r in radial)>2e-5
                    or any(abs(r["mass"]-target)>1e-5 for r in (a,b))):
                    flags.append([name,key,"numerics"])
                stable = all(min(r["square"],r["ref"])>0 and r["speed"]<=1 for r in radial)
                good = stable and a["window"] and b["window"]
                radii[key] = dict(km=[a["km"],b["km"]],stable=stable,spin_ok=a["window"] and b["window"],
                                 signed=[a["error"],b["error"]],
                                 inside=[good and a["error"][j]==b["error"][j]==0. for j in (0,1)])
        valid = [v for v in pairs.values() if v]
        estimates = [x for v in valid for x in v["effective"]]
        center = radii["1.44/spin"]
        hp = sum(v["hpd"]==[0.,0.] for v in valid)
        symmetric = sum(v["central"]==[0.,0.] for v in valid)
        label = dict(frozen=name in t.D["frozen_before_transfer"],available=len(valid),
                    range=[min(estimates),max(estimates)] if estimates else [],
                    hpd=hp,central=symmetric,third=center,
                    transfer=bool(len(pairs)==hp==symmetric and center and all(center["inside"]) and
                                  not any(f[0]==name for f in flags)))
        groups[name] = dict(summary=label,tidal=pairs,pulsar=radii)
    return dict(flags=flags,groups=groups,summary={name:v["summary"] for name,v in groups.items()})


if __name__=="__main__":
    jobs,hashes = get()
    evidence("summary",dict(inputs=hashes,archive=t.archive(),**evaluate(jobs)))
    verdict("diagnostic")
