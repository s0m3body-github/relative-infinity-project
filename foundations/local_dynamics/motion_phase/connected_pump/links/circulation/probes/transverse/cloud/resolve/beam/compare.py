"""Direct offsets, equal-mean image mixtures and three independent discretizations."""
import json
from pathlib import Path
import sys
from rip_queue.study_inputs import plans,load
from rip_queue.science import evidence,verdict
from rip_queue.data import sha
from .analysis import ROOT,evaluate
from .. import paired
from ... import study as s

OLD={"depth":{"finehalf":0,"lower":-3,"higher":3},
     "clock":{"finequarter":0},"space":{"finest":0}}


def read(name):
    return json.loads((ROOT/(name+".json")).read_text())


def group(name):
    previous=OLD["depth" if name=="prior" else name]
    extra=[r for r in read("interim") if r["parameters"]["level"] in previous]
    spec=plans(ROOT,[] if name=="prior" else ["beam-"+name],extra+read("pilots"))
    packets,hashes=load(spec)
    grid={d:{} for d in ("5","15")}
    for j,item in packets.items():
        kind=spec[j]["recipe"]
        if kind in ("beam-pilot","beam-check"):
            continue
        for level,drives in item["summary.json"]["rows"].items():
            if kind=="beam-reuse":
                offset=previous[level]
            else:
                if not level.startswith(name):
                    raise ValueError("Mismatched discretization")
                offset=paired.BEAM[level][1]
            for d,models in drives.items():
                if offset in grid[d] or not {"local","wave"}<=models.keys():
                    raise ValueError("Duplicate or incomplete pair")
                if any(abs(m["depth"]-(30.+.3*offset))>1.e-10 for m in models.values()):
                    raise ValueError("Incorrect depth")
                grid[d][offset]=models
    expected={-3,0,3} if name=="prior" else {-3,-1,0,1,3} | ({-2,2} if name=="depth" else set())
    outputs={}
    for d,by_level in grid.items():
        if set(by_level)!=expected:
            raise ValueError("Missing depth")
        fixed={}
        for i,models in by_level.items():
            tests={}
            for p in s.PREPS:
                row={k:m["cases"][p] for k,m in models.items()}
                pred=lambda k:row[k]["score"]["predicted"]
                tests[p]=dict(local=row["local"],wave=row["wave"],gap=pred("local")-pred("wave"),
                           origin=pred("zero")-pred("local") if "zero" in row else None)
            h=models["wave"]["history"]
            fixed[str(i)]=dict(tests=tests,history=h,final_loss=h["loss_local"][-1],
                            tv=h["z_tv_local"][-1],depth=models["wave"]["depth"])
        outputs[d]=dict(fixed=fixed,mixed=evaluate(d,by_level))
    return dict(name=name,inputs=hashes,drives=outputs)


def joined():
    extras=[r for r in read("joins") if r["recipe"]=="beam-compare"]
    spec=plans(ROOT,[],extras)
    packets,hashes=load(spec)
    groups={}
    for j,item in packets.items():
        data=item["comparison.json"]
        label=data["name"]
        if (set(data["inputs"])!=set(spec[j]["after"]) or spec[j]["parameters"]["series"]!=label
            or label in groups):
            raise ValueError("Bad comparison")
        groups[label]=data["drives"]
    if set(groups)!=set(OLD):
        raise ValueError("Resolution missing")
    speed=ROOT.parent/"speed-evidence.json"
    rec=json.loads(speed.read_bytes())
    if rec["run"]["id"]!="fb183c36b5c441a791ab55fe41754aad":
        raise ValueError("Wrong baseline")
    old=rec["files"]["comparison.json"]["data"]["full"]
    out={}
    for kind,keys in (("fixed",["-3","-1","0","1","3"]),("mixed",["nominal","half","pair","thin_tails","broad","five"])):
        for key in keys:
            for prep in s.PREPS:
                rows={}
                for name,drives in groups.items():
                    points={}
                    for d,sets in drives.items():
                        point=sets[kind][key]["tests"][prep]
                        tag="score" if kind=="fixed" else "fit"
                        points[d]=dict(gap=point["gap"],origin=point.get("origin"),
                            **{law:dict(fit=point[law][tag],width_ok=point[law]["width_ok"])
                               for law in ("local","wave")})
                    rows[name]=dict(points=points,passes={law:all(p[law]["fit"]["within_two"]
                          for p in points.values()) for law in ("local","wave")})
                shifts={}
                for d in ("5","15"):
                    def difference(law,name):
                        return rows[name]["points"][d][law]["fit"]["predicted"]-rows["depth"]["points"][d][law]["fit"]["predicted"]
                    shifts[d]={law:[difference(law,name) for name in ("clock","space")] for law in ("local","wave")}
                out["/".join((kind,key,prep))]=dict(resolutions=rows,shifts_time_space=shifts)
    return dict(inputs=hashes,prior_speed=sha(speed),prior_misses={k:v["missed"] for k,v in old.items()},
                comparisons=out)


if __name__=="__main__":
    evidence("comparison",joined() if sys.argv[1]=="all" else group(sys.argv[1]))
    verdict("diagnostic")
