"""Recover the Gemini geometry without calling an orbital decay predictor."""
import json
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from ....photometry import fits

HERE=Path(__file__).parent
PREVIOUS=Path(fits.__file__).parent/"orbits.json"
FULL=HERE.parents[1]/"calibrations.jsonl"


def extract():
    data,digests=collect("gemini-fit",fits.GRID,lambda v:v["sources"]==fits.INPUTS)
    archived=json.loads(PREVIOUS.read_bytes())
    if archived["inputs"]!=digests:
        raise ArithmeticError("the 40 original parents are required")
    records=[]
    def keep(name,fold,entry):
        return dict(name=name,fold=fold,
                    **{k:entry[k] for k in ("theta","k2","chi2","data_points","at_bound")})
    for line in FULL.read_text().splitlines():
        obj=json.loads(line)
        s,r=[obj["parameters"][k] for k in ("setting","radius")]
        for shape,fit in obj["shapes"].items():
            name=f"{s}/{r}/{shape}"
            if obj["n"]!=fit["data_points"]:
                raise ArithmeticError("full exposure count")
            rec=keep(name,"all",fit)
            rec.update(speed="free")
            records.append(rec)
            held=set()
            for fold in fits.GRID["fold"]:
                d=data[s,fold,r]["row"]
                if held.intersection(d["held"]) or d["train"]+len(d["held"])!=obj["n"]:
                    raise ArithmeticError("disjoint exposures")
                held.update(d["held"])
                for speed in ("free","low","high"):
                    trial=d["shapes"][shape][speed]
                    if speed=="free":
                        check=archived["groups"][name]["free_by_fold"][fold]
                        if check["k2"]!=trial["k2"] or check["inclination"]!=trial["theta"][2]:
                            raise ArithmeticError("optical history")
                    elif trial["k2"]!=fits.SPEEDS[speed]:
                        raise ArithmeticError("fixed trial speed")
                    diff=np.array(trial["prediction"])-d["y"]
                    loss=float(sum((diff/d["sigma"])**2))
                    if abs(loss-trial["held_square"])>1.e-7:
                        raise ArithmeticError("held photometry")
                    rec=keep(name,fold,trial)
                    rec.update(held=len(d["held"]),loss=loss,speed=speed)
                    records.append(rec)
            if len(held)!=obj["n"]:
                raise ArithmeticError("unscored exposure")
    if len(records)!=260:
        raise ArithmeticError("geometry list")
    return dict(sources={z.name:sha(z) for z in (Path(__file__),PREVIOUS,FULL)},
                inputs=digests,records=records)


if __name__=="__main__":
    evidence("summary",extract())
    verdict("diagnostic")
