"""Post hoc order and frequency controls. Never fit the two-way forecast."""
import json
from math import log2, isfinite
import numpy as np
from rip_queue.science import dataset
from .batch import ROOT,submit,tests
from .acquire import PATH,digest
from .band import power,residual
from .sleep_study import PARTS,FILES,load_trials,overlap
from .sleep import DE,NE,slope,contrast
from ..reproduce import equal


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.pulses.test_band")
    db = dataset("agency-n2")
    row = load_trials(k,db)
    err = 0.
    for case in row["cases"]:
        v = case["values"]
        key = k+"-"+str(v["order"]).zfill(2)
        data = (db/PATH/(key+".bin")).read_bytes()
        if digest(data)!=FILES[key]["pack"] or FILES[key]["edf"]!=case["source"]:
            raise ValueError("recording mismatch")
        header,raw = data.split(b"\n",1)
        scales = [float(slope(s)) for s in json.loads(header)["scales"]]
        samples = np.frombuffer(raw,dtype="<i2").reshape(4,2,10000)
        for index,prefix in enumerate(("early_","")):
            if prefix+"main" not in v:
                continue
            for i,channel in ((0,"frontal"),(2,"posterior")):
                # Any DC offset drops out on mean subtraction.
                a,b = power(samples[i,index]*scales[i]-samples[i+1,index]*scales[i+1])
                if min(a,b)<=0 or not isfinite(a+b):
                    raise ValueError("unscorable band")
                v[prefix+channel] = -log2(a)
                err = max(err,abs(a-b)/a)
    row["relative"] = err
    if err>1e-10:
        row["flags"].append("direct sum")
    return row


def review(rows):
    flags = []
    cohort = {k:rows[k] for k in PARTS}
    _,people,info = overlap(cohort)
    clean = [v for k,v in cohort.items() if k not in people]
    old = json.loads((ROOT/"pulsesleep.json").read_text())["audit"]
    if info!=old["overlap"]:
        flags.append("cohort")
    out = {}
    for prefix in ("","early_"):
        for channel in ("main","frontal","posterior"):
            key = prefix+channel
            plain,adjusted = [],[]
            for person in clean:
                trials = [c for c in person["cases"] if c["label"] in (DE,NE) and key in c["values"]]
                x = [c["values"]["order"] for c in trials]
                y = [c["values"][key] for c in trials]
                label = [c["label"] for c in trials]
                plain.append(list(zip(label,y)))
                adjusted.append(list(zip(label,residual(x,y))))
            out[key] = dict(raw=contrast(plain,{DE},{NE}),detrended=contrast(adjusted,{DE},{NE}))
        if not equal(old["clean"][prefix+"main"]["report"],out[prefix+"main"]["raw"]):
            flags.append("changed comparison")
    return dict(flags=flags,tests=rows["tests"]["tests"],eligible=len(clean),
                direct=max(r["relative"] for r in cohort.values()),contrasts=out)


if __name__=="__main__":
    submit("pulseband",PARTS,["acquire.py","windows.json","sleep.py","sleep_study.py",
            "../screen.py","../audit.py","../reproduce.py","comparison.md","pulsesleep.json",
            "band.py","test_band.py","../../../../rip_queue/datasets/agency-n2.sha256"],
           evaluate,review)
