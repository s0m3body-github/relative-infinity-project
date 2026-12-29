"""One arm per subject. Report categories enter only after forecasting."""
from collections import Counter
import json
from struct import unpack
from rip_queue.science import dataset
from .batch import ROOT,submit,tests
from .acquire import PATH,INDEX,LEADS,digest
from .sleep import DE,NE,WHITE,UNKNOWN,score,contrast
from ..screen import common,evaluate_pair

FILES = json.loads(INDEX.read_text())
PARTS = sorted({key.split("-")[0] for key in FILES})


def load_trials(person,root):
    cases = []
    error = 0.
    for key,item in FILES.items():
        who,run = key.split("-")
        if who!=person:
            continue
        data = (root/PATH/(key+".bin")).read_bytes()
        if digest(data)!=item["pack"]:
            raise ValueError("archive slice changed")
        header,raw = data.split(b"\n",1)
        h = json.loads(header)
        if tuple(h["labels"])!=LEADS or h["event"]!=item["event"] or h["edf"]!=item["edf"]:
            raise ValueError("recording identity")
        if h["epoch"]!="N2":
            raise ValueError("sleep stage")
        counts = unpack("<80000h",raw)
        scores = {"order":int(run)}
        for w,prefix in enumerate(("early_","")):
            chans = [counts[i:i+10000] for i in range(w*10000,80000,20000)]
            z,delta = score(chans,h["scales"])
            error = max(error,delta)
            if z:
                scores.update({prefix+k:v for k,v in z.items()})
        cases.append(dict(label=h["category"],values=scores,source=item["edf"]))
    return dict(flags=["sign check"] if error>1e-12 else [],cases=cases,discrepancy=error)


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.pulses.test_sleep",
                     "foundations.agency.through.test_screen")
    return load_trials(k,dataset("agency-n2"))


def review(rows):
    flags = []
    cases = [v for k in PARTS for v in rows[k]["cases"]]
    labels = Counter(c["label"] for c in cases)
    if len(cases)!=287 or len(PARTS)!=39 or len({c["source"] for c in cases})!=len(cases):
        flags.append("coverage")
    if set(labels)-{DE,WHITE,NE,UNKNOWN}:
        flags.append("unrecognized category")
    comparisons = {}
    for value in ("main","coarse","reverse","entropy","order","early_main","early_coarse","early_entropy"):
        data = [[(c["label"],c["values"][value]) for c in rows[k]["cases"]
                 if value in c["values"] and (value!="order" or "main" in c["values"])] for k in PARTS]
        comparisons[value] = dict(report=contrast(data,{DE},{NE}),
                                  any_experience=contrast(data,{DE,WHITE},{NE}),
                                  no_recall=contrast(data,{WHITE},{NE}),
                                  recall=contrast(data,{DE},{WHITE}))
    return dict(flags=flags,tests=rows["tests"]["tests"],labels=labels,people=len(PARTS),
                invalid={k:sum(k not in c["values"] for c in cases) for k in ("main","early_main")},
                max_difference=max(rows[k]["discrepancy"] for k in PARTS),
                common=evaluate_pair(*common()),comparisons=comparisons)


if __name__=="__main__":
    submit("pulsesleep",PARTS,["acquire.py","windows.json","sleep.py","test_sleep.py",
           "../screen.py","../audit.py","../test_screen.py",
           "../../../../rip_queue/datasets/agency-n2.sha256"],evaluate,review)
