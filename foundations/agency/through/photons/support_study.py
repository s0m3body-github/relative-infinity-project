"""Cross-validate finite-support decisions and the response to calibration scale."""
import json
from hashlib import sha256
from pathlib import Path
from rip_queue.science import dataset
from .batch import submit,tests,ROOT
from . import units_study
from .choice import spectral
from .support import human,retinal,score

PARTS = [str(n) for n in range(41)]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.photons.test_endpoint",
                     "foundations.agency.through.photons.test_support")
    for path in ("lightunits.json","lightvision.json","lightendpoint.json"):
        for name,digest in json.loads((ROOT/path).read_text())["sources"].items():
            if sha256(Path(name).read_bytes()).hexdigest()!=digest:
                raise ValueError(name)
    trials = human(dataset("agency-flashes"))
    scan = 2.**((int(k)-20)/20)
    bars = [1.,.5,2.,1./spectral(),scan]
    human_results = {name:[score(pts,s) for s in bars] for name,pts in trials.items()}
    items = [obj for part in units_study.PARTS for obj in units_study.evaluate(part)["items"]]
    cells = retinal(items)
    flags = [name for name,group in {**cells,**human_results}.items()
             if any(z["disagree"] for z in group)]
    fixed = dict(retinal=cells,human={k:v[:4] for k,v in human_results.items()})
    return dict(flags=flags,fixed=fixed,scale=scan,grid={k:v[4] for k,v in human_results.items()})


def review(rows):
    fixed = sorted({json.dumps(rows[k]["fixed"],sort_keys=True) for k in PARTS})
    scan = [dict(scale=rows[k]["scale"],cases=rows[k]["grid"]) for k in PARTS]
    return dict(flags=[] if len(fixed)==1 else ["inconsistent"],tests=rows["tests"]["tests"],
                replicas=len(PARTS),variants=[json.loads(s) for s in fixed],scan=scan)


if __name__=="__main__":
    submit("lightsupport",PARTS,["lightunits.json","lightvision.json","lightendpoint.json",
           "support.py","test_support.py","test_endpoint.py","single.py","units_study.py",
           "endpoint.py","overlap.py","gate.py","choice.py"],evaluate,review)
