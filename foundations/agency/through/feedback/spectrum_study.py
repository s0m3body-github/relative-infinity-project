"""Report only grouped diagnostics, preserving paired recording weights."""
import json
from collections import Counter
from statistics import median
from math import fsum,isclose
from rip_queue.science import dataset
from .batch import submit,tests,ROOT
from .spectrum import score,average
from ..pulses.acquire import INDEX

FILES = json.loads(INDEX.read_text())
PARTS = sorted({key.split("-")[0] for key in FILES})


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.feedback.test_spectrum")
    return score([(key,v) for key,v in FILES.items() if key.split("-")[0]==k],dataset("agency-n2"))


def review(rows):
    counts = Counter(v["edf"] for v in FILES.values())
    reject = {key.split("-")[0] for key,v in FILES.items() if counts[v["edf"]]>1}
    core = [rows[k] for k in PARTS if k not in reject]
    energies = sorted(fsum(r["tests_by_gap"])/11 for r in core)
    signals = [(r["rates"][0]+r["rates"][10])/2 for r in core]
    source = json.loads((ROOT/"loopturns.json").read_text())["audit"]["primary"]
    by_width = average(t["rates"] for t in core)
    flags = []
    if (len(core)!=37 or not isclose(fsum(energies)/len(core),source["spaced"][1],rel_tol=1e-13)
            or not isclose(fsum(signals)/len(core),source["by_gap"][1][0],rel_tol=1e-13)):
        flags.append("original totals")
    return dict(flags=flags,tests=rows["tests"]["tests"],above40=sum(x>=40 for x in energies),
                above_quarter=sum(x>.25 for x in signals),median=median(signals),
                max_share=energies[-1]/fsum(energies),without_largest=fsum(energies[:-1])/(len(core)-1),
                ms20=by_width[:10],ms40=by_width[10:])


if __name__=="__main__":
    submit("loopspectrum",PARTS,["spectrum.py","test_spectrum.py","turns.py","spectrum.md",
            "loopturns.json","../pulses/acquire.py","../pulses/windows.json","../pulses/sleep.py",
            "../screen.py","../audit.py","../../../../rip_queue/datasets/agency-n2.sha256"],
            evaluate,review)
