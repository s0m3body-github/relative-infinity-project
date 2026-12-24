"""Cross the supplied time laws with the same acoustic calibrations."""
from pathlib import Path
import json
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import standards as s

HERE = Path(__file__).parent
ROOT = HERE.parents[4]
NAME = "world-expansion-standards-run"
RECIPE = ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = [RECIPE,*(HERE/f for f in ("standards.py","test_standards.py","survey.py","protocol.md")),
         *(s.d.HERE/f for f in ("distances.py","records.py","protocol.md","sensitivity.py",
                                "cmb_spa/CLASS_MargeStats","cmb_spa/CLASS_mean.txt","cmb_spa/CLASS_Cov_Mat.txt")),
         *s.d.HERE.glob("desi_gaussian_bao_ALL_GCcomb_*.txt")]
SOURCES = {str(f.relative_to(ROOT)):sha(f) for f in FILES}


def trial(key):
    power = int(key[1:])*(1 if key[0]=="p" else -1)/100
    fine = 16384
    values = {}
    for name in s.INPUTS:
        old,refined,final = [s.score(name,power,0.,n) for n in (1024,4096,fine)]
        same = s.score(name,power,-power)
        baseline = s.records.forecast(s.ROWS,s.COV,*s.INPUTS[name])
        diff = max(abs(x-y) for x,y in zip(final["predicted"],refined["predicted"],strict=True))
        values[name] = dict(trial=old,refined=refined,final=final,relabelled=same,diff=diff,
            same_reference=(baseline.predictions==same["predicted"] and
                            abs(same["chi2"]-baseline.metrics["chi_squared"])<1.e-8 and
                            same["pass"]==baseline.passed),
            stable=old["pass"]==refined["pass"]==final["pass"])
    return dict(p=power,values=values,shape=s.fit_normalization(power,0.,fine))


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    runs = {key:jobs[key,]["row"] for key in GRID["part"]}
    suite = unittest.defaultTestLoader.loadTestsFromNames(
        [__package__+".test_standards","simulator.test_acoustic_distances"])
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    flags = [] if tests.wasSuccessful() else ["tests"]
    for key,run in runs.items():
        for name,value in run["values"].items():
            if not value["stable"] or value["diff"]>1.e-5 or not value["same_reference"]:
                flags.append([key,name])
    horizon = {str(i):dict(at_two=s.future(i,2.),at_ten=s.future(i,10.),
                            limit=s.remaining(i) if i<1 else "unbounded") for i in (0.,1.,1.5)}
    table = {k:{**{name:r["trial"]["chi2"] for name,r in row["values"].items()},
                "fitted":row["shape"]["chi2"]} for k,row in runs.items()}
    return dict(tests=tests.testsRun,flags=flags,sources=SOURCES,inputs=inputs,runs=runs,
                table=table,threshold=s.records.THRESHOLD,calibrations=s.INPUTS,horizon=horizon,
                max_difference=max(x["diff"] for r in runs.values() for x in r["values"].values()),
                observations=[dict(row._asdict()) for row in s.ROWS],covariance=s.COV)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=trial(key)))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
