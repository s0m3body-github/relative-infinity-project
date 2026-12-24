"""Write the selected pulse pairs before propagation and score their returns."""
from pathlib import Path
import sys
import json
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents

base = Path("repo/publication/drafts/hidden-phase-review").resolve()
sys.path.insert(0,str(base))
import offset_field as test

names = ("compact_field.py","offset_field.py","offset-field.md","chromatic.py","data/outgoing.json")
sources = {name:sha(base/name) for name in names}
sources.update(driver=sha(Path(__file__)))
freeze = "recurring-launch-freeze"
recipe = "recurring-launch-run"


def preflight():
    manifest = json.loads(Path("rip_queue/studies/recurring-launch.json").read_text())
    test.check(manifest["stages"][1]["grid"]["trial"]==test.TRIALS,"field schedule")
    controls = test.control()
    phases,chosen = test.select()
    table = test.frozen(phases,chosen)
    # Exercise all comparisons before starting long jobs. Use simulated
    # readings equal to the full prediction here only, never for a score.
    pred = test.predictions(phases)["full"]
    synthetic = {}
    for trial in test.TRIALS:
        i,k = map(int,trial.split("-"))
        synthetic[trial] = dict(j=phases[i],level=k,
             records=dict(thirring=pred[i],linear=pred[i]*0),
             quality=[dict(charge=0.,edge=0.,symmetry=0.)]*10)
    report = test.compare(phases,chosen,synthetic)
    test.check(report["thirring"]["full"]["mismatches"]==0 and
               report["thirring"]["full"]["max_error"]==0,"identity control")
    json.dumps(report,allow_nan=False)
    evidence("forecast",dict(sources=sources,short=controls,table=table))
    verdict("pass")


def read(join):
    packets,ids = parents((freeze,recipe) if join else freeze)
    packet = next(f["forecast.json"] for p,f in packets if not p)
    test.check(packet["sources"]==sources,"frozen source")
    table = packet["table"]
    rows = {}
    for params,files in packets:
        if not params:
            continue
        r = files["reading.json"]
        test.check(r["sources"]==sources and params==r["parameters"],"trial source")
        rows[params["trial"]] = r["result"]
    return table,rows,ids


if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="freeze":
        preflight()
    elif len(sys.argv)>1:
        trial = sys.argv[1]
        test.check(trial in test.TRIALS,"trial")
        table,_,ids = read(False)
        i,k = map(int,trial.split("-"))
        result = test.propagate(table["phases"][i],k)
        evidence("reading",dict(parameters=dict(trial=trial),sources=sources,inputs=ids,result=result))
        verdict("diagnostic")
    else:
        table,rows,ids = read(True)
        phases,chosen = table["phases"],table["selected"]
        test.check(test.frozen(phases,chosen)["full"]["incompatible"]==table["full"]["incompatible"],
                   "frozen decisions")
        result = test.compare(phases,chosen,rows)
        for key in ("linear","thirring"):
            evidence(key,dict(labels=result[key].pop("labels")))
        evidence("summary",dict(sources=sources,inputs=ids,**result))
        verdict("gap" if result["flags"] else "diagnostic")
