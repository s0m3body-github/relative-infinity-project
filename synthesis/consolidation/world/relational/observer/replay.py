"""Portable checks and scheduled verification for the physical observer."""
import json
from math import isclose
from pathlib import Path
import sys
from rip_queue.data import sha
from ..reflector.batch import run, tests
from . import passive, loaded, shift, decision, wave, access, prediction, proper

HERE = Path(__file__).parent
STUDIES = dict(passive=passive,loaded=loaded,shift=shift,decision=decision,
               wave=wave,access=access,prediction=prediction)
EXAMPLES = {
    "passive": [
        "d192",
        "d384",
        "estimator",
        "split"
    ],
    "loaded": [
        "256-both-one",
        "64-spring-missing",
        "256-spring-192"
    ],
    "shift": [
        "256-m10-earlier",
        "proper-256-earlier"
    ],
    "decision": [
        "matched-0",
        "matched-4",
        "extra",
        "phase"
    ],
    "wave": [
        "main-plus",
        "main-minus",
        "disabled-plus",
        "spin-minus"
    ],
    "access": [
        "4-256",
        "alias-256",
        "disconnect-256",
        "reset-128"
    ],
    "prediction": [
        "2-3",
        "7-3",
        "4-2",
        "0-0"
    ]
}
PARTS = ("tests","audit","proper-plus","proper-minus",
         *(k+"_"+p for k,v in EXAMPLES.items() for p in v))
FILES = [HERE/f"observer-{k}.json" for k in STUDIES]
FILES += [HERE/name for name in ("register-regression.json","access-regression.json",
                                  "initial-passive.json","initial-loaded.json","proper.py")]
FILES += [Path(f"rip_queue/studies/observer-{k}.json") for k in STUDIES]


def read(name):
    return json.loads((HERE/(name+".json")).read_bytes())


def same(a,b,path):
    if isinstance(a,dict) and isinstance(b,dict) and a.keys()==b.keys():
        for key in a:
            same(a[key],b[key],path+"/"+key)
    elif isinstance(a,(list,tuple)) and isinstance(b,list) and len(a)==len(b):
        for i,(x,y) in enumerate(zip(a,b,strict=True)):
            same(x,y,path+"/"+str(i))
    elif isinstance(a,float) and isinstance(b,float):
        if not isclose(a,b,rel_tol=1.e-8,abs_tol=1.e-10):
            raise ValueError(f"{path} differs, {a} versus {b}")
    elif a!=b:
        raise ValueError("record differs at "+path)


def audit():
    sources,changed,counts = {},{},{}
    for name in (*STUDIES,"register-regression","access-regression"):
        record = read("observer-"+name if name in STUDIES else name)
        for key,expected in record["sources"].items():
            path = Path(key.removeprefix("/project/"))
            actual = sha(path)
            if actual!=expected:
                if name!="wave" or path.name!="test_wave.py":
                    raise ValueError(f"unversioned change in {path}")
                changed[str(path)] = [expected,actual]
            else:
                sources[str(path)] = actual
        if name not in STUDIES:
            number = 1012 if name=="access-regression" else 1007
            if (record["flags"] or len(record["cases"])!=261 or record["tests"]["tests"]!=number
                    or any(scores["changed"] for scores in record["scores"].values())):
                raise ValueError("regression "+name)
            continue
        parts = json.loads(Path(f"rip_queue/studies/observer-{name}.json").read_bytes())["stages"][0]["grid"]["part"]
        if set(parts)!=record["results"].keys() or len(parts)!=len(record["inputs"]):
            raise ValueError("incomplete "+name)
        counts[name] = len(parts)
        checks = STUDIES[name].review(record["results"])
        same(checks,record["audit"],name)
        adverse = {k:v["flags"] for k,v in record["results"].items() if v["flags"]}
        if checks["flags"]:
            adverse["review"] = checks["flags"]
        same(adverse,record["flags"],name+"/flags")
        if sorted(adverse)!=(["tests"] if name=="wave" else []):
            raise ValueError("unexpected failure set "+name)
    if len(changed)!=1 or read("observer-access")["results"]["tests"]!={"tests":8,"flags":[]}:
        raise ValueError("expected the wave test repair and replay")
    if set(read("initial-passive")["flags"])!={"split"}:
        raise ValueError("missing absolute split failure")
    original = read("initial-loaded")
    archived = [z["reading"]["data"]["parameters"]["part"] for z in original]
    if len(original)!=99 or len(set(archived))!=99 or not set(archived)<=read("observer-loaded")["results"].keys():
        raise ValueError("incomplete initial cohort")
    return dict(trials=counts,sources=sources,test_repair=changed,initial_records=len(original),flags=[])


def evaluate(part):
    if part=="audit":
        return audit()
    if part=="tests":
        return tests("simulator.test_physical_memory","simulator.test_observation",
                     "simulator.test_reflector","simulator.test_relational","simulator.test_hoi",
                     *(__package__+".test_"+k for k in ("passive","wave","prediction")))
    if part in ("proper-plus","proper-minus"):
        label = part.split("-")[1]
        return proper.check(1 if label=="plus" else -1,read("observer-wave")["results"]["main-"+label]["fine"])
    name,key = part.split("_",1)
    actual = STUDIES[name].evaluate(key)
    expected = read("observer-"+name)["results"][key]
    same(json.loads(json.dumps(actual,allow_nan=False)),expected,part)
    return dict(matches=True,flags=actual["flags"])


def review(rows):
    return dict(replayed=[p for p in PARTS if rows[p].get("matches")],
                audit=rows["audit"]["trials"],flags=[])


if __name__=="__main__":
    if sys.argv[1:2]==["--queue"]:
        del sys.argv[1]
        run("observer-replay",PARTS,FILES,evaluate,review)
    else:
        for part in sys.argv[1:] or ("tests","audit","proper-plus","proper-minus"):
            if part not in PARTS:
                raise SystemExit("unknown case "+part)
            evidence = evaluate(part)
            print(part,json.dumps(evidence,indent=2))
            if evidence["flags"]:
                raise SystemExit("inspect failures")
