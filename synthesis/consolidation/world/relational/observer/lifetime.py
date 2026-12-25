"""Cross-check issued and corrected studies. Never change a historical verdict."""
import json
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from . import (reuse,weather,reuse_world,reliability,relay,resupply,relay_bound,
               reader_replay,finite_reader,isolation_audit)
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
STUDIES = {m.__name__.split(".")[-1].replace("_","-"):m for m in
           (reuse,weather,reuse_world,reliability,relay,resupply,relay_bound,finite_reader)}
FILES = ([HERE/("observer-"+p+".json") for p in STUDIES]
         +[Path("rip_queue/studies")/("observer-"+p+".json") for p in (*STUDIES,"reader-replay")]
         +[HERE/p for p in ("reader_replay.py","reader_replay_issued.py","test_reader_account.py",
                         "reuse-first-run.json","reuse-inventory.json","reuse-replay-packets.json",
                         "observer-isolation-audit.json","isolation_audit.py")])
PARTS = ["tests","reports","receipts","earlier","histories","proof","supply"]+[
    f"check-{i}" for i in range(18)]


def read(key):
    return json.loads((HERE/("observer-"+key+".json")).read_bytes())


def reports():
    status = {}
    sources = {}
    for k,m in STUDIES.items():
        doc = read(k)
        for f,d in doc["sources"].items():
            if sha(f)!=d:
                raise ValueError(f)
            sources[f] = d
        parts = json.loads(Path(f"rip_queue/studies/observer-{k}.json").read_bytes())["stages"][0]["grid"]["part"]
        if set(parts)!=set(m.PARTS) or len(parts)!=len(doc["inputs"]) or set(parts)!=doc["results"].keys():
            raise ValueError("coverage "+k)
        if json.loads(json.dumps(m.review(doc["results"]),allow_nan=False))!=doc["audit"]:
            raise ValueError("reduction "+k)
        status[k] = [p for p,r in doc["results"].items() if r["flags"]]
    failed = json.loads((HERE/"reuse-first-run.json").read_bytes())
    if failed["counts"]!={"completed":1,"failed":155}:
        raise ValueError("timeline failure")
    expected = {"reuse-world":resupply.RETRY,"resupply":["loop-0","loop-1","loop-9","loop-18",
            "equal-0","equal-1","neutral-1"],"relay-bound":[f"label-{n}" for n in (1,2,3,15,16,17)]}
    return dict(sources=sources,retained=status,
                flags=[k for k in status if set(expected.get(k,[]))!=set(status[k])])


def summary(rows):
    runs = [r for p,r in rows.items() if p!="tests"]
    last = [r["levels"][-1] for r in runs]
    return dict(histories=len(runs),peak=np.max([z["errors"] for z in last],axis=0).tolist(),
                ode=max(z["ode"] for z in last),change=max(z["change"] for z in last),
                speed=min(z["blank"][0] for z in last),
                coarse=sum(bool(z["flags"]) for r in runs for z in r["levels"][:-1]),
                cap=max(z["size"] for z in last))


def histories():
    old = read("reuse-world")["results"]
    replay = read("resupply")["results"]
    flags = []
    for p in resupply.RETRY:
        if not old[p]["flags"] or replay[p]["flags"]:
            flags.append(p)
        if replay[p]["initial"]!=old[p]["initial"]:
            flags.append("launch "+p)
    updated = {p:replay[p] if p in resupply.RETRY else z for p,z in old.items()}
    for part in ("read-9","dark-9","recover-9","flip-9","perfect-9"):
        first,second = updated[part]["ode"]["reads"][:2]
        if first["action"]>1.e-10 or abs(second["action"]-(0 if part=="perfect-9" else 2))>1.e-5:
            flags.append(part)
    for n in range(6):
        label = f"right-{n}" if n else "perfect-1"
        for solver in ("ode","split"):
            if any((z["target"]>.16)!=(n>=3) for z in updated[label][solver]["reads"]):
                flags.append("weather "+label)
    report = reuse_world.review(updated)
    return dict(**summary(updated),moves=report["pairs"],errors=report["flags"],
                replaced=sorted(resupply.RETRY),flags=flags+report["flags"])


def supply():
    original = read("resupply")["results"]
    raw = reader_replay.load_packets()
    results = reader_replay.review(raw)
    delta = {}
    flags = list(results["flags"])
    for p in ("equal-1","equal-0","neutral-1"):
        old,z = original[p],raw[p]
        delta[p] = [a-b for a,b in zip(old["initial"],z["initial"])]
        if z["flags"] or max(abs(a-b) for a,b in zip(old["ode"]["final_xp"][2],
                                                       z["ode"]["final_xp"][2]))>1.e-8:
            flags.append(p)
    match = {}
    supply_errors = []
    for s in ("split","ode"):
        a,b = (raw[name][s] for name in ("equal-0","equal-1"))
        match[s] = [abs(a["d"]-b["d"]),max(abs(u["action"]-v["action"])
                        for u,v in zip(a["reads"],b["reads"])),
                    float(np.max(abs(np.array(a["primary"])-b["primary"])))]
        if max(match[s][:2])>=1.e-5 or match[s][2]<=1.e-4:
            flags.append("equal "+s)
        for n in (0,1,9,18):
            r = raw[f"loop-{n}"][s]
            channels = r["reads"]
            a = sum(sum(x*x for x in z["source"])+z["action"] for z in channels)
            a += sum(x*x for x in channels[-1]["held"])
            diff = abs(a-2)
            supply_errors.append(diff)
            if diff>1.e-7:
                flags.append("closed train "+s+str(n))
    if results["balance"]>=1.e-7 or results["ideal"]<=1.e-7:
        flags.append("changed adverse case")
    return dict(**summary(raw),corrections=delta,collision=match,account=results,
                remainder=max(supply_errors),flags=flags)


def check(n):
    z = read("reliability")["results"][f"bound-{n}"]
    if reliability.prove(n)!=z:
        raise ValueError("wider phase range")
    matrix = read("reuse")["results"][f"read-{n}"]["U"]
    predicted = read("relay")["results"][f"input-{n}"]
    flags = []
    if n:
        # Cauchy contraction on subsequent cycles extends the stronger first-read upper bound.
        high = z["upper"]/z["scale"]
        if 24*z["upper"]>=z["scale"]:
            flags.append("possible launch")
        bounds = [high]*16
    else:
        rr = read("relay-bound")["results"]["label-0"]["levels"][-1]
        repeated = relay_bound.enclose(0,rr["cells"])
        repeated["unresolved"] = [j for j,(a,b) in enumerate(repeated["actions"],1)
                                  if 24*a<=rr["scale"]<=24*b]
        if repeated!=rr:
            flags.append("ordered rotation replay")
        bounds = [b/rr["scale"] for a,b in rr["actions"]]
        for j,(a,b) in enumerate(rr["actions"]):
            if (j<12 and 24*a<=rr["scale"]) or (j>=12 and 24*b>=rr["scale"]):
                flags.append("unresolved")
    if any(v>hi for v,hi in zip(predicted["actions"],bounds)):
        flags.append("computed action")
    if abs(matrix[1][0])>1+1.e-10:
        flags.append("contractivity")
    return dict(upper=bounds,method="first action and contraction" if n else "sorted rotations",
                flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(*(__package__+".test_"+k.replace("-","_") for k in (*STUDIES,
                     "reader-replay","reader-account")))
    if part=="reports":
        return reports()
    if part=="receipts":
        return reader_replay.review(reader_replay.load_packets())
    if part=="earlier":
        before = read("isolation-audit")["results"]
        replay = {p:isolation_audit.evaluate(p) for p in ("files","budgets","intervals","tests")}
        return dict(previous=replay["files"]["previous"],tests=replay["tests"]["tests"],
                    flags=[p for p in replay if replay[p]!=before[p]])
    if part=="histories":
        return histories()
    if part=="proof":
        a,b = read("reliability"), read("finite-reader")
        assert a["audit"]["tight"]["tolerance_lower"]>607400000000000
        assert a["results"]["induction"]["exact"]["tolerance_lower"]>7759950000000000
        assert finite_reader.proof()==b["results"]["proof"]
        return dict(cases=b["audit"]["prefixes"],flags=b["results"]["proof"]["flags"])
    if part=="supply":
        return supply()
    return check(int(part.split("-")[1]))


def review(rows):
    return dict(other_upper=max(rows[f"check-{i}"]["upper"][0] for i in range(1,18)),
                earlier=rows["earlier"]["tests"],tests=rows["tests"]["tests"],
                flags=[p for p in PARTS if rows[p]["flags"]])


if __name__=="__main__":
    run("observer-lifetime",PARTS,FILES,evaluate,review)
