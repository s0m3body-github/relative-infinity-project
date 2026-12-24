"""Reproduce the published register from a frozen supplement to the private simulator."""
from collections import Counter
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
OVERLAY = HERE.parent/"editions/2026-12-14-register-overlay.tar.gz"
RELEASE = HERE.parent/"editions/2026-12-20.1-final.tar.gz"
INPUTS = {"gravity/orbits/lunar_echo/attitude/data/rotation.csv",
          "gravity/orbits/lunar_echo/attitude/rotation.py",
          "quantum/electron_current/collision_light/response/prompt_light/adjudication.py",
          "simulator/evidence.py","simulator/parity.py","simulator/test_absolute_scale.py",
          "simulator/test_combined_rotation.py","synthesis/counterexamples/priority.csv"}


def assemble(path):
    path.mkdir(parents=True,exist_ok=True)
    with tarfile.open(OVERLAY) as ar:
        if set(ar.getnames())!=INPUTS or len(ar.getnames())!=len(INPUTS) or any(
                not m.isfile() for m in ar.getmembers()):
            raise ValueError("unexpected supplement")
        ar.extractall(path,filter="data")
    def link(src,dst):
        for item in src.iterdir():
            out = dst/item.name
            if item.name.startswith(".") or item.name=="__pycache__" or out.is_symlink():
                continue
            if out.is_dir():
                link(item,out)
            elif not out.exists():
                out.symlink_to(item)
    link(BASE,path)


def digest(record):
    return hashlib.sha256(json.dumps(record,allow_nan=False,sort_keys=True,
                                     separators=(",",":")).encode()).hexdigest()


def replay(preparation):
    from simulator import evidence,parity
    reports = evidence.evaluate(preparation)
    raw = json.loads(json.dumps(reports,allow_nan=False))
    result = parity.assess(reports,preparation)
    with tarfile.open(RELEASE) as ar:
        table = ar.extractfile("simulator/measurement-results.csv").read().decode()
    public = {r["case"]:(r["hajduch_verdict"],r["reference_verdict"],int(r["records"]))
              for r in csv.DictReader(io.StringIO(table)) if r["preparation"]==preparation}
    values = {r["case"]:(r["status"],r["standard"]["status"],len(r["comparison"]["points"])) for r in raw}
    archived = json.loads((HERE/(preparation+".json")).read_text())
    def important(rows):
        return {(r["case"],r["scope"],r["setting"]):(r["status"],r.get("replay"))
                for r in rows if r["scope"]=="case" or r["status"]!="pass"}
    prior,observed = important(archived["targets"]),important(result["targets"])
    new = next(r for r in raw if r["case"]=="lunar-combined-rotation")
    return dict(preparation=preparation,cases=len(raw),published=len(public),
                scores=dict(Counter(a+"/"+b for a,b,_ in values.values())),
                differences=[key for key in sorted(public.keys()|values.keys())
                             if public.get(key)!=values.get(key)],
                target_changes=[key for key in sorted(prior.keys()|observed.keys())
                                if prior.get(key)!=observed.get(key)],
                targets={k:result[k] for k in ("open_targets","merged_targets","protocols_to_review",
                                                "reference_passing_cases")},
                merged=[r for r in result["targets"] if r["status"]=="merged"],
                lunar={k:new[k] for k in ("metrics","fine","refinement","calibration")},
                reports={r["case"]:digest(r) for r in raw},
                probes={r["case"]:r for r in raw if r["case"] in (
                    "stanford-ring-bragg-narrow","three-cloud-gravity-phase","tungsten-source-phase")})


def compare_fields(left,right):
    """Keep the original hash gate strict and locate the first changing fields."""
    numbers,other = [],[]
    def scan(a,b,path):
        if type(a)!=type(b):
            other.append(path)
        elif isinstance(a,dict):
            if a.keys()!=b.keys():
                other.append(path)
            for key in sorted(a.keys()&b.keys()):
                scan(a[key],b[key],path+"/"+key)
        elif isinstance(a,list):
            if len(a)!=len(b):
                other.append(path)
            for i,(x,y) in enumerate(zip(a,b)):
                scan(x,y,path+"/"+str(i))
        elif isinstance(a,(float,int)) and not isinstance(a,bool):
            if repr(a)!=repr(b):
                numbers.append(dict(field=path,original=a,replay=b,delta=b-a))
        elif a!=b:
            other.append(path)
    scan(left,right,"")
    ordered = sorted(numbers,key=lambda v:-abs(v["delta"]))
    return dict(numeric_count=len(numbers),non_numeric_or_structure=other,
                largest_changes=ordered[:4],
                scored_fields=[v for v in ordered if v["field"].startswith("/comparison/")])


def main(preparation):
    from rip_queue.science import work
    from rip_queue.parallel_reductions import parents
    packets,hashes = parents("measurement-replay")
    (params,files), = packets
    if params!={"preparation":preparation,"case":"all"}:
        raise ValueError("wrong parent")
    # Absolute links are legal in scratch only. Remove them before returning
    # the worker's archive, including when a simulator step raises.
    scratch = work()/"scratch"
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=scratch,prefix="register-") as root:
        run_assembled(preparation,Path(root),files["measurements.json"],hashes)


def run_assembled(preparation,root,old,hashes):
    from rip_queue.data import sha
    from rip_queue.science import evidence,verdict
    previous = {r["case"]:r["report_sha256"] for r in old["readings"]}
    assemble(root)
    def run(*args):
        p = subprocess.run([sys.executable,"-B","-S","-m",*args],cwd=root,
                           env=dict(os.environ,PYTHONPATH=""),capture_output=True,text=True)
        if p.returncode:
            raise ArithmeticError(p.stdout[-500:]+p.stderr[-2500:])
        return p
    if preparation=="ideal":
        tests = run("unittest","simulator.test_combined_rotation","simulator.test_absolute_scale",
                    "simulator.test_brain_transfers").stderr
    else:
        tests = "same code checks on ideal preparation"
    row = json.loads(run("repo.publication.diligence.reconcile","internal",preparation).stdout)
    actual = row.pop("reports")
    probes = row.pop("probes")
    if preparation=="stage-survival":
        original = json.loads((HERE/"stage-extract.json").read_text())
        if original.keys()!=probes.keys() or any(
                digest(r)!=previous[k] or digest(probes[k])!=actual[k] for k,r in original.items()):
            raise ValueError("unverified archived stage records")
        row["probe_differences"] = {k:compare_fields(r,probes[k]) for k,r in original.items()}
        row["probe_hashes"] = {k:dict(previous=previous[k],actual=actual[k]) for k in probes}
    row.update(parent_inputs=hashes,simulation_inputs={k:sha(root/k) for k in sorted(INPUTS)},
               tests=tests,edition_sha=sha(RELEASE),overlay_sha=sha(OVERLAY),
               missing=sorted(previous.keys()-actual.keys()),added=sorted(actual.keys()-previous.keys()),
               changed_common=sorted(k for k in previous.keys()&actual.keys() if previous[k]!=actual[k]),
               previous_cases=old["cases"],previous_scores=old["scores"])
    evidence("register",row)
    verified = (row["cases"]==row["published"]==261 and len(previous)==260 and
                row["added"]==["lunar-combined-rotation"] and not any(
                   row[k] for k in ("missing","changed_common","differences","target_changes")) and
                not row["targets"]["protocols_to_review"])
    verdict("pass" if verified else "gap")


if __name__=="__main__":
    if sys.argv[1]=="internal":
        print(json.dumps(replay(sys.argv[2]),allow_nan=False))
    else:
        main(sys.argv[1])
