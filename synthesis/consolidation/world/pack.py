"""Produce a private source-only preview and verify its extraction in isolation."""
import base64
from hashlib import sha256
import hashlib
from io import BytesIO
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

from repo.publication.diligence.reconcile import RELEASE
from rip_queue.data import sha
from rip_queue.science import evidence, verdict, work
from . import readings as r, replay_world, support

HERE = r.HERE


def encode(obj):
    return (json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2,sort_keys=True)+"\n").encode()


def job(root,*args):
    run = subprocess.run([sys.executable,"-B",*args],cwd=root,text=True,
              env=dict(os.environ,PYTHONPATH="",PYTHONNOUSERSITE="1"),capture_output=True,timeout=240)
    if run.returncode:
        raise ArithmeticError(run.stdout[-500:]+run.stderr[-1300:])
    return run


def public_files():
    remote = r.archive("public")
    keys = remote["blobs"]
    files,missing = {},[]
    with tarfile.open(RELEASE) as tar:
        for path,expected in keys.items():
            try:
                x = tar.extractfile(path).read()
            except KeyError:
                missing.append(path)
                continue
            digest = hashlib.sha1(f"blob {len(x)}\0".encode()+x,usedforsecurity=False).hexdigest()
            if digest!=expected:
                missing.append(path)
            else:
                files[path] = x
    return files,dict(commit=remote["commit"],matches=len(files),changed=missing)


def setup():
    edition = r.archive("edition")
    records = edition["readings"]
    proof = r.archive("support")["results"]
    history = r.archive("circular")
    if (edition["review"]["remaining"] or edition["regressions"] or
        any(not proof[k]["inside"] for k in support.CASES) or
        any(sha(Path(r.world.__file__))!=z for z in (
            r.archive("crossing")["sources"]["world.py"],history["sources"]["world.py"],
            edition["sources"]["simulator/world.py"]))):
        raise ValueError("missing or stale result")
    prepared,checks = {},{}
    for key in ("raised-clock","sgr-a-shadow-size","b1913-crossing-delay","j1757-crossing-delay",
                "j0737-two-orbits","j2222-structured-radiation"):
        row = records[key]
        pts = row["points"]
        checks[key] = dict(unit=row["unit"],expected=pts[0]["reduced"],
                          observations=[[p["setting"],p["observed"],p["standard"]] for p in pts])
        name = key.split("-")[0]
        if name in proof:
            d = proof[name]
            correction = 0.
            if name=="j1757":
                correction = row["details"]["external"]["markers"]["NE2025"]["external_fs"]
            prepared[key] = dict(masses_s=d["masses_s"],period_s=d["period"],eccentricity=d["eccentricity"],
                units=1.e12 if name=="j0737" else 1.e15,external_correction=correction)
    for label in ("inherited","central","broad_only"):
        key = "j0651-"+label
        rec = history["controls"][label]
        prepared[key] = dict(masses_s=[x*r.binaries.eclipses.T_SUN for x in rec["state"][:2]],
                    period_s=history["period"],eccentricity=0,units=1.e12,external_correction=0)
        ref = r.binaries.standard(str(history["period"]/86400),str(rec["state"][0]),str(rec["state"][1]/rec["state"][0]))
        checks[key] = dict(unit="10^-12 s/s",expected=rec["trials"][0]["rate"],
                observations=[["ZTF at zero spin",history["observed"],ref/1000]])
    inputs = dict(preparations=dict(orbits=prepared,lift=dict(height_m="0.33",radius_m="6371000",gravity="9.80")),
                  checks=checks)
    # A test mutation in the expected and observed columns must not change any forecast.
    initial = replay_world.replay(inputs)
    variant = json.loads(encode(inputs))
    variant["checks"]["j0651-central"]["expected"] += .001
    try:
        replay_world.replay(variant)
    except ArithmeticError:
        pass
    else:
        raise ValueError("stale benchmark was accepted")
    variant = json.loads(encode(inputs))
    variant["checks"]["j0651-central"]["observations"][0][1] += .01
    def keyed(rows):
        table = {(v["case"],v["setting"]):v["prediction"] for v in rows}
        if len(table)!=len(rows):
            raise ValueError("duplicate reading")
        return table
    if keyed(initial)!=keyed(replay_world.replay(variant)):
        raise ValueError("observation leakage")
    scores = {k:edition[k] for k in ("edition","preparations","review","statuses","laboratory","readings")}
    scores.update(support=proof,contacts=r.archive("crossing")["results"],optical={
        "counts":{k:history["counts"][k] for k in ("full","fold")},"controls":history["controls"]})
    return inputs,scores


def bundle():
    public,check = public_files()
    inputs,scores = setup()
    files = {"LICENSE":public["LICENSE"],"simulator/__init__.py":public["simulator/__init__.py"],
             "README.md":(HERE/"preview.md").read_bytes(),"MODEL.md":(HERE/"model.md").read_bytes(),
             "simulator/world_inputs.json":encode(inputs),"scores.json":encode(scores),
             "simulator/replay_world.py":(HERE/"replay_world.py").read_bytes()}
    for key in ("world.py","test_world.py"):
        files["simulator/"+key] = (Path(r.world.__file__).parent/key).read_bytes()
    if any(b"/project/" in data or b"/Documents/" in data for data in files.values()):
        raise ValueError("private path in export")
    files["MANIFEST.sha256"] = "".join(f"{sha256(v).hexdigest()}  {k}\n" for k,v in sorted(files.items())).encode()
    z = BytesIO()
    with ZipFile(z,"w") as archive:
        for k,v in sorted(files.items()):
            info = ZipInfo(k,(2026,12,22,0,0,0))
            info.external_attr = 0o100644 << 16
            archive.writestr(info,v,compress_type=ZIP_DEFLATED)
    with tempfile.TemporaryDirectory(dir=work()) as folder:
        root = Path(folder)
        with ZipFile(BytesIO(z.getvalue())) as archive:
            archive.extractall(root)
        for k,v in files.items():
            if (root/k).read_bytes()!=v:
                raise ValueError(k)
        tests = job(root,"-S","-m","unittest","simulator.test_world")
        output = job(root,"-S","-m","simulator.replay_world","--json")
        table = job(root,"-S","-m","simulator.replay_world")
        if len(json.loads(output.stdout))!=10:
            raise ValueError("missing predictions")
    return dict(sha256=sha256(z.getvalue()).hexdigest(),size=len(z.getvalue()),files=sorted(files),
                tests=tests.stderr.strip(),table=table.stdout,public=check,
                zip_base64=base64.b64encode(z.getvalue()).decode())


def prior():
    files,check = public_files()
    # Test the archived public base and check its actual overlap with public main.
    with tempfile.TemporaryDirectory(dir=work()) as folder:
        root = Path(folder)
        with tarfile.open(RELEASE) as tar:
            tar.extractall(root,filter="data")
        report = job(root,"repo/publication/evidence/check.py","register","followups")
        # Canary install in the public package, preserving its __init__ and tests.
        for f in ("world.py","test_world.py"):
            (root/"simulator"/f).write_bytes((Path(r.world.__file__).parent/f).read_bytes())
        suite = job(root,"-m","unittest","discover","-s","simulator","-t",".")
    return dict(**check,base_sha256=sha(RELEASE),register=report.stdout[-800:],tests=suite.stderr[-500:])


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        run = {"preview":bundle,"base":prior}[part]
        evidence("reading",dict(parameters=dict(part=part),sources=sha(Path(__file__)),row=run()))
    else:
        results,ids = r.collect("world-preview-run",dict(part=["preview","base"]),
                                lambda z:z["sources"]==sha(Path(__file__)))
        draft = results["preview",]["row"]
        del draft["zip_base64"]
        evidence("summary",dict(inputs=ids,draft=draft,base=results["base",]["row"]))
    verdict("diagnostic")
