"""Audit the curated 23 December public tree in a clean scheduler directory."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
from zipfile import ZipFile

from rip_queue.data import sha
from rip_queue.science import evidence, verdict, work

ED = Path(__file__).parent / "editions"
BASE = ED / "2026-12-22.tar.gz"
TAG = "v2026.12.23-preview.1"
EDITION = TAG[1:].replace(".", "-", 2)
BUNDLE = ED / (EDITION + ".tar.gz")
TREE = ED / (EDITION + ".tree")
REVISION = "5ffb83d3e358aff26a586aa0ffd85a336ed05348"
TOPIC = Path("synthesis/consolidation/world")
ZIP = TOPIC / "Hajduch-world-replay-preview.zip"
CHECKS = ("tests", "archive", "register", "audit", "links", "clocks")
PIN = dict(revision=REVISION, base=sha(BASE), delta=sha(BUNDLE), manifest=sha(TREE),
           script=sha(Path(__file__)), zip="49bae1f1ab207d6772abcf21be2ba62cf8a453be1199744d314b5c204ff331d1")


def unpack(root):
    for path,commit in ((BASE,"b59e5d8ca8900200d05a821ef9b81de42c84b2f1"),(BUNDLE,REVISION)):
        with tarfile.open(path) as ar:
            if ar.pax_headers.get("comment")!=commit:
                raise ValueError(f"Different content revision in {path}")
            if any(not (m.isfile() or m.isdir()) for m in ar.getmembers()):
                raise ValueError("unexpected archive link")
            ar.extractall(root,filter="data")
    expected = {}
    for line in TREE.read_text().splitlines():
        info,name = line.split("\t",1)
        mode,kind,digest = info.split()
        if (mode,kind)!=("100644","blob"):
            raise ValueError(name)
        expected[name] = digest
    files = {f.relative_to(root).as_posix():f for f in root.rglob("*") if f.is_file()}
    if expected.keys()!=files.keys():
        raise ValueError(sorted(expected.keys() ^ files.keys())[:5])
    for name,p in files.items():
        data = p.read_bytes()
        digest = hashlib.sha1(f"blob {len(data)}\0".encode()+data,usedforsecurity=False).hexdigest()
        if expected[name]!=digest or p.stat().st_mode & 0o111:
            raise ValueError(f"Changed file {name}")
    if sha(root/ZIP)!=PIN["zip"]:
        raise ValueError("Different preview ZIP")
    return len(expected)


def command(folder, *args, status=0):
    e = dict(os.environ,PYTHONPATH="",PYTHONNOUSERSITE="1",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    p = subprocess.run([sys.executable,"-B",*args],cwd=folder,env=e,
                       capture_output=True,text=True,timeout=420)
    if p.returncode!=status:
        raise ValueError(p.stdout[-900:]+p.stderr[-1800:])
    return (p.stdout+p.stderr).strip()


def check(part):
    root = work()/"scratch"/"public"
    root.mkdir(exist_ok=True,parents=True)
    total = unpack(root)
    if part=="tests":
        results = command(root,"-m","unittest","discover","-s","simulator","-t",".")
        if "Ran 87 tests" not in results or not results.endswith("OK"):
            raise ValueError(results[-500:])
        for name,code in (("raised-clock",0),("two-photon-yield",1)):
            if name not in command(root,"-S","-m","simulator.examples",name,status=code):
                raise ValueError(name)
    elif part=="register":
        results = command(root,"repo/publication/evidence/check.py","register","followups")
    elif part=="audit":
        results = command(root,"-S",str(TOPIC/"check_scores.py"))
    elif part=="archive":
        mini = root.parent/"mini"
        with ZipFile(root/ZIP) as archive:
            archive.extractall(mini)
        results = command(mini,"-S","-m","unittest","simulator.test_world")
        if "Ran 8 tests" not in results:
            raise ValueError("missing tests")
        args = ["-S","-m","simulator.replay_world"]
        output = command(mini,*args,"--json")
        if len(json.loads(output))!=10 or output!=command(root,*args,"--json"):
            raise ValueError("discrepant signed readings")
        if command(mini,*args)!=command(root,*args):
            raise ValueError("different human-readable tables")
        results += "\nMatched ten readings and both output formats."
    elif part=="clocks":
        results = command(root,"-m","gravity.orbits.clock_case.replay")
    elif part=="links":
        checked = 0
        for md in root.rglob("*.md"):
            for raw in re.findall(r'\]\(([^)\s]+)\)',md.read_text()):
                ref = raw.strip("<>")
                if ref.startswith(("https://","http://","#","mailto:")):
                    continue
                target = (md.parent/ref.partition("#")[0]).resolve()
                if not target.is_relative_to(root.resolve()) or not target.exists():
                    raise ValueError((str(md.relative_to(root)),ref))
                checked += 1
        if TAG not in (root/"CITATION.cff").read_text() or TAG not in (root/"README.md").read_text():
            raise ValueError("check public version")
        results = f"Found {checked} local link targets."
    else:
        raise ValueError(part)
    return dict(part=part,source=PIN,files=total,result=results[-700:])


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",check(sys.argv[1]))
    else:
        from rip_queue.parallel_reductions import parents
        packets,ids = parents("world-publication-run")
        rows = {p["part"]:files["reading.json"] for p,files in packets}
        if (set(rows)!=set(CHECKS) or len(packets)!=len(CHECKS) or
            len({v["files"] for v in rows.values()})!=1 or
            any(v["source"]!=PIN or v["part"]!=k for k,v in rows.items())):
            raise ValueError("incomplete or inconsistent checks")
        evidence("summary",dict(inputs=ids,source=PIN,files=rows["links"]["files"],
                                results={k:v["result"] for k,v in rows.items()}))
    verdict("pass")
