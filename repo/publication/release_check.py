"""Run only the clean public checkout inside a scheduled job."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
from rip_queue.science import work, evidence, verdict

edition = Path(__file__).parent / "editions"
mode = sys.argv[1]
previous_tag = edition / "2026-12-20.1-final.tar.gz"
bundle = edition / "2026-12-22.tar.gz" if mode == "hidden" else previous_tag
root = work() / "scratch" / "public"
root.mkdir(exist_ok=True, parents=True)
with tarfile.open(bundle) as archive:
    for m in archive:
        if not (m.isfile() or m.isdir()) or not (root/m.name).resolve().is_relative_to(root):
            raise ValueError("unexpected path")
    archive.extractall(root, filter="data")
results = {}


def run(name, args, expected=0, contains=()):
    env=dict(os.environ, PYTHONPATH="", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    proc=subprocess.run([sys.executable,"-B",*args.split()],cwd=root,env=env,
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(name,proc.returncode,proc.stdout[-1500:], flush=True)
    results[name]=dict(exit=proc.returncode,log=proc.stdout[-1900:],
                       ok=proc.returncode==expected and all(x in proc.stdout for x in contains))


def links():
    errors=[]
    for f in root.rglob("*.md"):
        for ref in re.findall(r'\]\(([^)\s]+)\)', f.read_text()):
            ref=ref.strip("<>")
            if ref.startswith(("https://","http://","#","mailto:")):continue
            local=(f.parent/ref.partition("#")[0]).resolve()
            if not local.is_relative_to(root.resolve()) or not local.exists():
                errors.append([str(f.relative_to(root)),ref])
    return errors


if mode == "hidden":
    # The six preliminary jobs used this exact article over the preceding release.
    study = Path(__file__).resolve().parents[2] / "synthesis/consolidation/returns/pattern/compact"
    receipt = json.loads((study / "release-check.json").read_text())
    if not receipt["ok"] or not all(receipt["passes"].values()):
        raise ValueError("unverified article")
    if hashlib.sha256(previous_tag.read_bytes()).hexdigest() != receipt["baseline"]:
        raise ValueError("unexpected previous edition")
    topic = root / "foundations/hidden_phase"
    manifest = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in topic.iterdir()}
    if manifest != receipt["manifest"]:
        raise ValueError("unexpected changes to Hidden Phase")
    actual = {f.relative_to(root).as_posix() for f in root.rglob("*") if f.is_file()}
    changed = set()
    with tarfile.open(previous_tag) as base:
        for item in base:
            if not item.isfile():
                continue
            actual.remove(item.name)
            if (root / item.name).read_bytes() != base.extractfile(item).read():
                changed.add(item.name)
    if actual != {"foundations/hidden_phase/" + file for file in manifest}:
        raise ValueError("unexpected additions")
    if changed != {"README.md", "CITATION.cff", "CHANGELOG.md", "repo/publication/README.md"}:
        raise ValueError(changed)
    if hashlib.sha256((root / "README.md").read_bytes()).hexdigest() != receipt["results"]["tree"]["intro"]:
        raise ValueError("unexpected introduction")
    errors = links()
    results["links"] = dict(ok=not errors, errors=errors[:30])
    results["edition"] = dict(ok=True, changed=sorted(changed), files=len(actual), passes=receipt["passes"])
    run("verdicts", "repo/publication/evidence/check.py register followups",
        contains=("Reproduced register", "Reproduced followups"))

if mode=="credit":
    # The founder approved his byline during the scientific replays. Reuse those
    # checks only if every other file in the release is byte-identical.
    previous=edition/"2026-12-20.1.tar.gz"
    if hashlib.sha256(previous.read_bytes()).hexdigest()!="aa0dd57100e90c2dd47056f4ca2633c15273de4ca0ac5e85b7fefdd0fcef515f":
        raise ValueError("unexpected review bundle")
    expected={"README.md","CITATION.cff","repo/publication/evidence/questions.md",
              "repo/publication/evidence/contributions.md"}
    changed=set()
    actual={p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}
    with tarfile.open(previous) as base:
        for item in base:
            if not item.isfile():
                continue
            actual.remove(item.name)
            if (root/item.name).read_bytes()!=base.extractfile(item).read():
                changed.add(item.name)
    if actual or changed!=expected:
        raise ValueError((actual,changed))
    for item in changed:
        body=(root/item).read_text()
        if "Martin Hajduch" not in body or "@" in body:
            raise ValueError(item)
    cff=(root/"CITATION.cff").read_text()
    for field in ('family-names: "Hajduch"', 'given-names: "Martin"', 'name: "Relative Infinity Project"'):
        if field not in cff:
            raise ValueError(field)
    results["credit"]=dict(ok=True,changed=sorted(changed),base=hashlib.sha256(previous.read_bytes()).hexdigest())
    errors=links()
    results["links"]=dict(ok=not errors,errors=errors[:30])
    run("verdicts","repo/publication/evidence/check.py register followups",
        contains=("Reproduced register","Reproduced followups"))
elif mode=="review":
    run("evidence","repo/publication/evidence/check.py",
        contains=tuple("Reproduced "+key for key in ("register","followups","s2","ions","signs")))
elif mode=="clock":
    run("limits","-m unittest gravity.orbits.clock_case.test_case", contains=("Ran 6 tests","OK"))
    run("direct","-S -m gravity.orbits.clock_case.independent",
        contains=("rounding-sensitive", "checks/inverse"))
    run("replay","-m gravity.orbits.clock_case.replay",
        contains=("Verified 813 observations and station bounds","Verified direct ray extrema",
                  "Reproduced 12 optical predictions and 48 stellar scores"))
    import xml.etree.ElementTree as ET
    results["figure"] = dict(ok=ET.parse(root/"gravity/orbits/clock_case/shadow.svg").getroot().tag.endswith("svg"))
elif mode in ("clock-refit","clock-adverse"):
    clock,ruler=("one","harmonic") if mode=="clock-refit" else ("checks","harmonic")
    run(mode,f"-m gravity.orbits.clock_case.replay --refit {clock} {ruler}",
        contains=(f"Refitted {clock}/{ruler} on all four panels",))
elif mode=="sky":
    run("S2","-m gravity.orbits.s2_redshift.replay --all",contains=("omitted-primary","gr-flagged","gap"))
elif mode in ("examples", "hidden"):
    run("clock","-S -m simulator.examples raised-clock",contains=("raised-clock",))
    run("two","-S -m simulator.examples two-photon-yield",1,("two-photon-yield",))
    run("survival","-S -m simulator.examples two-photon-yield --preparation stage-survival",1,("two-photon-yield",))
    run("hydrogen","-m quantum.electron_current.collision_light.response.distorted_return.backward140",contains=("59/576",))
    run("register","-S -m simulator.register")
    run("pulsar","-S -m relativity.compare")
elif mode=="suite":
    run("tests","-m unittest discover -s simulator -t .",contains=("Ran 79 tests","OK"))
elif mode=="rubidium":
    run("forward","-m quantum.energy_exchange.excitation_time.replay",
        contains=("Ran 7 tests", "Saved record reproduced", "exchange outside two errors: e",
                  "published outside two errors: e", "-0.838", "+0.637", "+0.453"))
elif mode=="optics-tests":
    packages = ("quantum.energy_exchange.excitation_time.test_study",
                "quantum.energy_exchange.excitation_time.test_meter",
                "quantum.energy_exchange.excitation_time.test_replay",
                "quantum.energy_exchange.caesium_return.test_paths")
    run("optics","-m unittest " + " ".join(packages),contains=("Ran 12 tests","OK"))
elif mode=="caesium":
    run("paths","-S -m quantum.energy_exchange.caesium_return.paths",
        contains=('"routes": 2048','"at_five": 2','"upper": 0.001953125','"thermal": []'))
elif mode=="love":
    run("paired", "-m quantum.particle_love.replay",
        contains=("Reproduced 2097152 pairs and six fits", "record_changed  0.28558683",
                  "3/2/full/0 1.0 [0.9875, 1.0]", "3/2/short/0.9 0.9875 [0.9325, 1.0]"))
elif mode=="love-tests":
    run("choice", "-m unittest quantum.particle_love.test_model",
        contains=("Ran 6 tests", "OK"))
elif mode=="links":
    errors=links()
    results["links"]=dict(ok=not errors,errors=errors[:30])
else:
    raise ValueError(mode)
ok=all(r["ok"] for r in results.values())
evidence("release",dict(mode=mode,archive=hashlib.sha256(bundle.read_bytes()).hexdigest(),results=results))
verdict("pass" if ok else "gap")
