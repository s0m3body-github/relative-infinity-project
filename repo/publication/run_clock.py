"""Assemble the new clock comparison over the frozen public S2 solver on a compute node."""
import hashlib
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

from rip_queue.parallel_reductions import parents
from rip_queue.science import work, evidence, verdict

HERE = Path(__file__).parent


def assemble():
    path = HERE/"editions/2026-12-20.tar.gz"
    if hashlib.sha256(path.read_bytes()).hexdigest() != "8cfb2d4cd4b84d3969b45728147f359c59a82eaf5ec1e154f4d4b7fb46217458":
        raise ValueError("wrong release")
    root = work()/"scratch"/"clock"
    root.mkdir(exist_ok=True,parents=True)
    with tarfile.open(path) as ar:
        ar.extractall(root, members=(m for m in ar if m.name.startswith("gravity/orbits/s2_redshift/")),
                      filter="data")
    dst = root/"gravity/orbits"
    shutil.copytree(HERE/"clock_case",dst/"clock_case",dirs_exist_ok=True)
    source = dst/"s2_redshift"/"dynamics.py"
    tag = '    if law == "alternating":'
    body = source.read_text()
    if body.count(tag)!=1:
        raise ValueError("solver interface changed")
    source.write_text(body.replace(tag,"    if callable(law):\n        return law(u)\n"+tag))
    return root


def launch(module, *args, cwd=None, standard=False, accepted=(0,)):
    cmd = [sys.executable,"-B"]+(["-S"] if standard else [])+["-m",module,*args]
    p = subprocess.run(cmd,cwd=cwd,env=dict(os.environ,OPENBLAS_NUM_THREADS="1",
                       OMP_NUM_THREADS="1",PYTHONPATH=""),capture_output=True,text=True)
    if p.returncode not in accepted:
        raise ArithmeticError(str(cmd)+"\n"+p.stdout[-1000:]+"\n"+p.stderr[-2200:])
    return p.stdout if not p.stderr else p.stdout+"\n"+p.stderr


def score():
    packets, hashes = parents("clock-ruler")
    spec = json.loads((HERE.parents[1]/"rip_queue/studies/clock-ruler.json").read_text())
    grid = spec["stages"][0]["grid"]
    expected = {a+"/"+b for a,b in itertools.product(grid["clock"],grid["ruler"])}
    result = {}
    for p, files in packets:
        v = files["predictions.json"]
        if (p["clock"],p["ruler"])!=(v["clock"],v["ruler"]):
            raise ValueError("inconsistent parameters")
        result[v["clock"]+"/"+v["ruler"]] = v
    if set(result)!=expected or len(packets)!=len(expected):
        raise ValueError("incomplete comparison")
    evidence("summary",dict(inputs=hashes,grid=result))
    verdict("diagnostic")


def main():
    mode, *args = sys.argv[1:]
    if mode=="score":
        score()
        return
    if mode=="direct":
        from .clock_case.independent import compare
        evidence("direct",compare())
        verdict("pass")
        return
    if mode=="fit":
        root=assemble()
        out=launch("gravity.orbits.clock_case.stellar",*args,cwd=root)
        evidence("predictions",json.loads(out))
        verdict("diagnostic")
    elif mode=="new":
        root=assemble()
        tests=launch("unittest","gravity.orbits.clock_case.test_case",cwd=root)
        if "Ran 6 tests" not in tests or "OK" not in tests:
            raise ValueError(tests)
        v=json.loads(launch("gravity.orbits.clock_case.tracking",cwd=root,standard=True))
        evidence("tracking",dict(tests=tests,results=v))
        verdict("pass")
    elif mode=="benchmark":
        tests=launch("unittest",*("simulator.test_"+k for k in (
            "mercury","mercury_station","beam_counterexample","clock_intervals",
            "contact_clock","strong_fall")),standard=True)
        checks={k:launch("simulator","check","--case",k,"--table",standard=True,accepted=(0,1))[-1200:]
                for k in ("mercury-range","mercury-linear-clock","mercury-perihelion","sgra-universal-clock-shadow")}
        evidence("original",dict(tests=tests,checks=checks))
        verdict("pass" if "OK" in tests else "gap")
    else:
        raise ValueError(mode)


if __name__=="__main__":
    main()
