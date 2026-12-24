"""Replay the released 261-case edition without editing either simulator."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from repo.publication.diligence.reconcile import assemble, OVERLAY
from rip_queue.data import sha
from rip_queue.science import evidence, verdict, work
from synthesis.consolidation.shear.summarize import collect

PREPS = ("ideal", "stage-survival")
TESTS = {
    "priority": ("parity", "ion_current"),
    "shadow": ("shell_exchange", "strong_fall"),
    "eclipse": ("eclipse_shape", "stellar_overlap"),
    "orbit": ("binary_structure", "binary_impedance", "binary_delay"),
    "aperture": ("j0651_quadrature", "j0651_secondary"),
    "optical": ("j0651_scale",),
}
PARTS = [*PREPS, *TESTS]
LEDGER = Path("synthesis/consolidation/ledger.json")
SOURCES = {p.name:sha(p) for p in (LEDGER, OVERLAY, Path(__file__))}


def run(part):
    args = (["simulator","parity","--preparation",part,"--json"] if part in PREPS else
            ["unittest",*("simulator.test_"+x for x in TESTS[part])])
    with tempfile.TemporaryDirectory(dir=work()) as folder:
        root = Path(folder)
        assemble(root)
        p = subprocess.run([sys.executable,"-B","-S","-m",*args],cwd=root,text=True,
                           env=dict(os.environ,PYTHONPATH=""),capture_output=True)
    if p.returncode != (1 if part in PREPS else 0):
        raise ValueError(p.stdout[-300:]+p.stderr[-1800:])
    if part not in PREPS:
        return dict(args=args,report=p.stderr[-450:])
    gate = json.loads(p.stdout)
    ref = json.loads(LEDGER.read_text())["preparations"][part]
    keys = ("case","scope","setting")
    key = lambda q: tuple(q[k] for k in keys)
    rows = {key(t):t for t in gate["targets"]}
    drift = [key(t) for t in ref["targets"] if any(t[k]!=rows.get(key(t),{}).get(k)
             for k in ("candidate","reference","status","replay"))]
    return dict(preparation=part,cases=gate["cases"],passing=gate["reference_passing_cases"],
                gate=gate["numerical_gate"],open=gate["open_targets"],drift=drift,
                open_relativity=[r for r in ref["targets"] if r["status"]=="open"])


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=run(part)))
        verdict("diagnostic" if part in PREPS else "pass")
    else:
        results,ids = collect("individual-original-run",dict(part=PARTS),lambda row:row["sources"]==SOURCES)
        values = {k:results[k,]["row"] for k in PARTS}
        ok = all(not values[k]["drift"] and (values[k]["cases"],values[k]["passing"])==(261,165)
                 for k in PREPS) and values[PREPS[0]]["open_relativity"]==values[PREPS[1]]["open_relativity"]
        evidence("summary",dict(sources=SOURCES,inputs=ids,values=values,match=ok))
        verdict("diagnostic" if ok else "gap")
