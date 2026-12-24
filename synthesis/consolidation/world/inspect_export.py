"""Reconcile the extracted preview, the workspace entry point and the fixed comparison."""
import base64
import hashlib
from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile

from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import replay_world
from .readings import archive

HERE = Path(__file__).parent


def check():
    packets,ids = parents("world-verify-run")
    (params,data), = packets
    verified = archive("verify")
    if params!={"part":"preview"} or any(verified["inputs"].get(k)!=h for k,h in ids.items()):
        raise ValueError("use the verified preview")
    blob = base64.b64decode(data["reading.json"]["row"]["zip_base64"],validate=True)
    if hashlib.sha256(blob).hexdigest()!=verified["preview"]["sha256"]:
        raise ValueError("archive changed")
    with ZipFile(BytesIO(blob)) as z:
        for record in z.read("MANIFEST.sha256").decode().splitlines():
            digest,name = record.split("  ",1)
            if hashlib.sha256(z.read(name)).hexdigest()!=digest:
                raise ValueError(name)
        for key in ("replay_world.py","world_inputs.json","world.py","test_world.py"):
            p = HERE/key if (HERE/key).exists() else Path("simulator")/key
            if z.read("simulator/"+key)!=p.read_bytes():
                raise ValueError(key)
        scores = json.loads(z.read("scores.json"))
    for name in ("readings","statuses","review","laboratory"):
        if scores[name]!=archive("edition")[name]:
            raise ValueError(name)
    command = [sys.executable,"-S","-m","synthesis.consolidation.world.replay_world","--json"]
    result = subprocess.run(command,capture_output=True,check=True)
    rows = json.loads(result.stdout)
    source = archive("world_inputs")
    if rows!=replay_world.replay(source):
        raise ValueError("changed installed entry point")
    # Keep a calibration fixed while moving one unrelated object. Exactly one
    # prediction should respond. A stored GR column or shared fit would fail.
    labels = set(source["preparations"]["orbits"])
    changes = {}
    base = replay_world.predictions(source["preparations"])
    for k in sorted(labels):
        trial = archive("world_inputs")["preparations"]
        trial["orbits"][k]["masses_s"][0] *= 1.01
        variant = replay_world.predictions(trial)
        if {c for c in base if base[c]!=variant[c]}!={k}:
            raise ValueError("cross-case tuning or unused input")
        changes[k] = variant[k]-base[k]
    return dict(inputs=ids,readings=len(rows),calibration_changes=changes,sha256=verified["preview"]["sha256"])


if __name__=="__main__":
    evidence("summary",check())
    verdict("diagnostic")
