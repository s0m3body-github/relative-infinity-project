"""Check the portable overlay and draw the phase-14 curve using the public inputs."""
import json
import shutil
import sys
import subprocess
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import work, evidence, verdict

src = Path("repo/publication/drafts")
dest = work()/"scratch"/"hidden_phase"
rev = dest/"review"
(rev/"data").mkdir(parents=True,exist_ok=True)
names = ["speed.py","edges.py","band.py","strip.py","offsets.py","one_unit.py","offset_figure.py",
         "chromatic.py","data/speed.json","data/offsets.json","data/one-unit.json","data/outgoing.json"]
for name in names:
    shutil.copyfile(src/"hidden-phase-review"/name,rev/name)
shutil.copyfile(src/"hidden-phase"/"verify.py",dest/"verify.py")
sys.path.insert(0,str(rev))
from strip import checks, require
from offset_figure import draw

summary = json.loads((rev/"data/offsets.json").read_text())
controls = checks(0,1)
require(controls["tally"]==summary["counts"] and controls["regression"]==summary["regression"],
        "combined strip audit")
cert = json.loads((rev/"data/one-unit.json").read_text())
result = subprocess.run([sys.executable,str(rev/"one_unit.py")],
                        check=True,capture_output=True,text=True)
require(all(v==cert[k] for k,v in json.loads(result.stdout).items()),"unit replay")
svg,rows = draw()
check = summary["reference"]["tests"][1]
require(abs(rows[0]["rate"]-check["baseline"])<1e-8,"alignment")
require(all(abs(r["rate"]-r["separate"])<1e-10 for r in rows if r["z"]>=1),"separation")
evidence("figure",dict(sources={name:sha(rev/name) for name in names},
                       curve=rows,controls=controls,svg=svg))
verdict("pass")
