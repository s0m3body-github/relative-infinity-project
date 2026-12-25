"""Run the public reader commands in an isolated copy with only the promised files."""
from pathlib import Path
import tempfile
import json
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from rip_queue.data import sha
from rip_queue.science import evidence, verdict

here = Path(__file__).resolve().parents[2]/"cosmology"/"emergent"/"extended-clocks"
root = here.parents[2]
reports = root/"cosmology"/"emergent"


def exercise():
    with tempfile.TemporaryDirectory() as work:
        kit = Path(work)/"Extended-Clocks"
        shutil.copytree(here,kit,ignore=shutil.ignore_patterns("__pycache__"))
        (kit/"reports").mkdir()
        for name in json.loads((kit/"readings.json").read_bytes())["sha256"]:
            if Path(name).name!=name or not name.endswith(".json"):
                raise ValueError(name)
            shutil.copyfile(reports/name,kit/"reports"/name)
        hashes = {str(f.relative_to(kit)):sha(f) for f in sorted(kit.rglob("*")) if f.is_file()}
        for p in kit.glob("*.svg"):
            p.unlink()
        def command(*args):
            return subprocess.check_output([sys.executable,"-I","-S",*args],cwd=kit,text=True)
        a = command("verify.py","--source","reports")
        b = command("verify.py")
        if a!=b or a.strip()!=(kit/"replay.txt").read_text().strip():
            raise ValueError("printed output changed")
        # A normal script invocation adds the script directory to sys.path.
        command("-c","import sys,runpy;sys.path.insert(0,'.');runpy.run_path('figures.py',run_name='__main__')")
        for name,value in hashes.items():
            if sha(kit/name)!=value:
                raise ValueError(name)
        for f in kit.glob("*.svg"):
            ET.parse(f)
        report = kit/"reports"/"scale_complete_check.json"
        report.write_bytes(report.read_bytes()+b" ")
        bad = subprocess.run([sys.executable,"-I","-S","verify.py","--source","reports"],
                             cwd=kit, capture_output=True,text=True)
        if bad.returncode!=1 or "Original reports differ" not in bad.stderr:
            raise ValueError("undetected archived input change")
        evidence("summary",dict(sources=hashes,stdout=a,negative_control="altered report rejected",
                                figures=sorted(p.name for p in kit.glob("*.svg")),flags=[]))
        print(a)
        verdict("diagnostic")


if __name__=="__main__":
    exercise()
