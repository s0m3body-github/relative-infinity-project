"""Exercise the public entry point on a worker and retain the evidence."""
import json
import subprocess
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from .replay import HERE


if __name__ == "__main__":
    results = []
    for args in ([], ["--fresh"]):
        raw = subprocess.check_output([sys.executable, "-m", __package__+".replay", *args])
        results.append(json.loads(raw))
    evidence("reading", dict(source=sha(HERE / "replay.py"), results=results))
    verdict("diagnostic")
