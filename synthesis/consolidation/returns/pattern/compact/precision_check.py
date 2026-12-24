"""Run the portable linear count and tighter contour constants without third-party modules."""
import json
from pathlib import Path
import subprocess
import sys
from rip_queue.science import evidence, verdict

if __name__=='__main__':
    path = Path(__file__).with_name('precision.py')
    result = json.loads(subprocess.check_output([sys.executable,'-S',str(path)],text=True))
    evidence('reading',result)
    verdict('diagnostic')
