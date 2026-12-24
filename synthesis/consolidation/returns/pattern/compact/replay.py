"""Run exactly the portable command in an isolated interpreter on a queue host."""
import json
from pathlib import Path
import subprocess
import sys
from rip_queue.data import sha
from rip_queue.science import evidence, verdict

if __name__=='__main__':
    path = Path(__file__).with_name('verify.py')
    result = json.loads(subprocess.check_output([sys.executable,'-I','-S',str(path)],text=True))
    other = json.loads(path.with_name('audit.json').read_text())
    if not result['regenerated'] or any(result[k]!=other[k] for k in ('archive','checks')):
        raise ArithmeticError('portable replay disagreed')
    evidence('reading',dict(source=sha(path),**result))
    verdict('diagnostic')
