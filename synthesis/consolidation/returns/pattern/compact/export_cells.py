"""Package the cell report from the saved nodes, and check its portable reader."""
import base64
import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from rip_queue.science import evidence, verdict
from . import cells

if __name__=='__main__':
    raw,summary = cells.report()
    packed = gzip.compress(raw,compresslevel=5,mtime=0)
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)/'cells.csv.gz'
        path.write_bytes(packed)
        saved = subprocess.check_output([sys.executable,'-S',cells.__file__,'--check',str(path)],text=True)
        if json.loads(saved)!=summary:
            raise ArithmeticError('portable reader disagrees')
    evidence('reading',dict(summary=summary,gzip_b64=base64.b64encode(packed).decode('ascii')))
    verdict('diagnostic')
