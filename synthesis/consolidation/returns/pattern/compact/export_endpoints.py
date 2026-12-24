"""Save a direct two-endpoint check and the complete four-corner projections."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from rip_queue.science import evidence, verdict
from . import endpoints


if __name__=='__main__':
    raw,summary = endpoints.report()
    if summary['verified'] and summary['same_minima']:
        with tempfile.TemporaryDirectory() as d:
            filename = Path(d)/'endpoints.csv'
            filename.write_bytes(raw)
            saved = subprocess.check_output([sys.executable,'-I','-S',endpoints.__file__,
                                             '--check',str(filename)],text=True)
            if json.loads(saved)!=summary:
                raise ArithmeticError('portable reader disagrees')
    evidence('reading',dict(summary=summary,table=raw.decode('ascii')))
    verdict('diagnostic')
