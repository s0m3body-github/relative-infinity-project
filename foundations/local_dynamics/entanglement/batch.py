"""Check every point against the versioned study grid before reducing."""
from itertools import product
import json
from pathlib import Path
import sys
import rip_queue
from rip_queue.parallel_reductions import parents
from rip_queue.science import verdict, evidence

ROOT = Path(__file__).parent
DATA = ROOT / "data"


def main(run, reduce, *, load_parents=parents):
    _, mode, *args = sys.argv
    if mode == "run":
        evidence("readings", run(*args))
    elif mode == "score":
        name, = args
        packets, hashes = load_parents(name)
        spec = Path(rip_queue.__file__).parent / "studies" / (name+".json")
        grid = json.loads(spec.read_text())["stages"][0]["grid"]
        rows = {tuple(p[k] for k in grid): f["readings.json"] for p, f in packets}
        if len(packets) != len(rows) or set(rows) != set(product(*grid.values())):
            raise ValueError("Incomplete or duplicated design")
        evidence("summary", dict(inputs=hashes, **reduce(rows)))
    else:
        raise ValueError(mode)
    verdict("diagnostic")
