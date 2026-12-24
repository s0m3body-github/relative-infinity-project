"""Study plans also define the exact keys required by each dependent reduction."""
from importlib import import_module
from itertools import product
from pathlib import Path
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from ... import records
from .. import device

ROOT = Path(__file__).parent
COST = ROOT.parent


def manifest():
    return dict(hermans=records.inputs(),detectors=device.manifest(),
                inputs={str(p.relative_to(COST)):sha(p) for p in [
                    *sorted((ROOT/"data").glob("*.csv")),COST/"data"/"2node_fidelities_TH_filtering_7pts.csv",
                    COST/"retention.json",COST/"joint.json",COST/"sources.json"]})


def clean(x):
    if isinstance(x,np.ndarray):
        return x.tolist()
    if isinstance(x,np.generic):
        return x.item()
    raise TypeError(type(x).__name__)


def main(key,role,*args):
    module = import_module("."+key,__package__)
    recipe = "origin-"+key
    plan = Path("rip_queue/studies")/(recipe+".json")
    grid = json.loads(plan.read_text())["stages"][0]["grid"]
    archive = dict(**manifest(),plan=sha(plan))
    if key in ("sideband","validation"):
        archive["sideband"] = {p.name:sha(p) for p in sorted((ROOT/"sideband").iterdir()) if p.is_file()}
    if key=="validation":
        archive["storage"] = sha(ROOT/"validation"/"storage.json")
    if role=="review":
        packets,inputs = parents(recipe)
        rows = {}
        for params,files in packets:
            case = files["reading.json"]
            if case["archive"]!=archive or case["params"]!=params:
                raise ValueError("input drift")
            rows["/".join(params[k] for k in grid)] = case["data"]
        if set(rows)!={"/".join(p) for p in product(*grid.values())}:
            raise ValueError("missing or unexpected settings")
        report = dict(archive=archive,inputs=inputs,summary=module.reduce(rows))
        name = "report"
    else:
        if role=="pilot":
            args = [v[0] for v in grid.values()]
        elif role!="run":
            raise ValueError(role)
        params = dict(zip(grid,args,strict=True))
        data = module.run(**params)
        report = dict(archive=archive,params=params,data=data)
        if role=="pilot":
            report["summary"] = module.reduce({"/".join(args):data})
        name = "reading"
    evidence(name,json.loads(json.dumps(report,default=clean,allow_nan=False)))
    verdict("diagnostic")


if __name__=="__main__":
    main(*sys.argv[1:])
