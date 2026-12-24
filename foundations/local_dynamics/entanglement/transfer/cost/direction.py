"""Evaluate and collate conditional, per-Bell-label and all-outcome receiver scores."""
from itertools import product
import sys
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from .. import records
from . import device as d


def archive():
    return dict(links=records.inputs(),detectors=d.manifest())


def summarize(row):
    x = row["pooled"]["X"]
    return dict(X=x["predicted"],widths=x["widths"],
                misses={k:[label for label,r in group.items() if not r["inside"]]
                        for k,group in row.items()})


def assess():
    packets,hashes = parents("cost-direction")
    config = archive()
    cases,controls = {},{}
    for p,files in packets:
        data = files["detector.json"]
        if data["archive"]!=config or p!=data["parameters"]:
            raise ValueError("detector controls differ")
        source,timing,bar = (p[k] for k in ("source","timing","bar"))
        key = "/".join((source,timing,bar))
        row = data["results"]
        cases[key] = dict(projection=row["meta"]["projection"],outer=row["outer"],
                          grid=row["grids"],fixed={k:summarize(v) for k,v in row["fixed"].items()})
        if source in ("optical","aligned") and (timing,bar) in (
                ("average","accepted"),("budget","rounded"),("average","measured")):
            controls[key] = row["fixed"]
    if set(cases)!={"/".join(k) for k in product(d.LINKS,d.TIMES,d.BAR)}:
        raise ValueError("detector grid is incomplete")
    for source in ("optical","aligned"):
        # Independent equality check on the three matched conditional axes.
        import json
        from .probe import SOURCE
        prior = json.loads(SOURCE.read_text())["rows"][source]["apparatus"]
        new = controls[source+"/budget/rounded"]["isotropic"]
        for label in d.PANEL:
            np.testing.assert_allclose(new["pooled"][label]["predicted"],
                       prior["pooled"][label]["predicted"],atol=1.e-11,rtol=0.)
    return dict(inputs=hashes,archive=config,primary="optical/average/accepted",
                controls=controls,comparison=cases)


def run(*args):
    if args==("review",):
        evidence("comparison",assess())
    else:
        params = dict(zip(("source","timing","bar"),args,strict=True))
        evidence("detector",dict(archive=archive(),parameters=params,results=d.run(*args)))
    verdict("diagnostic")


if __name__=="__main__":
    run(*sys.argv[1:])
