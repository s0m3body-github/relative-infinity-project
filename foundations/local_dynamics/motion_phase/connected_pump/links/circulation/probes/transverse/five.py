"""Check the first reserved reading under every preassigned grid and geometry."""
import csv
import json
from pathlib import Path
import numpy as np
from rip_queue.parallel_reductions import verified_steps
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import review, study


def run():
    with Path(__file__).with_name("node-status.csv").open() as stream:
        index={r["run_id"]:r for r in csv.DictReader(stream)
               if json.loads(r["parameters"]).get("drive")=="5"}
    if len(index)!=462:
        raise ValueError("unexpected study design")
    hashes={}
    groups={}
    for job,record in index.items():
        path=Path("/parents")/(job+".json")
        packet=json.loads(path.read_bytes())
        q=packet["run"]
        p=json.loads(record["parameters"])
        if (q["id"]!=job or q["status"]!="completed" or q["recipe"]!=record["study_or_recipe"]
                or q["revision"]!=record["revision"] or q["parameters"]!=p
                or not verified_steps(q,packet["receipts"])):
            raise ValueError("wrong input "+job)
        x=packet["files"]["sector.json"]["data"]
        g,l,i=p["geometry"],p["level"],int(p["block"])
        a=study.WIDTH*i
        np.testing.assert_allclose(x["ks"],study.points(l)[a:a+study.WIDTH],atol=1.e-14)
        values=groups.setdefault((g,l),{})
        if i in values or any(x[k]!=v for k,v in p.items()) or tuple(x["config"])!=study.TIERS[l]:
            raise ValueError("mismatched block")
        values[i]=x["rows"]
        hashes[job]=sha(path)
    rows={g+"/"+l:{"5":study.reduce("5",l,[row for i in range(len(v)) for row in v[i]])}
          for (g,l),v in groups.items()}
    return dict(rows=rows,inputs=hashes,**review.compare(rows))


if __name__=="__main__":
    evidence("comparison",run())
    verdict("diagnostic")
