"""Verify the frozen job IDs, revisions and complete score inputs before a comparison."""
import json
from pathlib import Path
from .data import sha
from .parallel_reductions import verified_steps


def plans(root,studies,extras):
    scores={r["study"]:r for r in json.loads((root/"jobs.json").read_text())["studies"]}
    chosen=list(extras)
    for name in studies:
        r=scores[name]
        chosen.append(dict(recipe=name+"-score",id=r["score"],revision=r["revision"],
                           parameters={},count=r["total"]-1))
    by_id={s["id"]:s for s in chosen}
    if not chosen or len(by_id)!=len(chosen):
        raise ValueError("Empty or duplicate comparison")
    return by_id


def load(expected):
    packets={}
    hashes={}
    for path in Path("/parents").glob("*.json"):
        spec=expected[path.stem]
        rec=json.loads(path.read_bytes())
        r=rec["run"]
        if (r["id"]!=path.stem or r["status"]!="completed" or
                any(r[k]!=spec[k] for k in ("recipe","revision","parameters")) or
                not verified_steps(r,rec["receipts"])):
            raise ValueError("Unverified parent "+path.stem)
        edges=r.get("after",[])
        if "after" in spec and sorted(spec["after"])!=sorted(edges):
            raise ValueError("Changed prerequisites "+path.stem)
        files={k:v["data"] for k,v in rec["files"].items()}
        if "count" in spec or r["recipe"]=="beam-reuse":
            if (len(edges)!=spec.get("count",24) or
                    sorted(files["summary.json"]["inputs"])!=sorted(edges)):
                raise ValueError("Lost inputs "+path.stem)
        packets[path.stem]=files
        hashes[path.stem]=sha(path)
    if set(expected)!=set(packets):
        raise ValueError("Incomplete comparison")
    return packets,hashes
