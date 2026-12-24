"""Join the frozen designs only after all inputs and regressions succeed."""
import json
from pathlib import Path
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import verdict, evidence

ROOT = Path(__file__).parent


def inputs():
    studies = json.loads((ROOT/"jobs.json").read_text())["studies"]
    expected = {}
    for study in studies:
        selected = study.get("replacement",study)
        expected[selected["score"]] = study["study"]+"-score",selected["revision"]
    for spec in json.loads((ROOT/"pilots.json").read_text()):
        expected[spec["id"]] = spec["recipe"],spec["revision"]
    hashes, packets = {}, {}
    for path in Path("/parents").glob("*.json"):
        pkt = json.loads(path.read_bytes())
        r = pkt["run"]
        if (r["id"]!=path.stem or r["status"]!="completed"
              or expected[path.stem]!=(r["recipe"],r["revision"])
              or not verified_steps(r,pkt["receipts"])):
            raise ValueError(f"Bad parent {path.name}")
        hashes[path.stem] = sha(path)
        key = r["recipe"]
        if key.endswith("-score"):
            packets[key[:-6]] = pkt["files"]["summary.json"]["data"]
        elif key=="bond-archive":
            packets[key] = pkt["files"]["source.json"]["data"]
        elif pkt["files"]["checks.json"]["data"]["passed"]<1:
            raise ValueError("Missing pilot evidence")
    if set(expected)!=set(hashes):
        raise ValueError("Missing studies or checks")
    for s in studies:
        if len(packets[s["study"]]["inputs"])!=s["total"]-1:
            raise ValueError("Reduction count mismatch")
    return hashes,packets


def summarize():
    hashes,d = inputs()
    archive = d["bond-archive"]
    fit = d["bond-shape"]["series"]
    transfer = d["bond-transfer"]
    response = d["bond-margins"]["groups"]
    balance = d["bond-balance"]["ranges"]
    sim = d["bond-envelope"]["tests"]
    detector = d["bond-readout"]["grid"]
    if any(v["2"]["raw"]["fraction"]!="0" for v in response.values()):
        raise ValueError("Quadratic remote effect")
    check = archive["fiftieth"]["printed_cells"]
    if check["n"]!=1361 or abs(check["upper95"]-.327)>.001:
        raise ValueError("Tan result failed to reproduce")
    for panel in ("plus","minus","mixed"):
        first = transfer["standard"]["ions"][panel]["common_bounds"]
        second = sim[panel+"/0/0"]["intersection"]
        if any(abs(a-b)>1e-8 for a,b in zip(first,second)):
            raise ValueError("Visibility bounds disagree")
    return dict(inputs=hashes, source=check, printed_alternatives={
                    k:v for k,v in archive["fiftieth"].items() if k!="rows"},
                remote={k:{p:dict(raw=v["raw"]["range"],counts=v["counts"]["16"])
                         for p,v in r.items()} for k,r in response.items()},
                balance={k:v for k,v in balance.items() if "/112/" in k or k.endswith("/14/0")},
                open_boundary=d["bond-balance"]["open_boundary"],
                chains={k:v for k,v in transfer["summary"].items()
                        if k.endswith("/0") or k.startswith("2/")},
                whole_series={k:v for k,v in sim.items() if "/0/" in k or "/256/" in k},
                shape={k:v for k,v in fit.items() if k.startswith("all/") or k.endswith("/full/0")},
                molecular={k:v for k,v in detector.items() if "/0/" in k or "/256/" in k},
                delft=transfer["finite"]["delft"])


if __name__=="__main__":
    evidence("review",summarize())
    verdict("diagnostic")
