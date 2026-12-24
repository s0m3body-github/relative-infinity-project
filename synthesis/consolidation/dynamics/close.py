"""Audit host snapshots, parent sets and original thresholds for the six studies."""
import csv
from collections import Counter
import json
from pathlib import Path
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from rip_queue.study_inputs import load
from . import spin


def close():
    here = Path(__file__).parent
    def read(name):
        return json.loads((here/(name+".json")).read_text())
    studies = read("jobs")["studies"]+[read("rotation-jobs")]
    receipts = {r["id"]:r for r in read("receipts")}
    plan = {v["score"]:dict(recipe=v["study"]+"-score",revision=v["revision"],parameters={},
                            count=v["total"]-1,after=v["inputs"]) for v in studies}
    for v in receipts.values():
        if v["recipe"]=="shell-spin-check":
            plan[v["id"]] = dict(recipe=v["recipe"],revision=v["revision"],parameters={},after=[])
    packets,hashes = load(plan)
    hosts = {}
    total = Counter()
    with (here/"nodes.csv").open() as f:
        rows = list(csv.DictReader(f))
    for study in studies:
        name = study["study"].removeprefix("shell-")
        jobs = [r for r in rows if r["id"]==study["id"]]
        ids = study["inputs"]+[study["score"]]
        if sorted(j["job"] for j in jobs)!=sorted(ids) or not all(
            j["host"] and j["status"]=="completed" and j["revision"]==study["revision"] for j in jobs):
            raise ValueError("unverified node list")
        if packets[study["score"]]["summary.json"]!=read(name):
            raise ValueError("local score and scheduler differ")
        counts = Counter(j["host"] for j in jobs)
        hosts[name] = dict(counts)
        total.update(counts)
    if any(receipts[k]["sha256"]!=v for k,v in hashes.items()) or sum(total.values())!=len(rows):
        raise ValueError("receipt or node mismatch")
    orbital = read("spin")
    if orbital["archive"]!=spin.archive() or orbital["source"]!=sha(here/"results.json"):
        raise ValueError("changed rotational inputs")
    previous = read("results")
    summary = {}
    for key,record in orbital["selected"].items():
        if previous["transfer"]["selected"][key]!=record["prior"]:
            raise ValueError("lost third star or tidal forecast")
        timing = record["spin"]["timing"]
        summary[key] = dict(transfer=record["prior"],timing={law:{k:scores[k] for k in (
            "joint95","tight","plus_wave","count")} for law,v in timing.items()
            if "counts" in v for scores in [v["counts"]]},issues=record["spin"]["flags"])
    return dict(inputs=hashes,hosts=hosts,assigned=dict(total),completed=sum(total.values()),
                flags=orbital["flags"],selected=summary,prior=previous["parity"])


if __name__=="__main__":
    evidence("audit",close())
    verdict("diagnostic")
