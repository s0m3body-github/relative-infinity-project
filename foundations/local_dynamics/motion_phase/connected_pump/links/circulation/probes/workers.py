"""Snapshot scheduler metadata only. Never fetch or recompute scientific results."""
import collections
import csv
import datetime
import json
from pathlib import Path
from rip_queue.client import Client

ROOT = Path(__file__).parent


def snapshot(root=ROOT):
    client = Client()
    rows = {}

    def read(name):
        return json.loads((root / (name + ".json")).read_text())

    def record(spec, label, stage, run):
        ident = run["id"]
        if ident in rows:
            raise ValueError("duplicate job " + ident)
        observed = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
        rows[ident] = [observed, label, stage, spec["revision"], ident,
                       run.get("host") or "-", run["status"],
                       json.dumps(run.get("parameters") or {}, sort_keys=True, separators=(",", ":"))]
        if run["status"] not in {"queued", "running", "completed"}:
            print("Check", label, ident, run["status"])

    for spec in read("jobs")["studies"]:
        item = client.json("/api/studies/" + spec["id"])
        if (item["revision"] != spec["revision"] or item["study"] != spec["study"]
                or item["stages"][-1]["jobs"][0]["id"] != spec["score"]
                or sum(len(s["jobs"]) for s in item["stages"]) != spec["total"]):
            raise ValueError("study changed " + spec["id"])
        for stage in item["stages"]:
            for run in stage["jobs"]:
                record(spec, spec["study"], stage["name"], run)
    for spec in read("pilots") + read("joins") + read("interim"):
        run = client.json("/api/runs/" + spec["id"])["run"]
        if run["revision"] != spec["revision"] or run["recipe"] != spec["recipe"]:
            raise ValueError("job changed " + spec["id"])
        record(spec, spec["recipe"], "single", run)
    with (root / "node-status.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["observed_utc", "study_or_recipe", "stage", "revision",
                         "run_id", "host", "status", "parameters"])
        writer.writerows(rows.values())
    print(len(rows), "scheduler entries")
    print(collections.Counter((r[5], r[6]) for r in rows.values()))
    print(collections.Counter(r[6] for r in rows.values()))


if __name__ == "__main__":
    snapshot()
