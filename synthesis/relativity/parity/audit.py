"""Inspect the frozen campaign by ID. Fetch only complete evaluation packets on request."""

import csv
import json
import hashlib
from collections import Counter
import sys
from pathlib import Path
from rip_queue.client import Client

HERE = Path(__file__).parent
ROOT = HERE.parents[2]
BUILD = ROOT / "build/relativity-parity"
STUDIES = json.loads((HERE / "studies.json").read_text())
LABELS = {"SR", "GR", "General relativity"}
EXTENDED = {
    "Solar-system dynamics",
    "Solar gravitational optics",
    "Transport of a material gyroscope",
    "Strong equivalence principle",
    "Lunar laser ranging",
    "Stationary gravitational redshift",
    "Moving clocks in terrestrial gravity",
    "Galactic-center spectroscopy",
    "Spherical gravitational optics",
    "Black-hole imaging",
    "Binary spectroscopy",
    "Lunar rotation and two-way light time",
}


def ledger():
    """Join all passing targets and keep one index row even for cases without a target."""
    path = ROOT / "simulator/measurement-results.csv"
    summary = {}
    with path.open() as stream:
        raw = list(csv.DictReader(stream))
    for prep in ("ideal", "stage-survival"):
        source = BUILD / f"parity-{prep}.json"
        data = json.loads(source.read_text())
        rows = {r["case"]: r for r in raw if r["preparation"] == prep}
        cases = {t["case"] for t in data["targets"] if t["scope"] == "case"}
        if (
            data["preparation"] != prep
            or len(rows) != data["cases"]
            or cases != {k for k, r in rows.items() if r["reference_verdict"] == "PASS"}
        ):
            raise ValueError("Check measurement register against parity replay")
        counts = Counter()
        with (BUILD / f"register-{prep}.csv").open("w", newline="") as stream:
            out = csv.writer(stream)
            out.writerow(
                [
                    "selection",
                    "case",
                    "family",
                    "scope",
                    "setting",
                    "status",
                    "replay",
                    "candidate",
                    "reference",
                    "criterion",
                    "source",
                ]
            )
            for key, r in sorted(rows.items()):
                fam = r["reference_family"]
                selection = (
                    "label"
                    if fam in LABELS
                    else "extended" if fam in EXTENDED else "other"
                )
                targets = [t for t in data["targets"] if t["case"] == key]
                for t in targets or [dict(scope="no-target", status="retained")]:
                    counts[(selection, t["scope"], t["status"])] += 1
                    out.writerow(
                        [
                            selection,
                            key,
                            fam,
                            t["scope"],
                            t.get("setting", ""),
                            t["status"],
                            t.get("replay", ""),
                            t.get("candidate", r["hajduch_verdict"]),
                            t.get("reference", r["reference_verdict"]),
                            r["criterion"],
                            r["source"],
                        ]
                    )
        summary[prep] = dict(
            inputs={
                p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                for p in (source, path)
            },
            cases=len(rows),
            reference_passes=len(cases),
            targets=len(data["targets"]),
            counts={"/".join(k): v for k, v in sorted(counts.items())},
        )
    return summary


def status(fetch=False):
    api = Client()
    totals = Counter()
    for name, row in STUDIES.items():
        study = api.json("/api/studies/" + row["id"])
        jobs = [j for s in study["stages"] for j in s["jobs"]]
        last = jobs[-1]
        if (study["study"], study["revision"], len(jobs), last["id"]) != (
            name,
            row["revision"],
            row["jobs"],
            row["evaluation"],
        ):
            raise ValueError("Unexpected job graph")
        counts = Counter(j["status"] for j in jobs)
        totals.update(counts)
        print(name, dict(counts), last.get("verdict"))
        if fetch and last["status"] == "completed":
            path = Path(api.fetch(last["id"])["path"])
            packet = json.loads(path.read_bytes())
            r = packet["run"]
            if (
                r["revision"] != row["revision"]
                or r["status"] != "completed"
                or r["step"] != r["total"]
            ):
                raise ValueError("Wrong pinned evaluation")
            files = packet["files"]
            if len(files) != 1 or set(
                next(iter(files.values()))["data"]["inputs"]
            ) != set(r["after"]):
                raise ValueError("Incomplete input manifest")
            print(path)
    print(sum(totals.values()), dict(totals))


if __name__ == "__main__":
    (action,) = sys.argv[1:]
    if action == "ledger":
        BUILD.mkdir(parents=True, exist_ok=True)
        print(json.dumps(ledger(), indent=2))
    elif action in ("status", "fetch"):
        status(action == "fetch")
    else:
        raise ValueError("Use ledger, status or fetch")
