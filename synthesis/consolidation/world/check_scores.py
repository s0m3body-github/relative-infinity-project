"""Audit the recorded comparisons and standalone files in this repository checkout."""
from collections import Counter
import csv
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ZIP = HERE / "Hajduch-world-replay-preview.zip"
SHA256 = "49bae1f1ab207d6772abcf21be2ba62cf8a453be1199744d314b5c204ff331d1"


def require(condition, label):
    if not condition:
        raise ValueError(f"Check failed for {label}")


def check_files():
    require(sha256(ZIP.read_bytes()).hexdigest() == SHA256, ZIP.name)
    with ZipFile(ZIP) as archive:
        manifest = archive.read("MANIFEST.sha256").decode().splitlines()
        for line in manifest:
            expected, path = line.split("  ", 1)
            data = archive.read(path)
            require(sha256(data).hexdigest() == expected, path)
            if path == "README.md":  # The checkout has its own instructions.
                continue
            base = HERE if path in ("MODEL.md", "scores.json") else ROOT
            require((base / path).read_bytes() == data, path)


def selection(scores):
    names, selected = {}, set()
    for case, record in scores["readings"].items():
        require(case not in names, case)
        names[case] = record
        for p in record["points"]:
            require(p["reduced"] - p["observed"] == p["reduced_minus_observed"], case)
        if record["standard"] == "PASS":
            require(record["passed"], case)
            selected.add((case, "case", ""))
        for old, prior in record["aliases"].items():
            require(old not in names and prior["status"] == "GAP" and record["passed"], old)
            names[old] = prior
            selected.add((old, "case", ""))
        for label in record["components"]:
            require(label in {p["setting"] for p in record["points"]}, label)
            selected.add((case, "component", label))
        if record["conditional"]:
            d = record["details"]
            low, high = d["band"]
            require(case == "j0651-quarter-stellar-clock" and
                    low <= d["example"] <= high and low <= d["example_reference"] <= high
                    and not low <= d["central"] <= high, case)
            selected.add((case, "calibration",
                          "Brown two-error optical masses, frozen quarter and one stellar return"))
    review = scores["review"]
    require(not review["remaining"] and len(selected) == len(review["shared"])
            and selected == set(map(tuple, review["shared"])), "selection")
    counts = Counter(scope for _, scope, _ in selected)
    direct = sum(1 for name, scope, _ in selected if scope == "case" and name in scores["readings"])
    require(counts == review["counts"] == {"case": 62, "component": 19, "calibration": 1}
            and direct == review["direct"] == 49, "scope totals")
    return names


def check_register(names, preparation):
    with (ROOT / "simulator/measurement-results.csv").open(newline="", encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f) if r["preparation"] == preparation]
    index = {r["case"]: r for r in rows}
    require(len(rows) == len(index) == 261 and len(names) == 65, preparation)
    for case, record in names.items():
        row = index[case]
        require(record["criterion"] == row["criterion"]
                and record.get("previous", record.get("status")) == row["hajduch_verdict"]
                and record.get("standard", "PASS") == row["reference_verdict"]
                and len(record["points"]) == int(row["records"]), case)
    print(f"Matched {len(names)} case names to the {len(rows)}-case {preparation} register.")


if __name__ == "__main__":
    check_files()
    scores = json.loads((HERE / "scores.json").read_bytes())
    require(scores["preparations"] == ["ideal", "stage-survival"], "preparations")
    names = selection(scores)
    for preparation in scores["preparations"]:
        check_register(names, preparation)
    print("Verified the ZIP, signed residuals and recorded selection.")
