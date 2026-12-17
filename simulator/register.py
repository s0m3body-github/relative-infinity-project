"""Audit the two preparations in the published comparison table."""
from collections import Counter
import csv
from pathlib import Path
import re

ROOT = Path(__file__).parent
EXPECTED = {("PASS","PASS"):132, ("GAP","GAP"):83, ("GAP","PASS"):33, ("PASS","GAP"):13}


def audit():
    seen = {"ideal": {}, "stage-survival": {}}
    with (ROOT / "measurement-results.csv").open(encoding="utf-8", newline="") as src:
        for record in csv.DictReader(src):
            group = seen[record["preparation"]]
            case = record["case"]
            if case in group or not record["source"] or not record["criterion"]:
                raise ValueError(f"duplicate or undocumented case {case}")
            group[case] = record["hajduch_verdict"], record["reference_verdict"]
    for preparation, group in seen.items():
        counts = Counter(group.values())
        if counts != EXPECTED:
            raise ValueError(f"check the reported totals for {preparation}: {counts}")
        print(preparation, len(group), dict(counts))
    table = {}
    for line in (ROOT / "measurement-results.md").read_text(encoding="utf-8").splitlines():
        if line.startswith("| `"):
            key = line.split("`")[1]
            pair = line.rsplit("|", 3)[1].replace("*", "").strip()
            if key in table:
                raise ValueError(f"duplicate table row {key}")
            table[key] = tuple(re.split(r"\s*/\s*", pair.upper()))
    if table != seen["ideal"] or seen["stage-survival"].keys() != table.keys():
        raise ValueError("the Markdown register and CSV disagree")
    return seen


if __name__ == "__main__":
    audit()
