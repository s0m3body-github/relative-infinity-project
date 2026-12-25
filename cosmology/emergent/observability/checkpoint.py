"""Recheck the December reference evidence and focused tests from the project root."""
import json
from pathlib import Path
import re
import sys
import unittest

from rip_queue.data import sha


HERE = Path(__file__).parent
RECORDS = (
    "anchor_results", "sequence_results", "sequence_archive", "sequence_untreated",
    "replication_results", "readout_results", "mesh_results", "mesh_audit",
    "memory_results", "memory_audit", "coverage_results", "coordinate_results",
)


def verify():
    flags = []
    receipts = {}
    ledger = (HERE / "runs.md").read_text(encoding="utf-8")
    for path in sorted(HERE.glob("public*push.json")):
        event = json.loads(path.read_bytes())
        sha1 = event["after"]
        row = next((line for line in ledger.splitlines() if f"]({path.name})" in line), "")
        item = re.search(r"/blob/([0-9a-f]{40})/cosmology/emergent/observability/([^/)]+)\)", row)
        if (not item or sha1 != item[1] or event["ref"] != "refs/heads/main"
                or event["activity_type"] != "push" or sha1 in receipts):
            flags.append(path.name)
            continue
        receipts[sha1] = {"file": item[2], "sha256": sha(HERE / item[2])}
    if len(receipts) != 24 or len({r["file"] for r in receipts.values()}) != 24:
        flags.append("forecast coverage")

    reports = {}
    hashes = {}
    data = {}
    for record in RECORDS:
        path = HERE / (record + ".json")
        obj = data[record] = json.loads(path.read_bytes())
        reports[record] = dict(sha256=sha(path), sources=len(obj["sources"]),
                               recorded_flags=obj.get("flags", []))
        for key, expected in obj["sources"].items():
            if key not in hashes:
                hashes[key] = sha(HERE / key)
            if hashes[key] != expected:
                flags.append(f"{record} source {key}")
        if obj.get("lost") or obj.get("failures"):
            flags.append(record + " missing jobs or failed tests")

    old = set(data["anchor_results"]["grids"]["8_3"]["blocked"])
    grids = data["mesh_results"]["levels"]
    seq = data["sequence_results"]["uses"]["3"]
    checks = {
        "exclusions preserved": set(grids["128"]["blocked"]) == old and len(old) == 35,
        "refinement": len(grids["192"]["blocked"]) == 20 and not grids["256"]["blocked"],
        "shared orientation": seq["robust"] == seq["with_label"] == seq["cases"] == 64
                              and seq["individual"] == [32, 32, 32],
        "separate solver": all(v["count"] == 56 and not v["mismatch"] and not v["late"]
                               for v in data["replication_results"]["metrics"].values()),
        "terminal reading": data["memory_results"]["correct"] == 64
                            and data["memory_audit"]["min_gap"] > 0,
        "coordinate bounds": data["coverage_results"]["panels"]["8"]["usable"] == 144
                             and data["coordinate_results"]["obstructions"] == 66
                             and data["coordinate_results"]["same_time"]["checked"] > 0,
    }
    flags.extend(k for k, ok in checks.items() if not ok)
    return dict(flags=flags, forecasts=receipts, reports=reports, checks=checks,
                distinct_sources=len(hashes))


def main():
    result = verify()
    names = [f"{__package__}.{p.stem}" for p in sorted(HERE.glob("test_*.py"))]
    names.extend(f"cosmology.emergent.test_{k}" for k in ("clock_forecast", "turn_flux", "turn_reverse"))
    suite = unittest.defaultTestLoader.loadTestsFromNames(names)
    tests = unittest.TextTestRunner(verbosity=1).run(suite)
    result.update(modules=names, tests=tests.testsRun, skipped=len(tests.skipped),
                  failures=[str(v[0]) for v in tests.failures + tests.errors])
    if not tests.wasSuccessful():
        result["flags"].append("tests")
    if sys.argv[1:] == ["--queue"]:
        from rip_queue.science import evidence, verdict
        evidence("summary", result)
        verdict("gap" if result["flags"] else "diagnostic")
    else:
        print(json.dumps(result, indent=2))
        if result["flags"]:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
