"""Reproduce the two-frame challenge, or replay the complete three-study comparison."""
import argparse
import hashlib
import json
import os
from pathlib import Path

from . import stability, study, transfer

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]


def record(name):
    data = json.loads((HERE/"records"/(name+".json")).read_bytes())
    for path, digest in data["sources"].items():
        if hashlib.sha256((ROOT/path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Different source or input in {path}")
    return data


def example():
    row = transfer.evaluate("light-high")
    if row["flags"] or abs(row["omitted"]) <= .01:
        raise ArithmeticError(row["flags"] or "omission did not discriminate")
    print("m1 = 0.35, m2 = 0.65, M = 0.987, Q = 0.75")
    print("Frame       predicted     filter alone    with hopping    fixed energies")
    fine = row["fine"]
    for frame in ("breit", "rest"):
        result = fine["levels"]["256"][frame]
        readings = [fine[frame], *[result[key] for key in ("filter", "hop", "fixed")]]
        print(f"{frame:8}", " ".join(f"{float(x):14.7g}" for x in readings))
    print("Entries are (F_h - F) / h^4, h = 1/256")
    print(f"Rest error omitting the antisymmetric term: {row['omitted']:.3%}")
    return row["comparisons"]


def replay():
    results = {}
    for name, module, parts in (("transport", study, study.PARTS),
                                ("stability", stability, stability.PARTS),
                                ("frame", transfer, ["tests", *transfer.CASES])):
        saved = record(name)
        if set(parts) != set(saved["results"]):
            raise ValueError(f"Trial list changed for {name}")
        rows = {part: module.evaluate(part) for part in parts}
        flags = {part: row["flags"] for part, row in rows.items() if row["flags"]}
        audit = module.review(rows)
        if audit["flags"]:
            flags["review"] = audit["flags"]
        expected = {"charge": ["filter forecast"]} if name == "stability" else {}
        print(name, "trials", len(parts), "flags", flags, flush=True)
        if flags != expected or flags != saved["flags"] or rows["tests"] != saved["results"]["tests"]:
            raise ArithmeticError(f"Unexpected score in {name}")
        results[name] = dict(tests=rows["tests"]["tests"], flags=flags, audit=audit)
    print("Reproduced the registered decisions, including the filter-only failure.")
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="verify sources and rerun all three studies")
    full = parser.parse_args().all
    result = replay() if full else example()
    if "RIP_STEP_TOKEN" in os.environ:
        from rip_queue.science import evidence, verdict
        evidence("replay" if full else "example", result)
        verdict("diagnostic")
