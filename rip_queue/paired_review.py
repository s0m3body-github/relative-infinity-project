"""Audit failures on matched calibration draws at both resolutions."""

import argparse
from collections import Counter
import json
from math import comb
from pathlib import Path
from .data import save, sha

RUNS = dict(
    red="4b013630d0d2444bb9de54d36c329ebe", high="f99a24208fa74806af1ec27b6c4bfd45"
)
ROOT = Path("build/brain-compute/results")


def read(folder, scale, collect):
    run = RUNS[scale]
    if collect:
        from .client import Client

        client = Client()
        folder.mkdir(exist_ok=True, parents=True)
        if not (ROOT / (run + ".json")).exists():
            client.fetch(run)
    parent = json.loads((ROOT / (run + ".json")).read_bytes())
    summary = parent["files"]["preparation-comparison.json"]["data"]
    draws = {}
    for key, digest in summary["inputs"].items():
        path = folder / (key + ".json")
        if collect and not path.exists():
            data, _ = client.request("/api/runs/" + key + "/evidence")
            import hashlib

            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError("Unverified response")
            path.write_bytes(data)
        if sha(path) != digest:
            raise ValueError(path)
        doc = json.loads(path.read_bytes())
        d = doc["files"]["preparations.json"]["data"]
        if d["scale"] != scale or doc["run"]["id"] != key or d["index"] in draws:
            raise ValueError("Mismatched or duplicate calibration")
        draws[d["index"]] = d["results"]
    if set(draws) != set(range(288, 352)):
        raise ValueError("Missing draws")
    return draws, summary


def failures(panel, model, clock="primary"):
    result = set()
    for key in ("nominal", "fine"):
        r = panel[key][model]
        if len(r["windows"]) != 6 or all(r["windows"].values()) != r["six"]:
            raise ValueError("Wrong windows")
        result.update(k for k, v in r["windows"].items() if not v)
        if not r["clocks"][clock]["passes"]:
            result.add("clocks")
        if not r["flight"]["passes"]:
            result.add("flight")
    return result


def compare(draws, summary):
    result = {}
    for model in ["reference", *summary["models"]]:
        by_draw = {i: failures(v, model) for i, v in draws.items()}
        accepted = {i for i, f in by_draw.items() if not f}
        common = set.intersection(*by_draw.values())
        r = dict(
            count=len(accepted),
            accepted=sorted(accepted),
            always_failed=sorted(common),
            failed=Counter(k for f in by_draw.values() for k in f),
            sole_failure=Counter(k for f in by_draw.values() for k in f if len(f) == 1),
            clock_controls={
                key: sum(not failures(v, model, key) for v in draws.values())
                for key in draws[288]["fine"][model]["clocks"]
            },
        )
        if model != "reference":
            reference = set(result["reference"]["accepted"])
            a, b = accepted - reference, reference - accepted
            n = len(a) + len(b)
            r["only_candidate"] = {
                i: sorted(failures(draws[i], "reference")) for i in sorted(a)
            }
            r["only_reference"] = {i: sorted(by_draw[i]) for i in sorted(b)}
            r["two_sided_sign_tail"] = min(
                1.0, 2 * sum(comb(n, k) for k in range(min(len(a), len(b)) + 1)) / 2**n
            )
            old = summary["models"][model]["eight"]
            if (
                set(old["field_only"]) != a
                or set(old["reference_only"]) != b
                or set(old["both"]) != accepted & reference
            ):
                raise ValueError("Archived paired result did not reproduce")
        result[model] = r
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--collect", action="store_true")
    args = parser.parse_args()
    result = {k: compare(*read(args.folder / "draws", k, args.collect)) for k in RUNS}
    save(args.folder / "cosmic.json", result)
    for k, data in result.items():
        for name, r in data.items():
            print(
                k,
                name,
                r["count"],
                dict(r["failed"]),
                dict(r["sole_failure"]),
                r.get("two_sided_sign_tail"),
            )
        print(
            data["faster"]["clock_controls"],
            data["faster"]["only_candidate"],
            data["faster"]["only_reference"],
        )
