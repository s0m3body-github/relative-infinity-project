"""Verify the frozen measurement protocols and record every signed control in both collision studies."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
from simulator import parity
from quantum.electron_current.radiation.plaquette_replay import canonical_hash
from .. import mixture
from ..pair_contact import figure
from . import CASES, controls, measurements, phase

HERE = Path(__file__).parent
PREVIOUS = HERE.parent / "pair_contact/replay.json"
WORK = Path("build/hydrogen-separated-pair")


def load(p):
    return json.loads(p.read_bytes())


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def save(p, obj):
    p.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def verify(work):
    preparations = {}
    for prep, old in load(PREVIOUS)["preparations"].items():
        cases = load(work / f"check-{prep}.json")["cases"]
        n = old["cases"]
        if canonical_hash(cases[:n]) != old["reports_sha256"] or [
            r["case"] for r in cases[n:]
        ] != list(CASES):
            raise ValueError(f"The {prep} historical measurement archive changed")
        gate = parity.assess(cases, prep)
        if gate != load(work / f"parity-{prep}.json") or gate["protocols_to_review"]:
            raise ValueError(f"The {prep} priority register disagrees")
        preparations[prep] = dict(
            cases=len(cases),
            preceding_sha256=canonical_hash(cases[:n]),
            reports_sha256=canonical_hash(cases),
            reference_passing_cases=gate["reference_passing_cases"],
            open_entries=gate["open_targets"],
            verdicts=dict(
                Counter(r["status"] + "/" + r["standard"]["status"] for r in cases)
            ),
            by_scope={
                k: dict(
                    Counter(t["status"] for t in gate["targets"] if t["scope"] == k)
                )
                for k in ("case", "component", "calibration")
            },
            open_cases=[
                t["case"]
                for t in gate["targets"]
                if t["scope"] == "case" and t["status"] == "open"
            ],
        )
    scores = {}
    historical = {}
    sectors = {}
    for n in (12, 34, 36):
        obj = controls.shell(n)
        save(work / f"signed-shell-{n}.json", obj)
        scores[n] = obj["counts"]
        for seeded in (True,) if n == 12 else (False, True):
            tag = f"{n}-{'seeded' if seeded else 'original'}"
            q = controls.historical(n, seeded)
            save(work / f"signed-crossing-{tag}.json", q)
            historical[tag] = {
                k: dict(
                    counts=v["counts"], calibration_sensitivity=v["pixel_sensitivity"]
                )
                for k, v in q.items()
            }
    for e in (50, 54, 55, 100, 200):
        h = hashlib.sha256()
        for j in range(113):
            h.update(bytes.fromhex(digest(work / f"collision/n36-r40/{e}.0-{j}.json")))
        sectors[e] = h.hexdigest()
    archive = {
        p.name: digest(p) for p in sorted(measurements.DATA.iterdir()) if p.is_file()
    }
    tests = {}
    for name in ("unit.log", "hydrogen-tests.log"):
        t = (work / name).read_text()
        if not t.rstrip().endswith("OK"):
            raise ValueError(f"{name} has no successful verdict")
        tests[name] = int(re.search(r"Ran (\d+) tests", t)[1])
    sources = {
        "williams98.pdf": figure.PDF_SHA256,
        "w98fig7-000.png": phase.IMAGE,
        "bray92.pdf": "46781e9a9d2de3161365101f7a041f28c49c8e75c7dabeb6817a4930d3942de1",
        "bray54-000.png": "f1af573c003b396554d21ad6e09bd6f2a98ce54a4e302c755692000f50b6cb25",
    }
    for name, expected in sources.items():
        path = (
            Path("build/hydrogen-collision-response") if name.endswith(".pdf") else work
        ) / name
        if path.exists() and digest(path) != expected:
            raise ValueError(f"Unexpected edition of {name}")
    for path in (
        mixture.HERE / "mixture_pixels.csv",
        HERE.parent / "angular_exchange/data/mixture50_pixels.csv",
        HERE.parent / "angular_exchange/data/ccc50_trace.csv",
        HERE.parent / "angular_exchange/data/williams1981_counts.csv",
        HERE.parent / "material_channels/data/williams1981_ratios.csv",
    ):
        sources[path.name] = digest(path)
    return dict(
        preparations=preparations,
        tests=tests,
        external_sources_sha256=sources,
        preceding_collision_archive_sha256=digest(PREVIOUS),
        sectors_36_sha256=sectors,
        file_sha256=archive,
        historical_controls=historical,
        shell_controls=scores,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=WORK)
    p.add_argument("--out", type=Path, default=WORK / "replay.json")
    a = p.parse_args()
    save(a.out, verify(a.work))
