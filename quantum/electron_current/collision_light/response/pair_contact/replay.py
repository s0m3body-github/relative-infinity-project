"""Reproduce the two new measurement cases, signed controls and integrity checks for this study."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
from quantum.electron_current.radiation.plaquette_replay import canonical_hash
from simulator import parity
from .. import mixture
from ..spectral_target import measurements as spectral, study
from . import CASES, figure, measurements as m

HERE = Path(__file__).parent
WORK = Path("build/hydrogen-pair-contact")
PREVIOUS = HERE.parent / "spectral_target/replay.json"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def scores(n):
    controls = study.controls(n, "pair", lookup=m.result)
    third_shell = {}
    for e in (19.6, 54.4):
        law = m.result(n, 40, e)["laws"]["pair"]
        groups = {}
        for total in (False, True):
            rows = spectral.rows(e, total)
            values = [
                (law["totals"]["224"] if total else law["angles"][str(r["angle_deg"])])[
                    r["orbital"]
                ]
                for r in rows
            ]
            groups["total" if total else "angular"] = [
                study.point(
                    r["orbital"] if total else f"{r['angle_deg']} deg, {r['orbital']}",
                    v,
                    r["pecs"],
                    r["observed"],
                    r["lower"],
                    r["upper"],
                    2,
                )
                for r, v in zip(rows, values, strict=True)
            ]
        third_shell[str(e)] = groups
    return dict(**controls, third_shell=third_shell)


def figure_scores():
    out = {}
    for n in (12, 34, 36):
        out[n] = {}
        for mode in ("raw", "transfer", "calibrated", "pair"):
            report = m.resolved(n, mode)
            law = m.result(n, 40, 16.5)["laws"][mode]
            out[n][mode] = dict(
                **report["metrics"],
                angular_cut_change=law["angular_cut_change"],
                flux_defect=law["flux_error"],
                detector_disagreement=law["crosscheck"],
            )
    report = m.resolved()
    guards = {}
    for name in ("hajduch", "standard", "scholz"):
        outcomes = Counter()
        for p in report["comparison"]["points"]:
            if p[name] is None:
                outcomes["unreadable"] += 1
                continue
            lo, hi = p.get(name + "_trace_range", [p[name], p[name]])
            if p["inner_bar"][0] <= lo and hi <= p["inner_bar"][1]:
                verdict = "inside_for_all_picks"
            elif hi < p["outer_bar"][0] or lo > p["outer_bar"][1]:
                verdict = "outside_for_all_picks"
            else:
                verdict = "pixel_sensitive"
            outcomes[verdict] += 1
        guards[name] = dict(outcomes)
    return dict(
        targets=out, primary_points=report["comparison"]["points"], pixel_guards=guards
    )


def verify(work):
    previous = m.readout.archive(PREVIOUS)["preparations"]
    summary = {}
    for prep in parity.PREPARATIONS:
        reports = m.readout.archive(work / f"check-{prep}.json")["cases"]
        n = previous[prep]["cases"]
        if canonical_hash(reports[:n]) != previous[prep]["reports_sha256"] or [
            r["case"] for r in reports[n:]
        ] != list(CASES):
            raise ValueError(f"{prep} changed an earlier measurement")
        gate = parity.assess(reports, prep)
        if (
            gate != m.readout.archive(work / f"parity-{prep}.json")
            or gate["protocols_to_review"]
        ):
            raise ValueError(
                f"{prep} priority replay disagrees with the frozen protocols"
            )
        summary[prep] = dict(
            cases=len(reports),
            preceding_sha256=canonical_hash(reports[:n]),
            reports_sha256=canonical_hash(reports),
            reference_passing_cases=gate["reference_passing_cases"],
            open_entries=gate["open_targets"],
            verdicts=dict(
                Counter(r["status"] + "/" + r["standard"]["status"] for r in reports)
            ),
            by_scope={
                k: dict(
                    Counter(t["status"] for t in gate["targets"] if t["scope"] == k)
                )
                for k in ("case", "component", "calibration")
            },
        )
    controls = {}
    for n in (12, 34):
        all_rows = scores(n)
        (work / f"signed-controls-{n}.json").write_text(
            json.dumps(all_rows, indent=2, allow_nan=False) + "\n"
        )
        controls[n] = dict(
            all_rows["counts"],
            third_shell={
                e: {k: study.panel_counts(v) for k, v in q.items()}
                for e, q in all_rows["third_shell"].items()
            },
        )
    sources = [
        figure.FILE,
        HERE.parent / "angular_exchange/data/williams1981_counts.csv",
        HERE.parent / "material_channels/data/williams1981_ratios.csv",
        HERE.parent / "prompt_light/data/james1997.csv",
        mixture.HERE / "mixture_pixels.csv",
    ]
    source_hashes = {p.name: digest(p) for p in sources}
    source_hashes["williams98.pdf"] = figure.PDF_SHA256
    source_hashes["fig6-000.png"] = figure.IMAGE_SHA256
    source_hashes["bray1990.pdf"] = "fc1c45558a24bbd266f9aa56caa48c352a567df035b862d4460c26401276e054"
    for p in (
        Path("build/hydrogen-collision-response/williams98.pdf"),
        work / "fig6-000.png",
        work / "bray1990.pdf",
    ):
        if p.exists() and digest(p) != source_hashes[p.name]:
            raise ValueError(f"Different source edition or scan for {p.name}")
    sector_hashes = {}
    for n in (12, 34, 36):
        h = hashlib.sha256()
        for j in range(113):
            h.update(bytes.fromhex(digest(work / f"collision/n{n}-r40/16.5-{j}.json")))
        sector_hashes[n] = h.hexdigest()
    tests = {}
    for name in ("unit.log", "hydrogen-tests.log"):
        log = (work / name).read_text()
        if not log.rstrip().endswith("OK"):
            raise ValueError(f"Unverified test result in {name}")
        tests[name] = int(re.search(r"Ran (\d+) tests", log)[1])
    return dict(
        preparations=summary,
        tests=tests,
        public_input_sha256=source_hashes,
        preceding_collision_archive_sha256=digest(PREVIOUS),
        sectors_at_16_5_sha256=sector_hashes,
        file_sha256={p.name: digest(p) for p in sorted(m.DATA.glob("*.json"))},
        controls=controls,
        independent_16_5=figure_scores(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, default=WORK)
    p.add_argument("--out", type=Path, default=WORK / "replay.json")
    a = p.parse_args()
    a.out.write_text(
        json.dumps(verify(a.work), indent=2, allow_nan=False, ensure_ascii=False) + "\n"
    )
