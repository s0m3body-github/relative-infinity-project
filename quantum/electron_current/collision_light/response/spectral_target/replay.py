"""Reproduce the scores, earlier controls and integrity checks from recorded finite columns."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
from math import fsum
from pathlib import Path
import re

from quantum.electron_current.radiation.plaquette_replay import canonical_hash
from simulator import parity
from .. import mixture
from . import measurements as m, study

WORK = Path("build/hydrogen-spectral-target")
PREVIOUS = Path(
    "gravity/compact_binary/strong_fall/moving_shell/stress/delay/structure/overlap/eclipse/replay.json"
)
ALL = (54.4, 19.6, 100.0, 50.0, 200.0, 55.0, 54.0)
CONFIGS = (
    (6, 40, ALL),
    (7, 40, ALL[:2]),
    (8, 40, ALL),
    (12, 40, ALL),
    (34, 28, ALL[:1]),
    (34, 40, ALL),
    (36, 40, ALL[:2]),
)


def load(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def printed_curves():
    rows = m.rows(19.6, False)
    result = {}
    for curve in ("pecs", "ccc", "wang"):
        counts = Counter()
        for r in rows:
            low, high = [
                mixture.signed_error(r[curve + "_line_" + side], r)
                for side in ("low", "high")
            ]
            counts["centre_inside"] += abs(mixture.signed_error(r[curve], r)) <= 2
            counts["full_vertical_half_width_inside"] += -2 <= low and high <= 2
            counts["overlaps_band"] += low <= 2 and high >= -2
        result[curve] = dict(counts)
    return result


def strength_summary():
    fit = load(m.DATA / "training-envelope.json")
    bounds = load(m.DATA / "strength-bounds.json")
    assert len(bounds["settings"]) == 45 and fit["inputs"] == 25
    crosscheck = 0.0
    for row in bounds["settings"]:
        law = m.result(34, 40, row["energy"])["laws"]
        for k, v in row["predictions"].items():
            crosscheck = max(
                crosscheck, abs(v - law[k]["low"][str(row["angle"])]["excitation"])
            )
    assert crosscheck < 1e-8
    return dict(
        settings=len(bounds["settings"]),
        strength_range=bounds["strength_range"],
        calibrated_and_zero_strength_direct_difference=crosscheck,
        training_enclosures={k: v["outer_strengths"] for k, v in fit["boxes"].items()},
        calibration_sensitivity={
            name: dict(Counter(r["status"] for r in scores))
            for name, scores in bounds["calibrated_fit_sensitivity"].items()
        },
        original_pair=bounds["groups"]["original_pair"],
        reference_passing=bounds["groups"]["all_reference_passing"],
    )


def run_summary():
    panels = {}
    errors = {}
    for n, r, energies in CONFIGS:
        label = f"n{n}-r{r}"
        panels[label] = {}
        for e in energies:
            result = m.result(n, r, e)
            if result["sectors"] != 113:
                raise ValueError(f"Incomplete angular range for {label} at {e}")
            key = f"{label}-{e}"
            errors[key] = {}
            for mode, q in result["laws"].items():
                error = dict(flux=q["flux_error"], low_state=q["low_state_crosscheck"])
                if q["angles"]:
                    obs = m.rows(e, False)
                    error["angular_112_vs_96"] = max(
                        abs(
                            q["angles"][str(a["angle_deg"])][a["orbital"]]
                            - q["angles96"][str(a["angle_deg"])][a["orbital"]]
                        )
                        for a in obs
                    )
                    error["n3_integral_224_vs_144"] = max(
                        abs(q["totals"]["224"][k] - q["totals"]["144"][k])
                        for k in ("3s", "3p", "3d")
                    )
                    error["partial_wave_accounting"] = max(
                        abs(
                            fsum(w["partial_waves"] + [w["unresolved_direct"]])
                            - q["totals"]["224"][k]
                        )
                        for k, w in q["by_J"].items()
                    )
                    if "light" in q:
                        error["magnetic_512_vs_full_224"] = max(
                            abs(w - q["totals"]["224"][k])
                            for k, w in q["light"]["integrated"].items()
                        )
                    p, tot = (
                        m.panel(e, t, mode, count=n, radius=r) for t in (False, True)
                    )
                    panels[label].setdefault(str(e), {})[mode] = dict(
                        angular=p["metrics"], integrated=tot["metrics"]
                    )
                errors[key][mode] = error
    controls = {}
    for n, mode in [
        (n, k) for n in (6, 8, 12, 34) for k in ("raw", "transfer", "calibrated")
    ] + [(34, "uniform")]:
        result = study.controls(n, mode)
        controls[f"n{n}-{mode}"] = dict(
            counts=result["counts"],
            molecular={
                name: sum(
                    r["candidate_inside"]
                    for r in result["molecular_reductions"]
                    if r["calibration"] == name
                )
                for name in ("present", "lloyd", "external")
            },
            training_two=sum(abs(r["signed_bars"]) <= 2 for r in result["training"]),
        )
    fit = load(m.DATA / "fit34-r40.json")
    training = []
    for mode, key in (("calibrated", "coulomb"), ("uniform", "uniform")):
        row = fit[key]
        q = m.result(34, 40, 100)["laws"][mode]
        values = [
            q["low"][str(r["angle_deg"])]["excitation"] for r in mixture.measurements()
        ]
        error = max(
            abs(a - b) for a, b in zip(values, row["fitted_predictions"], strict=True)
        )
        score = fsum(
            mixture.signed_error(v, r) ** 2
            for v, r in zip(values, mixture.measurements(), strict=True)
        )
        if error > 1e-8 or abs(score - row["summed_squared_bars"]) > 1e-8:
            raise ValueError(
                "The direct collision and training-curve reconstruction disagree"
            )
        training.append(
            dict(
                law=key,
                strength=row["joint"],
                direct_error=error,
                objective=score,
                angles=len(values),
            )
        )
    return dict(
        panels=panels,
        numerical_checks=errors,
        controls=controls,
        training=training,
        printed_19eV_curves=printed_curves(),
        reciprocal_strengths=strength_summary(),
        joint_scales={
            k: study.joined_scale(34, 40, k)
            for k in ("raw", "transfer", "calibrated", "uniform")
        },
    )


def verify(work):
    previous = load(PREVIOUS)["preparations"]
    summary = run_summary()
    ledger = list(csv.DictReader(Path("simulator/measurement-results.csv").open()))
    reports = {}
    original_count = 244
    for prep in parity.PREPARATIONS:
        cases = load(work / f"check-{prep}.json")["cases"]
        old = load(Path("build/eclipse-shape") / f"check-{prep}.json")["cases"]
        assert (
            cases[:original_count] == old
            and canonical_hash(old) == previous[prep]["reports_sha256"]
        )
        assert [r["case"] for r in cases[original_count:]] == list(m.CASES)
        gate = load(work / f"parity-{prep}.json")
        assert gate == parity.assess(cases, prep) and not gate["protocols_to_review"]
        assert len((work / f"check-{prep}.table").read_text().splitlines()) >= len(
            cases
        )
        assert not {t["status"] for t in gate["targets"]} - {
            "pass",
            "replayed",
            "open",
            "unscored",
        }
        for r, line in zip(
            cases, (r for r in ledger if r["preparation"] == prep), strict=True
        ):
            assert (r["case"], r["status"], r["standard"]["status"]) == (
                line["case"],
                line["hajduch_verdict"],
                line["reference_verdict"],
            )
        reports[prep] = dict(
            cases=len(cases),
            preceding_sha256=canonical_hash(old),
            reports_sha256=canonical_hash(cases),
            reference_passing_cases=gate["reference_passing_cases"],
            open_entries=gate["open_targets"],
            by_scope={
                k: dict(
                    sorted(
                        Counter(
                            t["status"] for t in gate["targets"] if t["scope"] == k
                        ).items()
                    )
                )
                for k in ("case", "component", "calibration")
            },
            verdicts=dict(
                sorted(
                    Counter(
                        r["status"] + "/" + r["standard"]["status"] for r in cases
                    ).items()
                )
            ),
        )
    workfiles = {}
    for n, r, es in CONFIGS:
        for e in es:
            h = sha256()
            for J in range(113):
                h.update(bytes.fromhex(digest(work / f"n{n}-r{r}" / f"{e}-{J}.json")))
            workfiles[f"n{n}-r{r}-{e}"] = h.hexdigest()
    thread_result = None
    thread_file = work / "thread-check/n34-r40/54.4-1.json"
    if thread_file.exists():
        original, repeated = (
            load(p) for p in (work / "n34-r40/54.4-1.json", thread_file)
        )
        assert original["coupling"] == repeated["coupling"]
        differences = []
        for a, b in zip(original["open"], repeated["open"], strict=True):
            assert a[:2] == b[:2]
            differences.extend(
                abs(complex(*u) - complex(*v))
                for u, v in zip(a[2:4], b[2:4], strict=True)
            )
        assert max(differences) < 1e-11
        thread_result = dict(
            states=34,
            energy=54.4,
            J=1,
            open_channels=len(original["open"]),
            maximum_complex_amplitude_difference=max(differences),
        )
    package = {p.name: digest(p) for p in sorted(m.DATA.glob("*.json"))}
    sources = {
        str(p.relative_to(m.HERE)): digest(p)
        for p in [m.HERE / "williams19-angular.csv", m.HERE / "williams19-totals.csv"]
    }
    for p in [
        Path("build/hydrogen-material-channels/williams2006-n3.pdf"),
        Path("build/hydrogen-collision-response/williams1981.pdf"),
        Path("build/hydrogen-collision-response/lower1987.pdf"),
        Path("build/hydrogen-collision-response/mixture99.pdf"),
        Path("build/hydrogen-prompt-light/james-preprint-27634.pdf"),
        Path("build/hydrogen-prompt-light/james-preprint-21875.pdf"),
        work / "stone2002.pdf",
    ]:
        sources[p.name] = digest(p)
    tests = {}
    for fn in ("unit.log", "targeted-final.log"):
        t = (work / fn).read_text()
        assert t.rstrip().endswith("OK")
        tests[fn] = int(re.search(r"Ran (\d+) tests", t).group(1))
    return dict(
        preparations=reports,
        tests=tests,
        collision_sectors_per_energy=113,
        independent_thread_replay=thread_result,
        sector_sha256_by_angular_order=workfiles,
        public_input_sha256=sources,
        detector_files_sha256=package,
        summaries=summary,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--audit",
        action="store_true",
        help="Verify all preceding reports and both preparation replays",
    )
    p.add_argument("--work", type=Path, default=WORK)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    output = verify(a.work) if a.audit else run_summary()
    serialized = (
        json.dumps(output, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )
    if a.out:
        a.out.write_text(serialized)
    else:
        print(serialized, end="")
