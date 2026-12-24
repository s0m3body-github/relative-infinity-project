"""Rebuild signed collision panels using the hashed Brain detector and calibration receipts."""

import json
from pathlib import Path

from rip_queue.client import Client
from rip_queue.data import sha, save
from ..angular_exchange import primary
from ..pair_contact import figure
from ..separated_pair import controls, phase
from . import band_phase, measurements, spin

INDEX = Path("repo/continuity/brain-parity-experiments.json")
OUT = Path("build/brain-compute/coupled-panels")


def packet(receipt):
    path = OUT.parent / "results" / (receipt["id"] + ".json")
    if not path.exists():
        Client().fetch(receipt["id"])
    if sha(path) != receipt["packet_sha256"]:
        raise ValueError(f"Evidence checksum mismatch: {path.name}")
    doc = json.loads(path.read_bytes())
    if doc["run"]["id"] != receipt["id"] or doc["run"]["status"] != "completed":
        raise ValueError("Incomplete or mismatched attempt")
    return doc


def coverage(old, new):
    changes = {"gained": [], "lost": []}
    for panel, rows in old["rows"].items():
        for before, after in zip(rows, new["rows"][panel], strict=True):
            if any(
                before[k] != after[k]
                for k in ("setting", "observed", "lower", "upper", "standard", "widths")
            ):
                raise ValueError(f"Different protocol in {panel}")
            if abs(after["standard_bars"]) > after["widths"]:
                continue
            flags = [abs(p["finite_bars"]) <= p["widths"] for p in (before, after)]
            if flags[0] != flags[1]:
                changes["gained" if flags[1] else "lost"].append(
                    dict(
                        panel=panel,
                        setting=after["setting"],
                        before_bars=before["finite_bars"],
                        after_bars=after["finite_bars"],
                        standard_bars=after["standard_bars"],
                    )
                )
    return changes


def analyse():
    index = json.loads(INDEX.read_bytes())
    results = {}
    for entry in index["detectors"]:
        r = packet(entry)["files"]["detectors.json"]["data"]
        target = r["states"]
        energy = r.get("energy", r.get("energy_eV"))
        key = (target, energy, entry["resolution"])
        if key in results or entry["group"] != f"n{target}-e{energy:g}":
            raise ValueError("Mismatched or duplicated detector group")
        results[key] = r
    if len(results) != 47:
        raise ValueError(
            "Expected 41 energy and target pairs plus six refinement controls"
        )
    sums = next(r for r in primary.points("summed") if r.angle == 100)
    ratio, ratio_width, ratio_reference = band_phase.ratio_rows()[100]
    twenty = next(
        r
        for r in primary.points("orbitals")
        if r.angle == 20 and r.channel == "two_s" and "method 2" in r.label.lower()
    )
    anchors = []
    for (n, e, res), run in results.items():
        if e != 54.4:
            continue
        low = run["laws"]["distorted"]["low"]
        specs = [
            (
                "100_sum",
                low["100"]["excitation"],
                sums.observed,
                sums.two_sd,
                sums.reference,
            ),
            (
                "100_ratio",
                low["100"]["two_s"] / low["100"]["two_p"],
                ratio,
                ratio_width,
                ratio_reference,
            ),
            (
                "20_2s_method2",
                low["20"]["two_s"],
                twenty.observed,
                twenty.two_sd,
                twenty.reference,
            ),
        ]
        anchors.append(
            dict(
                orbitals=n,
                resolution=res,
                readings={
                    key: dict(
                        value=v,
                        observed=y,
                        printed_two_sd=w,
                        standard=s,
                        residual=v - y,
                        standard_residual=s - y,
                    )
                    for key, v, y, w, s in specs
                },
                independent_spin_100=run["independent_spin_strengths"],
            )
        )
    summary = {"williams": anchors, "targets": {}}
    for n in (12, 34, 36):

        def lookup(n, radius, e):
            if radius != 40:
                raise ValueError("Unexpected target support")
            return results[n, e, "primary"]

        target_report = {}
        for mode in ("distorted", "transferred"):

            def phases(n):
                return phase.measured_panel(
                    "coupled-exit-phase", lookup(n, 40, 16.5)["laws"][mode]["low"]
                )

            panel = controls.shell(n, mode=mode, lookup=lookup, phase_report=phases)
            full_phase = phases(n)
            panel["signed_phases_both_curves"] = full_phase["comparison"]["points"]
            for row, original in zip(
                panel["rows"]["fig6"], figure.readings(), strict=True
            ):
                row.update(
                    scholz=original["scholz"],
                    scholz_range=original["scholz_range"],
                    wang_range=original["wang_range"],
                )
            previous = controls.shell(
                n,
                mode="distorted",
                lookup=measurements.result,
                phase_report=lambda count: measurements.phase(count, "distorted"),
            )
            changes = coverage(previous, panel)
            panel["reference_passing_transitions_from_diagonal"] = changes
            fletcher = []
            for row in measurements.ion_rows():
                rates = lookup(n, 40, row["energy_eV"])["laws"][mode]["finite"]
                v = rates["asymmetry"]
                residual = v - row["combined"]
                fletcher.append(
                    dict(
                        **row,
                        **rates,
                        reversed_residual=v - row["rev"],
                        reversed_bars=(v - row["rev"]) / row["rev_error"],
                        combined_residual=residual,
                        combined_bars=residual
                        / row["combined_plus" if residual >= 0 else "combined_minus"],
                        reference_reversed_residual=row["cco"] - row["rev"],
                        reference_combined_residual=row["cco"] - row["combined"],
                    )
                )
            panel["fletcher"] = fletcher
            if n == 34:
                rates = [
                    lookup(n, 40, e)["laws"][mode]["finite"] for e in (55.4, 57, 58.6)
                ]
                weights = (0.25, 0.5, 0.25)
                yields = [
                    sum(w * r[s] for w, r in zip(weights, rates, strict=True))
                    for s in ("singlet", "triplet")
                ]
                panel["three_point_beam"] = dict(
                    energies=[55.4, 57, 58.6],
                    weights=weights,
                    yields=rates,
                    example=spin.asymmetry(*yields),
                    positive_mixture_range=[
                        f(r["asymmetry"] for r in rates) for f in (min, max)
                    ],
                )
            save(OUT / f"n{n}-{mode}.json", panel)
            target_report[mode] = dict(
                counts=panel["counts"],
                training_objective=sum(
                    r["signed_bars"] ** 2 for r in panel["training"]
                ),
                fletcher=[r["asymmetry"] for r in fletcher],
                fletcher_within_two=sum(abs(r["reversed_bars"]) <= 2 for r in fletcher),
                gained=len(changes["gained"]),
                lost=len(changes["lost"]),
            )
        summary["targets"][n] = target_report
    for entry in index["optical"]:
        result = packet(entry)["files"]["optical-calibration.json"]["data"]
        summary["targets"][result["orbitals"]]["optical_envelope"] = result[
            "enclosures"
        ]
    save(OUT / "summary.json", summary)
    return summary


if __name__ == "__main__":
    analyse()
