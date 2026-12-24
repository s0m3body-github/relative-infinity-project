"""Verify archived and two-host hydrogen waves, then replay the frozen tests."""

import argparse
import json
from pathlib import Path

import numpy as np

from quantum.electron_current.collision_light import readout
from . import g_return as orbit
from .data import save, sha
from .interior_detector import encode
from .parallel_reductions import verified_steps
from .phase_memory import HELD, PhaseBeam, evaluate, grid
from .return_bounds import forms, maximum
from .satellite_hydrogen import packet
from .withheld_wave import INPUTS

WORK = Path("build/brain-compute/g-return/d12")
NODES = ("brain-d1", "brain-d2")
LAWS = ("constant-phase", "transit-phase", "causal-pole")


def archived(results=Path("build/brain-compute/results")):
    """Reconstruct the original 26 parents without relying on a running scheduler."""
    root = Path("repo/continuity")
    runs = json.loads((root / "hydrogen-backward-ladder-runs.json").read_bytes())[
        "brain"
    ]
    hashes = json.loads((root / "hydrogen-g-return-runs.json").read_bytes())[
        "archived_input_evidence_sha256"
    ]
    low, high = {}, []
    for key, job in runs["jobs"].items():
        if job not in hashes:
            continue
        path = results / (job + ".json")
        if sha(path) != hashes[job]:
            raise ValueError(f"Different frozen evidence for {key}")
        d = json.loads(path.read_bytes())
        r = d["run"]
        if (
            r["id"] != job
            or r["revision"] != runs["revision"]
            or r["status"] != "completed"
            or not verified_steps(r, d["receipts"])
        ):
            raise ValueError(f"Unverified archive job {key}")
        if "ladder-high.json" in d["files"]:
            high.append(d["files"]["ladder-high.json"]["data"])
        else:
            record = d["files"]["ladder-low.json"]["data"]
            low[record["energy"], record["j"], record["model"]] = record
    expected = {(e, j, m) for e in (50.0, HELD) for j in range(3) for m in ("34", "g2")}
    if set(low) != expected or len(high) != 14:
        raise ValueError("Incomplete independent archive")
    orbit.high_columns(high, HELD)
    return low, high


def archive_packet():
    low, high = archived()
    partials = orbit.high_columns(high, HELD)
    for j in range(3):
        partials[str(j)] = {"columns": low[HELD, j, "g2"]["base"]}
    return dict(
        settings={"lmax": 112},
        target=low[HELD, 0, "g2"]["target"],
        partials={str(HELD): partials},
    )


def detector(run, rows, model="g2", energy=HELD):
    angles = sorted({r["angle"] for r in rows})
    table = [readout.amplitudes(run, energy, a) for a in angles]
    return dict(
        model=model,
        energy=energy,
        rows=rows,
        angles=angles,
        sectors=[],
        speed=[[s for s, _ in row] for row in table],
        base=encode(np.array([[z for _, z in row] for row in table])),
    )


def envelopes(basis, radius=1.5):
    """Include every complex return factor in the disk, regardless of energy law."""
    speed, base, delta = basis
    operators = forms(speed, np.stack((base, delta), axis=-1))
    result = {}
    for key in ("excitation", "two_s", "two_p"):
        q = operators[key][0]
        result[key] = [-maximum(-q, radius), maximum(q, radius)]
    s, p = result["two_s"], result["two_p"]
    if p[0] > 0:
        result["s_over_p"] = [s[0] / p[1], s[1] / p[0]]
    return result


def collect(work):
    old, older_high = archived()
    low, high, receipts = {}, {HELD: older_high}, {}
    required = {f"{e:g}-j{j}" for e in orbit.ENERGIES for j in range(3)}
    required.update(
        f"{e:g}-b{b}"
        for e in orbit.ENERGIES
        if e != HELD
        for b in range(len(orbit.GROUPS))
    )
    for node in NODES:
        for marker in sorted((work / node).glob("*/done.json")):
            name = marker.parent.name
            done = json.loads(marker.read_bytes())
            if name in receipts or name not in required or done["host"] != node:
                raise ValueError(f"Unexpected or duplicate receipt {name}")
            e, suffix = name.split("-")
            is_low = suffix[0] == "j"
            filename = "g-return-low.json" if is_low else "ladder-high.json"
            expected = (
                ["rip_queue.g_return", "low"]
                if is_low
                else ["rip_queue.backward_ladder", "high", "g2"]
            )
            path = marker.parent / "evidence" / filename
            if (
                done["args"] != expected + [e, suffix[1:]]
                or sha(path) != done["sha256"]
            ):
                raise ValueError(f"Failed verification of {name}")
            record = json.loads(path.read_bytes())
            if record["energy"] != float(e) or record[
                "j" if is_low else "block"
            ] != int(suffix[1:]):
                raise ValueError(f"Mismatched sector in {name}")
            receipts[name] = done
            if is_low:
                low[float(e), int(suffix[1:])] = record
            else:
                high.setdefault(float(e), []).append(record)
    if set(receipts) != required:
        raise ValueError(f"Missing receipts {sorted(required - set(receipts))}")
    for e, blocks in high.items():
        orbit.high_columns(blocks, e)
    defects, flux, replay = [], [], []
    for (e, j), r in low.items():
        if len(r["checks"]) != 2 or r["strengths"] != low[HELD, 0]["strengths"]:
            raise ValueError("Different incident calibration or missing spin check")
        defects.extend(c["relative_defect"] for c in r["checks"])
        for model in ("34", "g2"):
            for label in ("coulomb", "hundred", "old-constant"):
                new = r["models"][model][label]
                flux.extend(new["flux_defect"])
                if label == "hundred" or (e, j, model) not in old:
                    continue
                src = old[e, j, model]
                prior = (
                    src["base"]
                    if label == "coulomb"
                    else src["checks"]["constant"]["columns"]
                )
                for a, b in zip(new["columns"], prior, strict=True):
                    if a[:2] != b[:2]:
                        raise ValueError("Different detector exit")
                    replay.extend(abs(complex(*a[i]) - complex(*b[i])) for i in (2, 3))
    for blocks in high.values():
        for block in blocks:
            for sector in block["sectors"].values():
                flux.extend(sector["flux_defect"])
    if any(
        not np.all(np.isfinite(v)) or max(v) > limit
        for v, limit in ((defects, 1e-7), (flux, 2e-6), (replay, 1e-7))
    ):
        raise ArithmeticError("Native replay, flux or eliminated-channel check failed")
    return (
        low,
        high,
        dict(
            receipts=receipts,
            max_flux_defect=max(flux),
            max_elimination_defect=max(defects),
            max_column_change=max(replay),
        ),
    )


def replay(work):
    low, high, checks = collect(work)
    rows = {e: packet("34", e, INPUTS)["rows"] for e in orbit.ENERGIES}
    out = dict(checks=checks, measurements=rows, native={}, phases={}, envelopes={})
    for energy in orbit.ENERGIES:
        blend = orbit.anchors(energy)
        nearest = min(blend, key=lambda x: abs(x[0] - energy))[0]
        donors = {"from-nearest": [(nearest, 1.0)]}
        if len(blend) > 1:
            donors["interpolated"] = blend
        out["native"][energy] = orbit.compare(
            low, high[energy], energy, donors, rows[energy]
        )
    for label in ("hundred", "old-constant"):
        beams = {e: PhaseBeam(low, high, label, e, rows[e]) for e in orbit.ENERGIES}
        out["envelopes"][label] = {
            a: envelopes(beams[HELD].basis[a]) for a in (10, 140)
        }
        out["phases"][label] = {}
        for law in LAWS:
            trials = [
                t
                for shard in range(1 if law == "constant-phase" else 4)
                for t in grid(law, shard)
            ]
            out["phases"][label][law] = evaluate(beams, law, trials)
    save(work / "five-energies.json", orbit.jsonable(out))


def extended_beams(work):
    """Apply the profiles fixed before the new g2 beam blocks were available."""
    from .exit_phase import rotate, sine_profiles

    transfer = json.loads((work / "transfer.json").read_bytes())
    low, high, _ = collect(work)
    fits = {
        "two-beam": transfer["phases"]["hold-backward"]["best"],
        "three-beam": transfer["low"]["hold-backward"]["best"],
        "other-beams": transfer["other"]["other-beams"]["best"],
        "reduced-post": transfer["reduced"]["post_selected"],
    }
    results = {}
    for energy in orbit.ENERGIES:
        rows = packet("34", energy, INPUTS)["rows"]
        parts = orbit.high_columns(high[energy], energy)
        for j in range(3):
            parts[str(j)] = {
                "columns": low[energy, j]["models"]["g2"]["coulomb"]["columns"]
            }
        run = dict(
            settings={"lmax": 112},
            target=low[energy, 0]["target"],
            partials={str(energy): parts},
        )
        results[energy] = {}
        for key, fit in fits.items():
            names = [
                (j, a, ell, s)
                for j in range(fit["last"] + 1)
                for a, ell, *_ in parts[str(j)]["columns"]
                if a in (1, 2)
                for s in (0, 1)
            ]
            phases = sine_profiles(
                names, fit["family"], fit["last"], fit["order"], energy, fit["law"]
            ) @ np.array(fit["coefficients"])
            wave = rotate(run, energy, names, phases)
            angles, y = orbit.values(wave, energy, rows)
            result = orbit.score(y, rows, list(range(len(rows))))
            if energy == HELD:
                # This time the base is the independent elimination, not the archive.
                prior = {
                    "two-beam": transfer["phases"]["hold-backward"],
                    "three-beam": transfer["low"]["hold-backward"],
                    "other-beams": transfer["other"]["other-beams"],
                    "reduced-post": transfer["reduced"],
                }[key]
                np.testing.assert_allclose(
                    y, prior["direct"]["g2-54.4"]["predictions"], rtol=0, atol=1e-7
                )
                result["raw_polarimeter"] = orbit.polarimeter(wave)
                result["at_140"] = angles[140]
            results[energy][key] = result
    save(work / "extended-beams.json", orbit.jsonable(results))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--profiles", action="store_true")
    args = parser.parse_args()
    replay(args.work)
    if args.profiles:
        extended_beams(args.work)
