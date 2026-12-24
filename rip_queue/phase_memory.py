"""Select a stationary orbital return on four beams before forecasting 54.4 eV."""

from math import pi, sqrt
import sys

import numpy as np

from quantum.electron_current.collision_light import readout
from .backward_comparison import intervals
from .g_return import (
    ENERGIES,
    TAIL,
    anchors,
    high_columns,
    jsonable,
    polarimeter,
    score,
    values,
)
from .interior_detector import observables
from .parallel_reductions import parents
from .satellite_hydrogen import packet
from .science import dataset, evidence, verdict
from .withheld_wave import INPUTS

HELD = 54.4


def phase_factor(law, energy, rho, phase, slope):
    x = sqrt(HELD / energy) - 1
    if law == "constant-phase":
        return rho * np.exp(1j * phase)
    if law == "transit-phase":
        return rho * np.exp(1j * (phase + slope * x))
    if law == "causal-pole":
        return rho / (1 + 1j * slope * x)
    raise ValueError(law)


def phase_columns(base, donors, factor):
    if any(
        len(small) != len(base) or len(large) != len(base) for _, small, large in donors
    ):
        raise ValueError("Incomplete low-wave transfer")
    columns = []
    for row_index, row in enumerate(base):
        a, ell = row[:2]
        amplitude = np.array([complex(*row[2]), complex(*row[3])])
        for weight, small, large in donors:
            if small[row_index][:2] != [a, ell] or large[row_index][:2] != [a, ell]:
                raise ValueError("Mismatched donor columns")
            small_amplitude = np.array(
                [complex(*small[row_index][2]), complex(*small[row_index][3])]
            )
            large_amplitude = np.array(
                [complex(*large[row_index][2]), complex(*large[row_index][3])]
            )
            amplitude += weight * factor * (large_amplitude - small_amplitude)
        columns.append(
            [
                a,
                ell,
                [amplitude[0].real, amplitude[0].imag],
                [amplitude[1].real, amplitude[1].imag],
                row[4],
            ]
        )
    return columns


def parent_data():
    bundles, hashes = parents(
        ("hydrogen-g-return-low", *TAIL),
        revision_group=lambda parameters: (
            "old-tail"
            if "block" in parameters and float(parameters["energy"]) in (50.0, 54.4)
            else "new"
        ),
    )
    low, high = {}, {}
    for parameters, files in bundles:
        if "g-return-low.json" in files:
            record = files["g-return-low.json"]
            low[(record["energy"], record["j"])] = record
        elif "ladder-high.json" in files:
            record = files["ladder-high.json"]
            high.setdefault(record["energy"], []).append(record)
    required = {(energy, j) for energy in ENERGIES for j in range(3)}
    if set(low) != required:
        raise ValueError("Missing low-wave records")
    if any(not high.get(energy) for energy in ENERGIES):
        raise ValueError("Missing higher-wave records")
    return low, high, hashes


def reference_mask(rows):
    lo, hi = intervals(rows)
    reference = np.array(
        [np.nan if row.get("reference") is None else row["reference"] for row in rows]
    )
    return (lo <= reference) & (reference <= hi)


class PhaseBeam:
    """The detected amplitude, including the Born tail, is affine in the return."""

    def __init__(self, low, high, label, energy, rows):
        self.energy, self.rows = energy, rows
        self.target = low[energy, 0]["target"]
        self.higher = high_columns(high[energy], energy)
        self.lower = []
        for j in range(3):
            base = low[energy, j]["models"]["34"][label]["columns"]
            donors = []
            for source, weight in anchors(energy):
                record = low[source, j]["models"]
                donors.append(
                    (
                        weight,
                        record["34"][label]["columns"],
                        record["g2"][label]["columns"],
                    )
                )
            self.lower.append((base, donors))
        self.angles = sorted({r["angle"] for r in rows})
        self.basis = {}
        zero, unit = self.packet(0), self.packet(1)
        for angle in self.angles:
            speeds, base = zip(*readout.amplitudes(zero, energy, angle), strict=True)
            _, full = zip(*readout.amplitudes(unit, energy, angle), strict=True)
            self.basis[angle] = (
                np.array(speeds),
                np.array(base),
                np.subtract(full, base),
            )

    def packet(self, factor):
        partials = dict(self.higher)
        for j, (base, donors) in enumerate(self.lower):
            partials[str(j)] = {"columns": phase_columns(base, donors, factor)}
        return dict(
            settings={"lmax": 112},
            target=self.target,
            partials={str(float(self.energy)): partials},
        )

    def predict(self, factors):
        z = np.atleast_1d(factors)[:, None, None]
        by_angle = {
            angle: observables(base + z * delta, speed)
            for angle, (speed, base, delta) in self.basis.items()
        }
        y = np.column_stack([by_angle[r["angle"]][r["channel"]] for r in self.rows])
        if not np.all(np.isfinite(y)):
            raise ArithmeticError("Nonfinite phase return")
        return y

    def replay(self, factor, raw=False):
        run = self.packet(factor)
        by_angle, y = values(run, self.energy, self.rows)
        result = score(y, self.rows, list(range(len(self.rows))))
        result["at_140"] = by_angle.get(140)
        if raw:
            if self.energy != HELD:
                raise ValueError("Raw polarimeter requires 54.4 eV")
            result["raw_polarimeter"] = polarimeter(run)
        defect = float(max(abs(self.predict([factor])[0] - y) / (1 + abs(y))))
        if defect > 1e-10:
            raise ArithmeticError("Affine detector disagrees with direct wave sum")
        result["replay_defect"] = defect
        return result


def grid(law, shard):
    """Retain the original grid and add exact null and unit controls once."""
    fixed = law == "constant-phase"
    shards = 1 if fixed else 4
    if (
        law not in ("constant-phase", "transit-phase", "causal-pole")
        or not 0 <= shard < shards
    ):
        raise ValueError("Unexpected law or shard")
    radii = np.union1d(np.linspace(0, 1.5, 16 if fixed else 8), [1.0])
    phases = np.union1d(
        np.linspace(-pi, pi, 65 if fixed else 17, endpoint=False), [0.0]
    )
    if law == "causal-pole":
        phases = [0.0]
    slopes = [0.0] if fixed else np.linspace(-4, 4, 17)
    trials = [(0.0, 0.0, 0.0)]
    trials.extend(
        (rho, phase, slope) for rho in radii[1:] for phase in phases for slope in slopes
    )
    return trials[shard::shards]


def rank(beams, law, trials):
    """Score only reference-passing rows. No held detector is used here."""
    rho, phase, slope = np.array(trials).T
    residuals = []
    for energy in ENERGIES:
        if energy == HELD:
            continue
        beam = beams[energy]
        y = beam.predict(phase_factor(law, energy, rho, phase, slope))
        lo, hi = intervals(beam.rows)
        obs = np.array([r["data"]["observed"] for r in beam.rows])
        signed = (y - obs) / np.where(y >= obs, hi - obs, obs - lo)
        residuals.append(signed[:, reference_mask(beam.rows)])
    training = np.hstack(residuals)
    items = [
        dict(
            rho=r,
            phase=p,
            slope=s,
            training_max=float(max(abs(x))),
            training_rms=float(np.sqrt(np.mean(x**2))),
            training_pass=int(np.sum(abs(x) <= 1)),
            training_total=len(x),
        )
        for (r, p, s), x in zip(trials, training, strict=True)
    ]
    return sorted(
        items,
        key=lambda x: (
            x["training_max"],
            x["training_rms"],
            x["rho"],
            x["phase"],
            x["slope"],
        ),
    )


def evaluate(beams, law, trials):
    ranked = rank(beams, law, trials)
    finalists = ranked[:20]
    held = beams[HELD]
    for i, item in enumerate(finalists):
        factor = phase_factor(law, HELD, item["rho"], item["phase"], item["slope"])
        result = held.replay(factor, raw=(i == 0))
        item["held_at_140"] = result.pop("at_140")
        item["forecast"] = result
    best = finalists[0]
    training = {}
    for energy in ENERGIES:
        if energy != HELD:
            factor = phase_factor(
                law, energy, best["rho"], best["phase"], best["slope"]
            )
            training[energy] = beams[energy].replay(factor)
    return dict(
        law=law,
        candidates=len(trials),
        eligible=sum(x["training_max"] <= 1 for x in ranked),
        best=best,
        finalists=finalists,
        training=training,
    )


def run(law, label, shard):
    low, high, hashes = parent_data()
    root = dataset("hydrogen-detectors") / INPUTS
    beams = {
        e: PhaseBeam(low, high, label, e, packet("34", e, root)["rows"])
        for e in ENERGIES
    }
    return dict(
        label=label,
        shard=shard,
        inputs=hashes,
        **evaluate(beams, law, grid(law, shard))
    )


if __name__ == "__main__":
    result = run(sys.argv[1], sys.argv[2], int(sys.argv[3]))
    evidence("phase-memory", jsonable(result))
    verdict("diagnostic")
