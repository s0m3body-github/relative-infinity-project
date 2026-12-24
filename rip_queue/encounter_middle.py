"""Perturb the next three angular waves of the protected hydrogen encounter."""

from math import fsum, radians
import sys
import numpy as np
from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.distorted_return import (
    backward_exchange as law,
)
from .backward_comparison import intervals, signed
from .backward_exchange import RATIOS
from .encounter_fractions import PANELS
from .parallel_reductions import parents
from .science import evidence, verdict
from .spin_energy import prepared_packet
from .spin_transfer import detector
from .target_response import WAVES, collision_packet


def joint_counts(bare, active, channel, fraction, weights=None):
    if weights is None:
        weights = [1 / len(active)] * len(active)
    if not 0 <= fraction <= 1 or min(weights) < 0 or abs(fsum(weights) - 1) > 1e-12:
        raise ValueError("Invalid collision probabilities")
    pairs = [
        (1 - fraction, bare),
        *((fraction * p, s) for p, s in zip(weights, active, strict=True)),
    ]
    den = [s["two_p"] if channel in RATIOS else 1.0 for _, s in pairs]
    return (
        fsum(w * s[channel] * d for (w, s), d in zip(pairs, den)),
        fsum(w * d for (w, _), d in zip(pairs, den)),
    )


def joint_reading(bare, active, channel, fraction, weights=None):
    n, d = joint_counts(bare, active, channel, fraction, weights)
    return n / d


def study(atom, energy, elastic_p=False, mixture=False, coherent=False):
    recipes = (
        "hydrogen-encounter-threshold",
        "hydrogen-encounter-fractions",
        "hydrogen-backward-direction",
        *WAVES,
    )

    def group(p):
        return (
            "wave"
            if "block" in p
            else "direction" if "atom" in p else "gate" if "kind" in p else "data"
        )

    packets, hashes = parents(recipes, revision_group=group)
    info = {k: v for p, f in packets if "block" not in p for k, v in f.items()}
    if (
        not {"d5cb1bc00fbe433a8fbd6223e6d3e335", "ed254364ab2a4f35b7568d22329f80e4"}
        <= hashes.keys()
    ):
        raise ValueError("Wrong detector or threshold experiment")
    origins = info["encounter-fractions.json"]
    direction = info["opposite-exchange.json"]
    if (atom, energy) != (direction["model"], direction["energy"]) or not any(
        i in origins["inputs"] and origins["inputs"][i] == h for i, h in hashes.items()
    ):
        raise ValueError("Changed directional calibration")
    key = f"{atom}@{energy:g}"
    panel = origins["panels"][key]
    rows = panel["rows"]
    (gate,) = [
        t
        for t in info["encounter-threshold.json"]["trials"]
        if t["donor"] == "singlet-ground"
        and t["radius"] == 1.5
        and t["sign"] == -1
        and t["protected"] == [246, 246]
    ]
    g = gate["fractions"][f"{energy:g}"]
    selected = panel["donors"]["singlet-ground"]
    low = selected["degrees"]
    w = selected["mark_probability"]
    coords = direction["marked_means"]
    means = [complex(x, y) for x, y in zip(coords[::2], coords[1::2], strict=True)]
    incident = [(p, f) for p, f in packets if "block" in p]
    if atom in ("34", "36"):
        if incident:
            raise ValueError("Unexpected enlarged target waves")
        packet, _, flux = prepared_packet(int(atom), energy)
    else:
        if energy != 54.4:
            raise ValueError("Missing enlarged target energy")
        packet, flux, _ = collision_packet(atom, (incident, {}))
    if flux > 2e-6:
        raise ArithmeticError("Unbalanced source flux")
    angles = sorted({r["angle"] for r in rows})
    spins = lambda wave: np.array([s for _, s in wave])

    def pieces(p, a):
        return [readout.amplitudes(p, energy, a, lmax=j) for j in (4, 16, 112)]

    base = {a: pieces(packet, a) for a in angles}
    bare = {a: detector(ws, [1, 1], True) for a, ws in base.items()}
    low_packets = [
        law.rotated_packet(
            packet, energy, "singlet-ground", "J0-1", s * radians(low), reverse_odd=True
        )[0]
        for s in (-1, 1)
    ]
    plans = [("zero", "singlet-ground", False, 0.0)]
    donors = (
        ("singlet-elastic-p", "elastic-p")
        if elastic_p
        else ("singlet-ground", "dipole")
    )
    if mixture:
        donors = ("singlet-ground", "dipole", "singlet-elastic-p", "elastic-p")
    for donor in donors:
        for reverse in (False, True):
            for amplitude in (-abs(low), -abs(low) / 2, abs(low) / 2, abs(low)):
                plans.append(
                    (f"{donor}/{int(reverse)}/{amplitude:g}", donor, reverse, amplitude)
                )
    phases = {}
    if coherent:
        plans = [plans[0]]
        for donor, angle in (("dipole", -abs(low) / 2), ("singlet-ground", abs(low))):
            for grade in range(-3, 5):
                name = f"{donor}/{grade}"
                phases[name] = radians(45 * grade)
                plans.append((name, donor, True, angle))
    outputs = {}
    max_direct = 0.0
    lo, hi = intervals(rows)
    for name, donor, reverse, angle in plans:
        states = (
            low_packets
            if angle == 0
            else [
                law.rotated_packet(
                    p,
                    energy,
                    donor,
                    "J2-4",
                    s * radians(angle),
                    reverse_odd=reverse,
                    phase=phases.get(name, 0.0),
                )[0]
                for s, p in zip((-1, 1), low_packets)
            ]
        )
        records = {}
        for a in angles:
            active = []
            for j, p in enumerate(states):
                # The two rotations affect J <= 4. Every larger cutoff inherits the same amplitude change.
                delta = spins(readout.amplitudes(p, energy, a, lmax=4)) - spins(
                    base[a][0]
                )
                ws = [
                    [(v, amp + d) for (v, amp), d in zip(wave, delta, strict=True)]
                    for wave in base[a]
                ]
                if a in (angles[0], angles[-1]) and j == 0 and angle == abs(low):
                    for left, right in zip(ws, pieces(p, a), strict=True):
                        max_direct = max(
                            max_direct, float(np.max(abs(spins(left) - spins(right))))
                        )
                active.extend(
                    (
                        detector(ws, [1, 1], True),
                        detector(ws, means[:2], True, p_phases=means[2:]),
                    )
                )
            records[a] = active
        weights = [(1 - w) / 2, w / 2] * 2
        counts = np.array(
            [
                joint_counts(
                    bare[r["angle"]], records[r["angle"]], r["channel"], g, weights
                )
                for r in rows
            ]
        )
        y = counts[:, 0] / counts[:, 1]
        if name == "zero":
            from quantum.electron_current.collision_light.response.distorted_return.encounter_spectrum import (
                detector as endpoint,
            )

            if np.max(abs(y - endpoint(selected["pair"], g))) > 1e-9:
                raise ArithmeticError("Lost the protected zero-perturbation control")
        valid = (lo <= y) & (y <= hi)
        outputs[name] = dict(
            values=y.tolist(),
            signed=signed(rows, y).tolist(),
            scores={
                k: [int(sum(valid[ids])), len(ids)]
                for k, ids in panel["selections"].items()
            },
        )
        if mixture or coherent:
            outputs[name]["counts"] = counts.tolist()
    if max_direct > 1e-10:
        raise ArithmeticError("Low-wave superposition failed the independent full sum")
    evidence(
        "middle-return",
        dict(
            inputs=hashes,
            atom=atom,
            energy=energy,
            maximum_direct_difference=max_direct,
            variants=outputs,
            **(
                dict(rows=rows, selections=panel["selections"])
                if mixture or coherent
                else {}
            ),
        ),
    )
    verdict("diagnostic")


def compare(recipe="hydrogen-encounter-middle"):
    panels, hashes = parents(recipe)
    cases = {f"{p['atom']}@{p['energy']}": f["middle-return.json"] for p, f in panels}
    if set(cases) != PANELS:
        raise ValueError("Require all twelve target and energy checks")
    totals = {}
    for name in next(iter(cases.values()))["variants"]:

        def count(which, selection):
            return [
                sum(col)
                for col in zip(
                    *(
                        p["variants"][name]["scores"][selection]
                        for key, p in cases.items()
                        if which(key)
                    ),
                    strict=True,
                )
            ]

        totals[name] = dict(
            protected=count(lambda k: True, "protected"),
            williams_reference=count(lambda k: k.endswith("@54.4"), "reference"),
            held50=count(lambda k: k.endswith("@50"), "all"),
        )
    evidence("middle-comparison", dict(inputs=hashes, totals=totals))
    verdict("diagnostic")


if __name__ == "__main__":
    if sys.argv[1] == "compare":
        compare(*sys.argv[2:])
    else:
        study(
            sys.argv[1],
            float(sys.argv[2]),
            sys.argv[3:] == ["elastic-p"],
            sys.argv[3:] == ["mixture"],
            sys.argv[3:] == ["coherent"],
        )
