"""Unitary outgoing 2p phases and partial-wave mixing on a frozen encounter."""

import math
import sys
import numpy as np
from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.distorted_return import (
    backward_exchange as law,
    grafe30,
)
from .encounter_eighth import CALIBRATION, GATE, BRANCHES
from .encounter_forecast import SECTORS, reconstruct
from .spin_energy import ORIGIN, prepared_packet
from .spin_transfer import detector
from .target_response import WAVES, collision_packet
from .backward_exchange import RATIOS
from .backward_comparison import intervals
from .parallel_reductions import parents
from .science import evidence, verdict

EXTENDED = ("hydrogen-extended-inner", "hydrogen-extended-outer")
KINDS = ("phase", "differential", "lower", "upper", "real", "imaginary")


def changed(columns, j, kind, t, triplet_sign):
    """Operate only on the two parity-allowed outgoing 2p columns of a fixed spin."""
    out = list(columns)
    slots = {r[1]: k for k, r in enumerate(columns) if r[0] == 2}
    if set(slots) != {ell for ell in (j - 1, j + 1) if ell >= 0}:
        raise ValueError("Missing or unexpected orbital partners")
    if kind in ("real", "imaginary") and len(slots) == 1:
        return out
    for i in slots.values():
        out[i] = list(columns[i])
    for spin, angle in ((2, t), (3, triplet_sign * t)):
        c, s = math.cos(angle), math.sin(angle)
        left = complex(*columns[slots[j - 1]][spin]) if j else 0j
        right = complex(*columns[slots[j + 1]][spin])
        if kind == "real":
            a, b = c * left - s * right, s * left + c * right
        elif kind == "imaginary":
            a, b = c * left + 1j * s * right, 1j * s * left + c * right
        else:
            if kind not in KINDS:
                raise ValueError("Unknown 2p operation")
            a = left if kind == "upper" else (c + 1j * s) * left
            b = (
                right
                if kind == "lower"
                else (c + 1j * s * (-1 if kind == "differential" else 1)) * right
            )
        if abs(abs(a) ** 2 + abs(b) ** 2 - abs(left) ** 2 - abs(right) ** 2) > 1e-12:
            raise ArithmeticError("2p flux changed")
        if j:
            out[slots[j - 1]][spin] = [a.real, a.imag]
        out[slots[j + 1]][spin] = [b.real, b.imag]
    return out


def bands(energy):
    k = math.sqrt(2 * energy / readout.HARTREE_EV)
    out = {
        f"J{a}-{b}": list(range(a, b + 1))
        for a, b in [(0, 1), (2, 4), (5, 8), (9, 16), (17, 32)]
    }
    for lo, hi in ((0, 2), (2, 6), (6, 12)):
        out[f"b{lo}-{hi}"] = [j for j in range(113) if lo <= (j + 0.5) / k < hi]
    return out


def paths(packet, energy, selected, g):
    yield packet, 1 - g, False
    for donor, angle, fraction in [
        ("dipole", -2.875, 7 / 8),
        ("singlet-ground", 5.75, 1 / 8),
    ]:
        for sign in (-1, 1):
            low = law.rotated_packet(
                packet,
                energy,
                "singlet-ground",
                "J0-1",
                sign * math.radians(selected["degrees"]),
                reverse_odd=True,
            )[0]
            p = law.rotated_packet(
                low, energy, donor, "J2-4", sign * math.radians(angle), reverse_odd=True
            )[0]
            yield p, g * fraction / 2, True


def setup(model, energy):
    native = model in ("34", "36")
    known = energy not in (30, 40)
    recorded = known and (native or energy == 54.4)
    if native and known:
        sources = ()
    elif native:
        sources = SECTORS
    elif energy == 54.4:
        sources = WAVES
    else:
        sources = EXTENDED
    checks = (
        ("hydrogen-mixture-counts",)
        if recorded
        else ("hydrogen-eighth-transfer",) if native else ()
    )
    packets, hashes = parents(
        (
            *sources,
            *checks,
            "hydrogen-encounter-threshold",
            "hydrogen-encounter-fractions",
            "hydrogen-paired-phases",
        ),
        revision_group=lambda p: "waves" if "block" in p else tuple(sorted(p)),
    )
    if not {CALIBRATION, GATE, ORIGIN} <= hashes.keys():
        raise ValueError("Changed detector calibration")
    files = {k: v for p, f in packets if "block" not in p for k, v in f.items()}
    w = [(p, f) for p, f in packets if "block" in p]
    if native and known:
        packet, _, flux = prepared_packet(int(model), energy)
    elif native:
        packet, _, flux = reconstruct(int(model), energy, packets)
    else:
        packet, flux, _ = collision_packet(model, (w, {}), energy)
    if flux > 2e-6:
        raise ValueError("Incoming flux imbalance")
    panels = files["encounter-fractions.json"]["panels"]
    lookup = f"{model}@{energy:g}"
    anchor = panels[lookup if lookup in panels else f"{model}@54.4"]
    sel = anchor["donors"]["singlet-ground"]
    coords = files["joint-orbital-phases.json"]["results"]["with_protected"][
        "separate"
    ]["point"]
    marks = [
        (1 - sel["mark_probability"]) + sel["mark_probability"] * complex(x, y)
        for x, y in zip(coords[::2], coords[1::2], strict=True)
    ]
    (gate,) = [
        t
        for t in files["encounter-threshold.json"]["trials"]
        if t["protected"] == [246, 246]
        and t["radius"] == 1.5
        and t["sign"] == -1
        and t["donor"] == "singlet-ground"
    ]
    expected = None
    if known:
        panel = panels.get(lookup, panels[f"34@{energy:g}"])
        rows = panel["rows"]
        selections = panel["selections"]
        if recorded:
            old = files["middle-return.json"]
            if (old["atom"], old["energy"], old["rows"]) != (model, energy, rows):
                raise ValueError("Wrong baseline panel")
            vals = (
                7 * np.array(old["variants"][BRANCHES[0]]["counts"])
                + np.array(old["variants"][BRANCHES[1]]["counts"])
            ) / 8
            expected = vals[:, 0] / vals[:, 1]
    else:
        rows = (
            [
                dict(
                    angle=r["angle_deg"],
                    channel="excitation",
                    bars=1,
                    panel="Michigan" if energy == 30 else "forecast",
                    data=dict(
                        observed=r["observed"],
                        lower=r["lower"],
                        upper=r["upper"],
                        wide_low=r["lower_outer"],
                        wide_high=r["upper_outer"],
                    ),
                    reference=r["pecs"],
                )
                for r in grafe30.readings()
            ]
            if energy == 30
            else [
                dict(angle=a, channel="excitation", panel="forecast")
                for a in range(12, 157, 12)
            ]
        )
        selections = {}
        if native:
            old = files["eighth-forecast.json"]
            if (old["atom"], old["energy"]) != (int(model), energy):
                raise ValueError("Wrong beam forecast")
            expected = np.array(
                [old["predicted"][old["angles"].index(r["angle"])][2] for r in rows]
            )
    return (
        list(paths(packet, energy, sel, gate["fractions"][f"{energy:g}"])),
        marks,
        rows,
        selections,
        expected,
        hashes,
        flux,
    )


def modify(packet, energy, js, kind, t, spin):
    key = str(energy)
    sectors = packet["partials"][key].copy()
    for j in js:
        orig = sectors[str(j)]
        sectors[str(j)] = dict(orig, columns=changed(orig["columns"], j, kind, t, spin))
    return dict(packet, partials={key: sectors})


def study(model, energy, kind):
    states, marks, rows, sel, expected, hashes, flux = setup(model, energy)
    angles = sorted({r["angle"] for r in rows})

    def amplitude(p, a):
        waves = [readout.amplitudes(p, energy, a, lmax=j) for j in (4, 16, 112)]
        return np.array([[s for _, s in v] for v in waves]), [k for k, _ in waves[-1]]

    base = [[amplitude(p, a) for a in angles] for p, _, _ in states]

    def counts(values):
        result = np.zeros((len(rows), 2))
        for l, (_, weight, marked) in enumerate(states):
            z = marks if marked else [1] * 4
            det = {}
            for n, a in enumerate(angles):
                speeds = base[l][n][1]
                det[a] = detector(
                    [list(zip(speeds, spin, strict=True)) for spin in values[l][n]],
                    z[:2],
                    True,
                    p_phases=z[2:],
                )
            for k, row in enumerate(rows):
                v = det[row["angle"]]
                ch = row["channel"]
                den = v["two_p"] if ch in RATIOS else 1.0
                result[k] += weight * np.array([v[ch] * den, den])
        return result

    orig = np.array([[z[0] for z in v] for v in base])
    zero = counts(orig)
    y0 = zero[:, 0] / zero[:, 1]
    replay = float(max(abs(y0 - expected))) if expected is not None else None
    if replay is not None and replay > 1e-8:
        raise ArithmeticError(f"Zero-contact replay differs by {replay}")
    out = {}
    largest = 0.0
    for band, js in bands(energy).items():

        def transformed(t, spin):
            result = []
            for l, (p, _, _) in enumerate(states):
                v = modify(p, energy, js, kind, t, spin)
                result.append([amplitude(v, a)[0] for a in angles])
            return np.array(result)

        neg = transformed(math.pi, 1)
        cosine = (orig - neg) / 2
        sine = transformed(math.pi / 2, 1) - orig + cosine
        for sign in (1, -1):

            def values(t):
                return counts(
                    orig
                    + (math.cos(t) - 1) * cosine
                    + math.sin(t) * sine * np.array([1, sign])
                )

            samples = np.array([values(t) for t in np.arange(5) * 2 * math.pi / 5])
            coeff = np.moveaxis(
                law.harmonics(samples.reshape(5, -1)).reshape(5, len(rows), 2), 0, -1
            )
            phase = 0.391
            check = counts(transformed(phase, sign))
            err = float(np.max(abs(coeff @ law.basis(phase) - check)))
            if err > 1e-9:
                raise ArithmeticError(f"Direct signed detector check differs by {err}")
            largest = max(largest, err)
            out[f"{band}/spin{sign}"] = coeff.tolist()
    evidence(
        "surface-counts",
        dict(
            model=model,
            energy=energy,
            kind=kind,
            inputs=hashes,
            rows=rows,
            selections=sel,
            zero_values=y0.tolist(),
            flux_error=flux,
            replay_error=replay,
            direct_error=largest,
            bands=bands(energy),
            coefficients=out,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    study(sys.argv[1], float(sys.argv[2]), sys.argv[3])
