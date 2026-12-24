"""Bound the full family of energy-independent spin and orbital phases."""

from fractions import Fraction as F
import sys

from .orbital_phases import certificate
from .parallel_reductions import parents
from .science import evidence, verdict


def count_coefficients(waves):
    from quantum.electron_current.collision_light import readout
    from quantum.electron_current.collision_light.response.distorted_return.band_phase import (
        intensity,
    )

    early, through, full = waves
    c = [F(0)] * 9
    for channel, degeneracy in ((1, 1), (2, 1), (3, 2)):
        for spin, weight in enumerate(readout.SPIN_WEIGHTS):
            band = through[channel][1][spin] - early[channel][1][spin]
            fixed = full[channel][1][spin] - band
            a, b, d = intensity(fixed, band, degeneracy * weight * full[channel][0])
            offset = (1 if channel == 1 else 5) + 2 * spin
            c[0] += F(a)
            c[offset] += F(b)
            c[offset + 1] += F(d)
    return c


def bounds(n, energy):
    from .spin_energy import prepared_packet
    from quantum.electron_current.collision_light import readout

    packets, hashes = parents("hydrogen-phase-energy")
    if len(packets) != 1 or packets[0][0] != {
        "target": str(n),
        "energy": f"{energy:g}",
    }:
        raise ValueError("Wrong detector or beam energy")
    frozen = packets[0][1]["spin-energy.json"]
    packet, strength, flux = prepared_packet(n, energy)
    expected = {50: 28, 54: 14, 100: 25}[energy]
    if len(frozen["rows"]) != expected:
        raise ValueError("Incorrect number of calibrated counts")
    rows = []
    for r in frozen["rows"]:
        angle = r["angle"]
        obs = r["data"]
        waves = [
            readout.amplitudes(packet, energy, angle, lmax=j) for j in (4, 16, 112)
        ]
        c = count_coefficients(waves)
        for key, z in (
            ("original", [1.0, 0.0] * 4),
            ("constant", frozen["parameters"]),
            (
                "fixed-length",
                [x for pair in frozen["effective_means"]["fixed-length"] for x in pair],
            ),
        ):
            calc = float(sum(t * v for t, v in zip(c, [F(1), *map(F, z)], strict=True)))
            if abs(calc - r["predictions"][key]) > 1e-10:
                raise ArithmeticError(
                    "The affine count differs from the independent density matrix"
                )
        low, mid, high = map(lambda k: F(str(obs[k])), ("lower", "observed", "upper"))
        nominal = [mid - r["bars"] * (mid - low), mid + r["bars"] * (high - mid)]
        ranges = {"nominal": nominal}
        if "tight_low" in obs:
            ranges.update(
                tight=[F(str(obs[k])) for k in ("tight_low", "tight_high")],
                wide=[F(str(obs[k])) for k in ("wide_low", "wide_high")],
            )
        rows.append(
            dict(
                angle=angle,
                coefficients=list(map(str, c)),
                intervals={k: list(map(str, v)) for k, v in ranges.items()},
                original_pass=r["passed"]["original"],
                standard_pass=r["passed"].get("standard"),
            )
        )
    evidence(
        "energy-bands",
        dict(
            target=n,
            energy_eV=energy,
            strength=strength,
            flux_defect=flux,
            rows=rows,
            inputs=hashes,
        ),
    )
    verdict("diagnostic")


def joint():
    packets, hashes = parents(
        ("hydrogen-phase-bands", "hydrogen-orbital-phases"),
        revision_group=lambda p: "anchor" if "model" in p else "energy",
    )
    anchors, tables = {}, {}
    for p, files in packets:
        if "model" in p:
            a = files["orbital-phases.json"]
            anchors[p["model"]] = [
                a["rows"][i] for i in a["results"]["with_protected"]["rows"]
            ]
        else:
            tables[p["target"], int(p["energy"])] = files["energy-bands.json"]["rows"]
    if set(anchors) != {"34", "36"} or set(tables) != {
        (n, e) for n in anchors for e in (50, 54, 100)
    }:
        raise ValueError("Expected both Williams targets and all three energy controls")
    reports = {}
    for models in (["34"], ["36"], ["34", "36"]):

        def assess(extra, sensitivity):
            cuts, labels = [], []

            def add(name, pair):
                for side, cut in zip(("lower", "upper"), pair, strict=True):
                    labels.append([*name, side])
                    cuts.append(list(map(F, cut)))

            for n in models:
                for r in anchors[n]:
                    add((n, 54.4, r["angle"], r["label"]), r["cuts"])
                for e in extra:
                    for r in tables[n, e]:
                        if e == 54 and not (r["original_pass"] and r["standard_pass"]):
                            continue
                        bound = sensitivity if e == 50 else "nominal"
                        lo, hi = map(F, r["intervals"][bound])
                        c, *v = map(F, r["coefficients"])
                        add(
                            (n, e, r["angle"], "excitation"),
                            [(c - lo, *v), (hi - c, *(-x for x in v))],
                        )
            result = certificate(cuts)
            if result["decision"] == "excluded":
                result["separating_readings"] = [
                    dict(reading=labels[int(i)], weight=w)
                    for i, w in result["weights"].items()
                ]
            if result["decision"] == "witness":
                z = [F(1), *map(F, result["point"])]
                result["smallest_margin"] = str(
                    min(sum(u * v for u, v in zip(row, z, strict=True)) for row in cuts)
                )
            return dict(number_of_readings=len(cuts) // 2, **result)

        name = "+".join(models)
        reports[name] = {
            kind: assess([50], kind) for kind in ("nominal", "wide", "tight")
        }
        reports[name]["also_100_calibration"] = assess([50, 100], "nominal")
        reports[name]["also_100_and_protected_54"] = assess([50, 100, 54], "nominal")
    evidence("energy-family", dict(inputs=hashes, targets=reports))
    verdict("diagnostic")


if __name__ == "__main__":
    if sys.argv[1] == "joint":
        joint()
    else:
        bounds(int(sys.argv[1]), float(sys.argv[2]))
