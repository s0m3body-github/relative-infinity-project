"""Reproduce the measured comparisons, finite bounds and basis sensitivity tables."""

import argparse
import csv
from math import hypot, sqrt, radians, sin
from pathlib import Path
from . import bounds, records
from .readout import DATA, archive, intensities, HARTREE_EV
from gravity.quantum_exchange.hydrogen_source import atom
from quantum.electron_current.radiation import hydrogen, impact


def write(folder, name, rows):
    rows = list(rows)
    with (folder / name).open("w", newline="") as fp:
        out = csv.DictWriter(fp, fieldnames=rows[0])
        out.writeheader()
        out.writerows(rows)


def diagnostics(path):
    from fractions import Fraction as F
    from simulator.local import pi_interval

    run = archive(path)
    target = run["target"]
    rad_scale = (2 * hydrogen.OPTICAL_K / 3) ** 2
    for name, share in [("electron", 1), ("electron_and_proton", hydrogen.B)]:
        w = bounds.photon_window(rad_scale, mass_share=share)
        for k, v in w.items():
            yield dict(setting=name, quantity=k, value=float(v))
    yield dict(
        setting="duration",
        quantity="ps",
        value=float(
            40000 * sum(pi_interval(54)) / 2 * atom.HBAR / hydrogen.GAP * 10**12
        ),
    )
    yield dict(
        setting="polarization",
        quantity="three_byte_probability_error",
        value=float(bounds.byte_error()),
    )
    gap = target["energies"][2] - target["energies"][0]
    yield dict(
        setting="hydrogen_2p_minus_1s",
        quantity="conditional_mass_difference_kg",
        value=gap * float(hydrogen.MU * atom.ALPHA**2),
    )
    yield dict(
        setting="optical_2p", quantity="lifetime_ns", value=records.lifetime_ns(target)
    )
    yield dict(
        setting="optical_2p",
        quantity="finite_form_factor_lifetime_ns",
        value=records.lifetime_ns(target)
        / float(hydrogen.neutral_current(hydrogen.OPTICAL_K) ** 2),
    )
    for row in records.rows(impact.HERE / "data/impact_ratios.csv"):
        energy, angle = int(row["energy_eV"]), int(row["angle_deg"])
        ki = sqrt(2 * energy / HARTREE_EV)
        kf = sqrt(ki * ki - 0.75)
        momentum = hypot(ki - kf, 2 * sqrt(ki * kf) * sin(radians(angle) / 2))
        # Rational reference momentum with a stated precision, distinct from experimental error.
        q = F(str(round(momentum, 8)))
        for k, v in {
            "q_a0": q,
            "single_kick_omitted_norm_squared": bounds.closure(q)[-1],
            "single_kick_above_20_Hartree_upper": bounds.omitted_above(q, 20),
        }.items():
            yield dict(setting=f"{energy} eV {angle} deg", quantity=k, value=float(v))


def polarimeter(path):
    from fractions import Fraction as F

    ccc = {int(r["angle"]): r for r in records.rows(DATA / "ccc_2004.csv")}
    for r in records.rows(DATA / "stokes_2004.csv"):
        a = int(r["angle"])
        v = records.prediction(54.4, a, path)
        stokes = [v[k] for k in ("p1", "p2", "p3")]
        packet = bounds.encode_stokes(map(lambda x: F(str(x)), stokes))
        decoded = bounds.decode_stokes(packet)
        raw = records.detector_stokes(*stokes)
        raw_ref = records.detector_stokes(
            *(float(ccc[a][k]) for k in ("p1", "p2", "p3"))
        )
        data = dict(
            angle=a,
            encoded_hex=packet.hex(),
            max_analyzer_error=hypot(*(float(p) - q for p, q in zip(decoded, stokes)))
            / 2,
            measured_degree=float(r["degree"]),
            degree_error=float(r["se_degree"]),
            finite_degree=v["degree"],
            ccc_degree=hypot(*(float(ccc[a][k]) for k in ("p1", "p2", "p3"))),
        )
        for i, k in enumerate(("P1", "P2", "P3")):
            data[k + "_measured"] = float(r[k])
            data[k + "_quoted"] = float(r["se_" + k])
            data[k + "_finite"] = raw[i]
            data[k + "_ccc"] = raw_ref[i]
        yield data


def basis_rows(run_folder, path):
    ratio_data = records.rows(impact.HERE / "data/impact_ratios.csv")

    def summarize(label, run, maximum, **kwargs):
        row = dict(
            run=label, partial_wave=maximum, radial_count=sum(run["settings"]["counts"])
        )
        for r in ratio_data:
            energy, angle = int(r["energy_eV"]), int(r["angle_deg"])
            row[f"ratio_{energy}eV_{angle}deg"] = intensities(
                run, energy, angle, lmax=maximum, **kwargs
            )["ratio"]
        phi = intensities(run, 54.4, 30, lmax=maximum, **kwargs)
        row.update(
            p1_30deg=phi["p1"],
            p2_30deg=phi["p2"],
            p3_30deg=phi["p3"],
            optical_lifetime_ns=records.lifetime_ns(run["target"]),
        )
        return row

    nominal = archive(path)
    yield summarize(
        "single_direct_Born", nominal, nominal["settings"]["lmax"], born_only=True
    )
    for name in (
        "three",
        "nine",
        "fifteen",
        "eighteen",
        "twentyfour",
        "wide18",
        "nominal",
    ):
        run = nominal if name == "nominal" else archive(run_folder / (name + ".json"))
        maximum = run["settings"]["lmax"]
        for L in sorted(
            {
                min(20, maximum),
                min(30, maximum),
                min(80, maximum),
                min(96, maximum),
                maximum,
            }
        ):
            yield summarize(name, run, L)
    # Isolate low partial waves and add target g orbitals. This mixes two numerical boxes.
    check = archive(run_folder / "extra_g.json")
    mixed = {
        **nominal,
        "partials": {
            e: {**v, **check["partials"].get(e, {})}
            for e, v in nominal["partials"].items()
        },
    }
    row = summarize("27_orbitals_through_L14", mixed, nominal["settings"]["lmax"])
    row["radial_count"] = "27/24"
    yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--runs", type=Path)
    parser.add_argument("--archive", type=Path, default=records.NOMINAL)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    reports = [
        records.collision("ratio", args.archive),
        records.collision("excitation", args.archive),
        records.lifetime(args.archive),
        records.stokes(args.archive),
        records.corrected(args.archive),
    ]
    write(
        args.out,
        "measured.csv",
        (dict(case=r["case"], **p) for r in reports for p in r["comparison"]["points"]),
    )
    write(args.out, "bounds.csv", diagnostics(args.archive))
    write(args.out, "polarimeter.csv", polarimeter(args.archive))
    if args.runs:
        write(args.out, "basis.csv", basis_rows(args.runs, args.archive))


if __name__ == "__main__":
    main()
