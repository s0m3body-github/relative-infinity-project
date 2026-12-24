"""Reproduce the sideband, recoil, light, lifetime and scattering tables."""

import argparse
import csv
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

from . import beam, current, hydrogen, impact, maxwell, recoil
from .ladder import audit, sidebands


def write(path, rows):
    rows = list(rows)
    with path.open("w", newline="") as fp:
        table = csv.DictWriter(fp, fieldnames=rows[0])
        table.writeheader()
        for r in rows:
            table.writerow(
                {k: float(v) if isinstance(v, F) else v for k, v in r.items()}
            )


def widths():
    for he in (False, True):
        for r in hydrogen.width_records(he):
            obs, sigma = r["observed_ns"], r["quoted_ns"]
            yield dict(
                **r,
                ordinary_residual_ns=r["ordinary_ns"] - obs,
                doubled_residual_ns=r["doubled_ns"] - obs,
                standard_residual_ns=r["length_ns"] - obs,
                doubled_minus_standard_ns=r["doubled_ns"] - r["length_ns"],
                upper_with_extra_velocity_scale=(
                    r["ordinary_ns"] * F("1.005") / (obs - 2 * sigma) - 1
                    if r["campaign"].startswith("Bickel")
                    else None
                ),
            )


def sizes():
    for h in map(
        F,
        (
            "2",
            "1.2",
            "1.0486",
            "1.0485",
            "1",
            ".5",
            ".25",
            ".2",
            ".1",
            ".06",
            ".05",
            ".02",
            ".001",
            ".0002",
        ),
    ):
        t, light, gap = recoil.scales(h)
        p = hydrogen.column_staggered(3 * h / 2)
        both = hydrogen.atomic_staggered(h)
        for law in ("laplacian", "centred"):
            ordinary, short = recoil.shell(h, law)
            yield {
                "spacing_over_a": h,
                "spacing_pm": h * hydrogen.BOHR * 10**12,
                "atom_recoil": law,
                "photon_scale_eV": light,
                "recoil_hopping_eV": t,
                "half_zone_floor_eV": current.half_zone_floor(t, light, law),
                "transition_eV": gap,
                "ordinary_photon_eV": ordinary["photon_eV"],
                "short_q": short["q_radians"] if short else None,
                "short_photon_eV": short["photon_eV"] if short else None,
                "short_recoil_eV": short["recoil_eV"] if short else None,
                "electron_staggered_amplitude": (p.low + p.high) / 2,
                "two_charge_staggered_amplitude": (both.low + both.high) / 2,
                "two_charge_interval_width": both.high - both.low,
                "equal_mode_extra_over_ordinary": recoil.equal_mode_width(h)
                if law == "centred"
                else None,
            }


def light():
    for w in (0.002, 0.02, 0.2):
        for r in (0.64, 0.727353, 0.9, 0.99, 1.0, 1.01, 1.1, 2.0, 10.0, 100.0):
            u = 1 / sqrt(r)
            q = maxwell.outgoing(w, u)
            yield {
                "radius_Rs": r,
                "network_frequency_h_over_c": w,
                "q_rad": q,
                "group_speed_over_c": maxwell.speed(q, u),
                "comoving_frequency_h_over_c": maxwell.photon(q),
                "residual": maxwell.network(q, u) - w,
            }


def impact_checks(folder):
    for ratios in (False, True):
        for spacing, extent, half in (
            (0.5, 16, False),
            (0.25, 12, False),
            (0.25, 18, False),
            (0.2, 18, False),
            (0.2, 18, True),
        ):
            records = list(impact.records(ratios, spacing, extent, half, folder))
            for mode in (
                ("printed",)
                if ratios
                else ("printed", "omit_two", "exponent_sensitivity")
            ):
                for energy in sorted({r["energy_eV"] for r in records}):
                    rs = [dict(r) for r in records if r["energy_eV"] == energy]
                    unusual = {(54, 40), (200, 110)}
                    if mode == "omit_two":
                        rs = [r for r in rs if (energy, r["angle_deg"]) not in unusual]
                    if mode == "exponent_sensitivity":
                        for r in rs:
                            if (energy, r["angle_deg"]) == (54, 40):
                                r["observed"] /= 10
                                r["quoted"] /= 10
                            if (energy, r["angle_deg"]) == (200, 110):
                                r["cco"] /= 10
                    for prediction in ("hajduch", "continuum_born", "cco"):
                        z = [(r[prediction] - r["observed"]) / r["quoted"] for r in rs]
                        yield {
                            "ratios": ratios,
                            "spacing_a": spacing,
                            "extent_a": extent,
                            "half_shift_x": half,
                            "table": mode,
                            "energy_eV": energy,
                            "prediction": prediction,
                            "n": len(z),
                            "within_tolerance": sum(
                                abs(v) <= (3 if ratios else 2) for v in z
                            ),
                            "rms_quoted_errors": sqrt(sum(v * v for v in z) / len(z)),
                        }


def reproduce(out):
    out.mkdir(parents=True, exist_ok=True)
    write(out / "widths.csv", widths())
    write(out / "beam_counts.csv", beam.traces())
    write(out / "size_and_recoil.csv", sizes())
    write(out / "plaquette_light.csv", light())
    write(
        out / "sidebands.csv",
        (dict(contrast=a, **row) for a in (0, "4/5") for row in sidebands(4, a)),
    )
    write(
        out / "gauge_checks.csv", (dict(contrast=a, **audit(4, a)) for a in (0, "4/5"))
    )
    write(out / "angle_residuals.csv", impact.records(folder=out))
    write(out / "ratio_residuals.csv", impact.records(True, folder=out))
    write(out / "impact_sensitivity.csv", impact_checks(out))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    reproduce(p.parse_args().out)
