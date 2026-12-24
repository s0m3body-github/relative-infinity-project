"""Reproduce the published timing, polarization and independent telescope controls."""

import argparse
import json
from pathlib import Path
import subprocess

from . import archive, orbit

HERE = Path(__file__).parent
PARKES_PDF = "https://research-management.mq.edu.au/ws/portalfiles/portal/333991338/333187295.pdf"
DE405 = "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de405.bsp"


def save(out, name, values):
    (out / f"{name}.json").write_text(
        json.dumps(values, indent=2, default=float, allow_nan=False) + "\n"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--data", type=Path, default=HERE / "data")
    parser.add_argument(
        "--part",
        choices=["all", "timing", "polarization", "molonglo", "parkes", "summary"],
        default="all",
    )
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    data, out = args.data, args.out
    inclinations = [orbit.forecast(m)["inclination_deg"] for m in orbit.MASSES]
    if args.part in ("all", "timing"):
        from . import timing

        save(out, "timing", timing.run(data))
    if args.part in ("all", "polarization"):
        from . import polarization

        save(out, "polarization", polarization.run(data, inclinations))
    if args.part in ("all", "molonglo"):
        from . import molonglo

        archive.checked_file(
            out / "de405.bsp",
            DE405,
            "sha256",
            "7ef3d1518e66402b923421cf4037ceeb537352234c7a76330768bf60ca918236",
        )
        save(out, "molonglo", molonglo.run(data, out))
    if args.part in ("all", "parkes"):
        from . import parkes

        archive.checked_file(
            out / "parkes23-journal.pdf",
            PARKES_PDF,
            "sha256",
            "636f1f6c79a3943108e1c078d814eedf2b376d8eb5eb11d4ec827f16d5a729b9",
        )
        subprocess.run(
            [
                "pdfimages",
                "-f",
                "12",
                "-l",
                "12",
                "-j",
                out / "parkes23-journal.pdf",
                out / "parkes-time",
            ],
            check=True,
        )
        save(out, "parkes", parkes.run(data, out / "parkes-time-000.jpg"))
    if args.part in ("all", "summary"):
        from ... import optical
        from math import asin, degrees, sin, sqrt, tan

        vals = [orbit.forecast(m) for m in orbit.MASSES]
        split = inclinations[1] - inclinations[0]
        q = optical.velocities()
        for v in vals:
            i = orbit.tilt(v["mass"])
            v["two_error_inclination_goal_deg"] = sqrt(
                (split / 2) ** 2 - v["tilt_sd_deg_q_and_f"] ** 2
            )
            v["reconstructed_velocity_inclination_deg"] = degrees(
                orbit.tilt(v["mass"], q["ratio"])
            )
        optical_sd = degrees(tan(orbit.tilt(0.172)) * 0.003 / (3 * 0.172))
        transfer = orbit.parkes_report()
        axis_ratio = 1 - transfer["signed_residual_us"] * 1e-6 / orbit.AXIS
        save(
            out,
            "geometry",
            dict(
                hypotheses=vals,
                optical_ratio_reduction=q,
                heavy_inclination_sd_from_mass_deg=optical_sd,
                heavy_two_error_goal_with_mass_sd_deg=sqrt(
                    vals[0]["two_error_inclination_goal_deg"] ** 2 - optical_sd**2
                ),
                tilt_change_if_axis_offset_physical_deg=[
                    degrees(asin(axis_ratio * sin(orbit.tilt(m))) - orbit.tilt(m))
                    for m in orbit.MASSES
                ],
                fractional_mass_change_at_fixed_tilt_and_ratio=axis_ratio**3 - 1,
                cases=[orbit.report(), transfer],
            ),
        )


if __name__ == "__main__":
    main()
