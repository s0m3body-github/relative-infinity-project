"""Extract the full two reversed scans and their co-rotating phase control from ETH XML."""

import argparse
import csv
import hashlib
import xml.etree.ElementTree as ET
from pathlib import Path

SCANS = ("14_Dec_21", "15_Dec_21", "04_Feb_22")


def extract(raw, target):
    content = raw.read_bytes()
    if (
        hashlib.sha256(content).hexdigest()
        != "942a0b3133a44dbed499a1ba58bf9258d48bff00b2acf3ed448b2415f58b8c3a"
    ):
        raise ValueError("Unrecognised ETH Source_Data.xml edition")
    root = ET.fromstring(content)
    target.mkdir(parents=True, exist_ok=True)
    with (
        (target / "sweeps.csv").open("w", newline="") as a,
        (target / "shaft_controls.csv").open("w", newline="") as b,
    ):
        points = csv.writer(a, lineterminator="\n")
        params = csv.writer(b, lineterminator="\n")
        points.writerow(
            (
                "scan",
                "Hz",
                "velocity_m_s",
                "phase_rad",
                "frequency_sd_Hz",
                "velocity_sd_m_s",
                "phase_sd_rad",
            )
        )
        params.writerow(
            (
                "scan",
                "omega0_rad_s",
                "Q",
                "published_amplitude_m_s",
                "published_phase_rad",
                "background_m_s",
                "background_phase_rad",
                "bar1_jitter_deg",
                "bar1_jitter_sd_deg",
                "bar2_jitter_deg",
                "bar2_jitter_sd_deg",
            )
        )
        for name in SCANS:
            run = root.find("Run_" + name)
            spectrum = run.find("BendingVelocity/Spectrum")
            columns = [
                spectrum.findall(channel + "/" + stat)
                for stat in ("Mean", "Std")
                for channel in ("Frequency", "Amplitude", "Phase")
            ]
            for row in zip(*columns, strict=True):
                points.writerow((name, *[t.text for t in row]))
            fit = run.find("BendingVelocity/SDOFfit/Parameters")
            pars = [
                fit.findtext(k + "/value")
                for k in ("omega0", "Q", "A", "deltaphi", "XTR", "XTphi")
            ]
            jit = [
                run.findtext(f"PhaseJitter/Bar{k}/{stat}")
                for k in (1, 2)
                for stat in ("Mean", "Std")
            ]
            params.writerow((name, *pars, *jit))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    extract(a.xml, a.out)
