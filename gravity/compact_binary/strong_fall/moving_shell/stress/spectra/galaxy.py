"""Line-of-sight Galactic acceleration from the authors' independently fitted potential."""

import csv
import importlib.util
import subprocess
from math import cos, sin, radians, hypot

REVISION = "bbb56db68f1a5c2de2259660e04c6a19e1898a4e"
KPC_M = 3.085677581491367e19
YR_S = 31557600.0
C = 299792458.0


def table(out, lon, lat, period, *, max_distance_kpc=13):
    directory = out / "GalPot"
    if not directory.exists():
        subprocess.run(
            [
                "git",
                "clone",
                "--quiet",
                "https://github.com/PaulMcMillan-Astro/GalPot.git",
                str(directory),
            ],
            check=True,
        )
        subprocess.run(
            ["git", "-C", str(directory), "checkout", "--quiet", REVISION], check=True
        )
    head = subprocess.check_output(
        ["git", "-C", str(directory), "rev-parse", "HEAD"], text=True
    ).strip()
    if head != REVISION:
        raise ValueError("Use the specified GalPot revision")
    subprocess.run(
        ["make", "-s", "-C", str(directory), "obj/libPyGalPot.so"], check=True
    )
    spec = importlib.util.spec_from_file_location(
        "study_galpot", directory / "GalPot.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    nx = -cos(radians(lat)) * cos(radians(lon))
    ny = cos(radians(lat)) * sin(radians(lon))
    nz = sin(radians(lat))
    r0 = 8.2749
    conversion = KPC_M / (1.0e6 * YR_S) ** 2 / C * period * 1.0e15
    columns = []
    for name, height in (("PJM17_best", 0.0), ("PJM17_best", 0.0208), ("Piffl14", 0.0)):
        pot = module.GalaxyPotential(str(directory / "pot" / (name + ".Tpot")))
        ar0, az0 = pot.ForceRz(r0, height)
        results = []
        for i in range(20 * max_distance_kpc + 1):
            d = i / 20
            x = r0 + nx * d
            y = ny * d
            r = hypot(x, y)
            ar, az = pot.ForceRz(r, height + nz * d)
            radial = ((ar * x / r - ar0) * nx + ar * y / r * ny) * conversion
            vertical = (az - az0) * nz * conversion
            results.append((radial, vertical))
        columns.append(results)
    with (out / "galaxy.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            ["kpc", "radial_fs", "vertical_fs", "sun_height_total_fs", "piffl_total_fs"]
        )
        for i, (base, z, alt) in enumerate(zip(*columns)):
            writer.writerow([i / 20, *base, sum(z), sum(alt)])
