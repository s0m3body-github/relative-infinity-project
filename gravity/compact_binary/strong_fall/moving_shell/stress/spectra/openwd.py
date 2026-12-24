"""Fit an independently computed DA atmosphere on its published low-gravity boundary."""

import argparse
import csv
import hashlib
import json
import shutil
import tarfile
from tempfile import TemporaryDirectory
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from scipy.optimize import least_squares

from . import coadd, lines, photometry, stellar
from .. import optical, records

BASE = "https://caltech.box.com/index.php?rm=box_download_shared_file&shared_name=d4ehr3bjhuq5xgfid8l2rzezyn7mpfbo&file_id=f_"
FILES = (
    ("openwd-readme.md", "2622201811036"),
    ("openwd-index.csv", "2622203864822"),
    ("openwd-sha.txt", "2622192962146"),
    ("openwd-da.tar.gz", "2622205151117"),
)


def recover(out):
    for name, file_id in FILES:
        path = out / name
        if not path.exists():
            temp = path.with_suffix(path.suffix + ".part")
            with urlopen(BASE + file_id, timeout=120) as src, temp.open("wb") as dest:
                shutil.copyfileobj(src, dest, 1024 * 1024)
            temp.replace(path)
    for filename, digest in [
        (
            "openwd-index.csv",
            "74a4c3b5f2883df141e39419930e9846d2d1aada3089758bc3b37b2acd15777d",
        ),
        (
            "openwd-da.tar.gz",
            "270cc507e1b9fe10f52a5828765e14db563911cd4ae29859567bc2b40fc45ca2",
        ),
    ]:
        with (out / filename).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError("Check the OpenWD model grid edition")


def air(vac):
    # Edlen dispersion relation in the optical. Frequency and F_nu refer to the
    # original vacuum wavelength. Only the interpolation coordinate changes.
    s = (10000 / vac) ** 2
    return vac / (1 + 1.0e-8 * (8342.13 + 2406030 / (130 - s) + 15997 / (38.9 - s)))


def grid(out, *, max_logg=7.0):
    """Load complete quarter-dex atmosphere columns up to the requested gravity."""
    gravities = np.arange(6.0, max_logg + 0.001, 0.25)
    if max_logg < 6.0 or max_logg > 9.0 or max_logg != gravities[-1]:
        raise ValueError("Choose a quarter-dex upper gravity between 6 and 9")
    cache = out / (
        "openwd-optical.npz" if max_logg == 7.0 else f"openwd-optical-g{max_logg:g}.npz"
    )
    if not cache.exists():
        recover(out)
        with (out / "openwd-index.csv").open() as f:
            wanted = {
                r["model"]: (float(r["teff_K"]), float(r["logg_cgs"]))
                for r in csv.DictReader(f)
                if 7000 <= float(r["teff_K"]) <= 25000
                and float(r["logg_cgs"]) in gravities
                and r["converged"] == "True"
            }
        models = {}
        with tarfile.open(out / "openwd-da.tar.gz", mode="r|gz") as archive:
            for member in archive:
                path = Path(member.name)
                if path.name != "spectrum.txt" or path.parent.name not in wanted:
                    continue
                with archive.extractfile(member) as f:
                    data = np.loadtxt(f, comments="#")
                mask = (data[:, 0] > 2700) & (data[:, 0] < 13000)
                vacuum, fl = data[mask, :2].T
                models[wanted[path.parent.name]] = (
                    fl * vacuum**2 / (2.99792458e18 * 4 * np.pi)
                )
        ts, gs = [sorted({key[i] for key in wanted.values()}) for i in (0, 1)]
        if list(gravities) != gs or len(models) != len(ts) * len(gs):
            raise ValueError("Incomplete converged optical grid")
        with TemporaryDirectory(dir=out) as staging:
            temporary = Path(staging) / cache.name
            np.savez_compressed(
                temporary,
                wave=air(vacuum),
                t=ts,
                g=gs,
                flux=np.array([[models[t, g] for g in gs] for t in ts]),
            )
            temporary.replace(cache)
    arr = np.load(cache)
    return tuple(arr[k] for k in ("wave", "t", "g", "flux"))


def study(out):
    data = grid(out)
    flux, error, sigma, _ = coadd.combine(out)
    result = {}
    masses = stellar.Masses(out)
    q = optical.velocities()["ratio"]
    for name, models in [("warwick_overlap", None), ("openwd", data)]:
        smooth = lines.Library(out, models).broaden(sigma)
        ph = photometry.Photometry(out, models)
        for deg in (1, 2):
            prof = lines.Profiles(smooth, flux, error, deg)
            fit = prof.fit(gravity=(6.0, 7.0))
            fixed = []
            for g in (6.0, 6.025, 6.05, 6.1, 6.15, 6.25, 6.5):

                def res(p):
                    return prof.residual((p[0], g, p[1]))

                best = min(
                    (
                        least_squares(
                            res,
                            [t, 0],
                            bounds=([7, -180], [24, 180]),
                            x_scale=(0.2, 20),
                        )
                        for t in (9.5, 11.5, 14.0)
                    ),
                    key=lambda a: a.cost,
                )
                fixed.append(
                    dict(
                        log_g=g,
                        temperature=1000 * best.x[0],
                        shift_km_s=best.x[1],
                        chi2=2 * best.cost,
                    )
                )
            fit["fixed_g"] = fixed
            m, e = masses.at(fit["temperature"], fit["log_g"], correct=False)
            fit["mass_uncorrected"] = m
            fit["decay_uncorrected_fs"] = records.material(records.PDAYS, m, q)
            fit["angular_fit_uncorrected"] = ph.fit(fit["temperature"], fit["log_g"])
            blocks = {}
            for fold in range(5):
                prof.fold = fold
                trial = prof.fit(gravity=(6.0, 7.0))
                for w, data_values, e, pred in prof.predict(
                    lines.parameters(trial), held=True
                ):
                    for band, z in zip(
                        np.floor((w - 3740) / 8).astype(int),
                        ((data_values - pred) / e) ** 2,
                    ):
                        key = int(band)
                        blocks[key] = blocks.get(key, 0.0) + z
            fit["withheld_chi2"] = sum(blocks.values())
            fit["withheld_8A_blocks"] = blocks
            result[name + str(deg)] = fit
    (out / "openwd.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/j0348-spectra"))
    result = study(parser.parse_args().out)
    for name, r in result.items():
        print(name, r["temperature"], r["log_g"], r["chi2"], r["decay_uncorrected_fs"])
