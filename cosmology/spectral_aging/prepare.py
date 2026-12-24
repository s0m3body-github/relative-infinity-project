"""Extract public tables, template features, and dated measured spectra."""

import argparse
import csv
import json
import re
import tarfile
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d, median_filter

ROOT = Path(__file__).resolve().parent
GRID = np.arange(3900.0, 5201.0, 5.0)
ALIASES = {"b027": "SN2002jd", "04D2an": "SNLS-04D2an"}


def get_tables(tex, out):
    def rows(label):
        body = (
            tex.split(r"\label{table:" + label + "}")[1]
            .split(r"\startdata")[1]
            .split(r"\enddata")[0]
        )
        for line in body.splitlines():
            if "&" in line and not line.startswith("\\"):
                yield [
                    part.strip()
                    for part in line.replace(r"\\", "").replace("$-$", "-").split("&")
                ]

    def value_err(s):
        return re.fullmatch(r"(-?[\d.]+)\s*\(([\d.]+)\)", s).groups()

    rates = []
    for name, z, _, r in rows("tdil"):
        rates.append((name, z, *value_err(r)))
    epochs = []
    for name, jd, age, _, _ in rows("tdiff"):
        if name:
            target = name
        epochs.append((target, jd, *value_err(age)))
    for filename, cols, data in [
        ("rates", "name z rate error", rates),
        ("epochs", "name jd2450000 age error", epochs),
    ]:
        with (out / (filename + ".csv")).open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(cols.split())
            w.writerows(data)
    assert len(rates) == 35 and len(epochs) == 35
    return pd.read_csv(out / "rates.csv"), pd.read_csv(out / "epochs.csv")


def features(wave, flux, flattened=False):
    """Rest-wavelength vector; the function has no date or phase argument."""
    w = np.asarray(wave)
    f = np.asarray(flux)
    ok = np.isfinite(w) & np.isfinite(f)
    if flattened:
        ok &= f != 0
    w, f = w[ok], f[ok]
    if len(w) < 30:
        return None
    s = np.argsort(w)
    w, f = w[s], f[s]
    ix = np.searchsorted(w, GRID).clip(1, len(w) - 1)
    valid = (GRID >= w[0]) & (GRID <= w[-1]) & ((w[ix] - w[ix - 1]) < 45)
    if np.mean(valid) < 0.85:
        return None
    v = np.interp(GRID, w, f)
    scale = np.median(abs(v[valid]))
    if scale <= 0:
        return None
    v = median_filter(v / scale, size=3, mode="nearest")
    smooth = gaussian_filter1d(v, 20, mode="nearest")
    v = v - smooth if flattened else (v - smooth) / np.maximum(abs(smooth), 0.25)
    v = gaussian_filter1d(v, 1.8, mode="nearest")
    v[~valid] = np.nan
    return v


def template_bank(raw, excluded):
    bank = []
    ages = []
    donors = []
    with tarfile.open(raw / "templates.tgz") as arch:
        for m in arch:
            if not m.name.endswith(".lnw"):
                continue
            lines = arch.extractfile(m).read().decode("latin1").splitlines()
            h = lines[0].split()
            name = h[5].lower().removeprefix("sn")
            if name in excluded or h[7] not in ("Ia-norm", "Ia-91T"):
                continue
            bins = int(h[4])
            phases = list(map(float, lines[bins + 2].split()[1:]))
            spectra = np.loadtxt(lines[bins + 3 :])
            for ph, col in zip(phases, spectra[:, 1:].T, strict=True):
                if not -15 <= ph <= 50:
                    continue
                v = features(spectra[:, 0], col, True)
                if v is not None:
                    bank.append(v)
                    ages.append(ph)
                    donors.append(name)
    return np.array(bank), np.array(ages), np.array(donors)


def prepare(raw, out):
    out.mkdir(exist_ok=True, parents=True)
    with tarfile.open(raw / "source.tar") as arch:
        tex = arch.extractfile("ms.tex").read().decode()
    rates, ep = get_tables(tex, out)
    excluded = {n.lower() for n in rates.name} | {"2002jd", "ls-04d2an"}
    bank, ages, donors = template_bank(raw, excluded)
    assert not set(donors) & excluded
    np.savez_compressed(
        out / "templates.npz", features=bank, ages=ages, donors=donors, wave=GRID
    )
    targets = []
    meta = []
    inventory = []
    for r in rates.itertuples():
        distant = r.z > 0.2
        datafile = raw / (ALIASES.get(r.name, "SN" + r.name) + ".json")
        if not datafile.exists():
            inventory.append((r.name, 0, 0, "missing object record"))
            continue
        d = next(iter(json.loads(datafile.read_bytes()).values()))
        spectra = d.get("spectra", [])
        candidates = {}
        if not distant:
            peakdate = d["maxdate"][0]["value"].split("/")
            peak = (date(*map(int, peakdate[:3])) - date(1858, 11, 17)).days
            if r.name == "1999gp":
                peak = (
                    2451551.1 - 2400000.5
                )  # Jha, Table 3.50; catalogue year is erroneous.
        for sp in spectra:
            if (
                sp.get("u_time") != "MJD"
                or sp.get("u_wavelengths") != "Angstrom"
                or sp.get("deredshifted")
            ):
                continue
            mjd = float(sp["time"])
            if distant:
                nights = ep[ep.name == r.name].jd2450000.to_numpy() + 49999.5
                distance = abs(nights - mjd)
                idx = distance.argmin()
                if distance[idx] > 1:
                    continue
                key = nights[idx]
            else:
                if not -10 <= mjd - peak <= 30:
                    continue
                key = int(np.floor(mjd))
            arr = np.array([a[:2] for a in sp["data"]], float)
            v = features(arr[:, 0] / (1 + r.z), arr[:, 1])
            if v is None:
                continue
            priority = (np.isfinite(v).sum(), -abs(key - mjd), len(arr))
            candidates.setdefault(key, []).append((priority, sp, mjd, v))
        for key, choices in sorted(candidates.items()):
            # Ambiguous distant exposures with the same catalogue timestamp are not separable.
            if (
                distant
                and len({c[1].get("filename", "") for c in choices}) > 1
                and len({c[2] for c in choices}) == 1
            ):
                continue
            _, sp, mjd, v = max(choices, key=lambda c: c[0])
            ids = sp.get("source", "").split(",")
            refs = ";".join(
                s.get("bibcode", s.get("name", ""))
                for s in d["sources"]
                if s["alias"] in ids
            )
            meta.append(
                (
                    r.name,
                    r.z,
                    "far" if distant else "near",
                    mjd,
                    sp.get("filename", ""),
                    refs,
                )
            )
            targets.append(v)
        inventory.append((r.name, len(spectra), sum(m[0] == r.name for m in meta), ""))
    np.savez_compressed(
        out / "target_features.npz", features=np.array(targets), wave=GRID
    )
    pd.DataFrame(
        meta, columns=["name", "z", "sample", "mjd", "filename", "source"]
    ).to_csv(out / "spectra.csv", index=False)
    pd.DataFrame(
        inventory, columns=["name", "archive_spectra", "accepted_epochs", "note"]
    ).to_csv(out / "coverage.csv", index=False)
    print(
        len(targets),
        "target epochs;",
        len(bank),
        "templates from",
        len(set(donors)),
        "objects",
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("raw", type=Path)
    ap.add_argument("--out", type=Path, default=ROOT / "inputs")
    arg = ap.parse_args()
    prepare(arg.raw, arg.out)
