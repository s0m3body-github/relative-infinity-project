"""Reconstruct resonance centres from Undseth et al.'s Zenodo v2 HDF5 measurements."""

import argparse
import ast
import csv
import gzip
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.optimize import curve_fit

HERE = Path(__file__).parent
PREPULSE = {
    1: [
        1645807821593974076,
        1648458470927974076,
        1648221256117974076,
        1648469287994974076,
        1648214258681974076,
    ],
    2: [
        1645809357310974076,
        1648460140352974076,
        1648225518606974076,
        1648477932581974076,
        1648215676774974076,
    ],
}
COOL = 1662459804567974076
BATH = [13, 50, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600]


def read_ids(notebook):
    cells = json.loads(notebook.read_bytes())["cells"]
    cell = next(
        "".join(c["source"]) for c in cells if "uuids_Q1 = " in "".join(c["source"])
    )
    return {
        node.targets[0].id: ast.literal_eval(node.value)
        for node in ast.parse(cell).body
        if isinstance(node, ast.Assign)
        and node.targets[0].id
        in ("uuids_Q1", "uuids_Q1_rough", "uuids_Q2", "uuids_Q2_rough")
    }


def rabi(x, center, width, angle, offset, contrast):
    ratio = np.sqrt(1 + ((x - center) / width) ** 2)
    return offset + contrast * (np.sin(0.5 * angle * ratio) / ratio) ** 2


def resonance(freq, prob, count, pi_ns, line="rabi"):
    keep = np.isfinite(prob) & (count > 0)
    x, y, k = freq[keep] / 1e6, prob[keep], count[keep]
    origin = np.mean(x)
    x = x - origin
    # Conditional binomial counting variance and an empirical floor for excess scatter.
    sigma = np.sqrt((k * y + 0.5) * (k * (1 - y) + 0.5) / ((k + 1) ** 2 * (k + 2)))
    guess = [
        x[np.argmax(y)],
        500 / pi_ns,
        np.pi,
        max(0.001, np.min(y)),
        min(0.999, np.ptp(y)),
    ]
    bounds = ([min(x), 0.05, 1.0, -0.1, 0.01], [max(x), 10.0, 6.0, 1.0, 1.5])
    shape = rabi
    if line == "gaussian":

        def shape(track, center, width, offset, contrast):
            return offset + contrast * np.exp(-0.5 * ((track - center) / width) ** 2)

        guess = [guess[0], guess[1], guess[3], guess[4]]
        bounds = ([min(x), 0.025, -0.1, 0.01], [max(x), 10.0, 1.0, 1.5])
    fit, cov = curve_fit(
        shape,
        x,
        y,
        p0=guess,
        sigma=sigma,
        absolute_sigma=True,
        bounds=bounds,
        maxfev=3000,
    )
    scatter = np.linalg.norm((y - shape(x, *fit)) / sigma) / np.sqrt(len(y) - len(fit))
    return origin + fit[0], np.sqrt(cov[0, 0]) * max(1, scatter), len(y), scatter


def ramsey(data, q, limit):
    times = np.asarray(data["time"]) / 1000
    values = np.nanmean(np.asarray(data[f"read{q}"]), axis=0)
    order = np.argsort(times)[:limit]
    t, y = times[order], values[order]

    def wave(time, frequency, a, b, t2, base):
        angle = 2 * np.pi * frequency * time
        return base + np.exp(-((time / t2) ** 2)) * (
            a * np.cos(angle) + b * np.sin(angle)
        )

    frequencies = np.linspace(0.15, 7, 1300)
    power = np.abs(np.exp(2j * np.pi * frequencies[:, None] * t) @ (y - y.mean()))
    f0 = frequencies[power.argmax()]
    fit, cov = curve_fit(
        wave,
        t,
        y,
        p0=[f0, 0.2, 0.0, 4.0, y.mean()],
        bounds=([max(0.02, f0 - 0.3), -1, -1, 0.1, 0], [f0 + 0.3, 1, 1, 100, 1]),
        maxfev=3000,
    )
    return fit[0], np.sqrt(cov[0, 0])


def extract(source, out, line):
    out.mkdir(parents=True, exist_ok=True)
    spectra = []
    centers = []
    bath = []
    for q, runs in PREPULSE.items():
        series = list(zip(runs, [20, 50, 100, 150, 200]))
        if q == 1:
            series.append((COOL, 50))
        for uid, temp in series:
            kind = "delay_us" if uid == COOL else "pulse_mV"
            with h5py.File(source / f"ds_{uid}.hdf5") as f:
                axis = (
                    np.asarray(f["Post_pulse_delay"]) / 1000
                    if uid == COOL
                    else np.asarray(f["MW_Power"])
                )
                freq = np.array(f["freq"])
                for i, setting in enumerate(axis):
                    y = np.array(f[f"read{q}"][i])
                    n = np.array(f["total_selected"][i])
                    for frequency, prob, count in zip(freq, y, n, strict=True):
                        spectra.append(
                            (uid, q, temp, kind, setting, frequency, prob, count)
                        )
                    if sum(np.isfinite(y) & (n > 0)) < 6:
                        continue
                    center, se, used, reduced = resonance(
                        freq, y, n, (280 if uid == COOL else (300, 290)[q - 1]), line
                    )
                    centers.append(
                        (uid, q, temp, kind, setting, center, se, used, reduced)
                    )
    ids = read_ids(source / "FIG2.ipynb")
    for q in (1, 2):
        qr = ids[f"uuids_Q{q}_rough"]
        for i, (temp, uid) in enumerate(zip(BATH, ids[f"uuids_Q{q}"], strict=True)):
            rough = qr[i]
            if rough > 1e10:
                with h5py.File(source / f"ds_{rough}.hdf5") as f:
                    coarse, se0, _, _ = resonance(
                        np.array(f["freq"]),
                        np.array(f[f"read{q}"]),
                        np.array(f["total_selected"]),
                        (290, 170)[q - 1],
                        line,
                    )
            else:
                coarse, se0 = rough * 1000, 0.0
            with h5py.File(source / f"ds_{uid}.hdf5") as f:
                fringe, se = ramsey(f, q, 95 if (q, i) == (2, 7) else 100)
            bath.append(
                (uid, q, temp, rough, coarse, se0, fringe, se, coarse - (fringe - 2))
            )
    for name, headline, rows in [
        (
            "centers.csv",
            "uuid,spin,bath_mK,axis,setting,center_MHz,conditional_se_MHz,bins,reduced_residual_rms",
            centers,
        ),
        (
            "bath.csv",
            "uuid,spin,bath_mK,rough_reference,rough_MHz,rough_se_MHz,fringe_MHz,fringe_se_MHz,center_MHz",
            bath,
        ),
    ]:
        with (out / name).open("w", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(headline.split(","))
            w.writerows(rows)
    with gzip.GzipFile(filename=str(out / "spectra.csv.gz"), mode="wb", mtime=0) as f:
        import io

        with io.TextIOWrapper(f, encoding="ascii", newline="") as stream:
            w = csv.writer(stream, lineterminator="\n")
            w.writerow(
                [
                    "uuid",
                    "spin",
                    "bath_mK",
                    "axis",
                    "setting",
                    "frequency_Hz",
                    "probability",
                    "selected_shots",
                ]
            )
            w.writerows(spectra)
    print(len(spectra), "bins", len(centers), "lines", len(bath), "bath readings")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("build/spin-temperature"))
    parser.add_argument("--out", type=Path, default=HERE / "data")
    parser.add_argument("--line", choices=("rabi", "gaussian"), default="rabi")
    a = parser.parse_args()
    extract(a.source, a.out, a.line)
