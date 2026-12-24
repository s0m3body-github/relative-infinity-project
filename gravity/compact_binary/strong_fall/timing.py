"""Reproduce the two J0337 archives. Use NumPy for the measured timing fit."""

import argparse
import hashlib
import io
import json
import shutil
import tarfile
import urllib.request
from collections import Counter
from pathlib import Path

import numpy as np

ARCHIVES = {
    "archibald.tim": (
        "1241122",
        "tuned2_aligned_pulses_1400_nosun2_primary.tim",
        "b387a0c83cde7ab85942f4041c67337b",
    ),
    "archibald-residuals.csv": (
        "1241122",
        "tuned2_aligned_pulses_1400_nosun2_primary_residuals.csv",
        "f1f3094c8ce8245eff5cd2fec6e22f5d",
    ),
    "Analysis.tar.bz2": (
        "13899771",
        "Analysis.tar.bz2",
        "872aa3d26b06cd0d3e34cb5f954fa75b",
    ),
    "Data.tar.bz2": ("13899771", "Data.tar.bz2", "4969c83b4ac21a421ac3edbfac7efc5a"),
}


def inputs(directory, fetch):
    directory.mkdir(parents=True, exist_ok=True)
    for name, (record, key, md5) in ARCHIVES.items():
        path = directory / name
        if not path.exists() and fetch:
            url = f"https://zenodo.org/api/records/{record}/files/{key}/content"
            temp = directory / (name + ".part")
            with (
                urllib.request.urlopen(url, timeout=90) as src,
                temp.open("wb") as dest,
            ):
                shutil.copyfileobj(src, dest)
            with temp.open("rb") as src:
                if hashlib.file_digest(src, "md5").hexdigest() != md5:
                    raise ValueError(f"Incomplete or changed download {key}")
            temp.replace(path)
        with path.open("rb") as src:
            if hashlib.file_digest(src, "md5").hexdigest() != md5:
                raise ValueError(f"Archive checksum mismatch for {key}")


def archibald(directory):
    path = directory / "archibald-residuals.csv"
    with path.open() as src:
        names = src.readline().removeprefix("# ").strip().split(",\t")
        table = np.loadtxt(src, delimiter=",")
    by_name = dict(zip(names, table.T, strict=True))
    days = by_name["MJD (approx)"]
    phase = by_name["residual"]
    sigma = by_name["uncertainty (phase)"]
    sessions, telescopes = [], []
    with (directory / "archibald.tim").open() as src:
        if src.readline().strip() != "FORMAT 1":
            raise ValueError("Expected TEMPO2 arrivals")
        for i, line in enumerate(src):
            fields = line.split()
            flags = dict(zip(fields[5::2], fields[6::2], strict=True))
            # The CSV dates are barycentric. Test row identity using phase and uncertainty.
            if (
                abs(float(flags["-resid_phase"]) - phase[i]) > 1e-12
                or abs(float(flags["-uncert_phase"]) - sigma[i]) > 1e-12
                or abs(float(flags["-day_bary"]) + 55920 - days[i]) > 1e-7
            ):
                raise ValueError(
                    "The session record and derivative table are misaligned"
                )
            sessions.append(fields[0].split("/")[2])
            telescopes.append(fields[4])
    if len(days) != len(sessions):
        raise ValueError("Mismatched timing archives")
    derivatives = [k for k in names[3:] if k != "delta"]
    design = np.column_stack([by_name[k] for k in derivatives]) / sigma[:, None]
    d = by_name["delta"] * 1e-6 / sigma
    y = phase / sigma
    # Unit column norms allow orbital, spin and astrometric derivatives to share one SVD.
    u, s, _ = np.linalg.svd(
        design / np.linalg.norm(design, axis=0), full_matrices=False
    )
    use = s > s[0] * 1e-12
    basis = u[:, use]

    def project(z):
        return z - basis @ (basis.T @ z)

    h = project(d)
    denom = h @ h
    correction = (h @ project(y)) / denom
    whitened_residual = project(y) - correction * h
    # The authors' derivatives describe derivatives of the residual. Cancel a positive
    # coefficient by subtracting it from the archived parameter.
    grouped = {}
    for kind, group in (
        ("observing_session", sessions),
        ("90_day_block", np.floor((days - 55920) / 90).astype(int)),
    ):
        _, ix = np.unique(group, return_inverse=True)
        contributions = np.bincount(ix, weights=h * whitened_residual / denom)
        k = len(contributions)
        grouped[kind] = {
            "groups": k,
            "cluster_se_ppm": float(
                np.linalg.norm(contributions) * np.sqrt(k / (k - 1))
            ),
        }
    seconds_per_cycle = 1 / 365.95336
    signature = h * sigma * seconds_per_cycle * 1e9
    angle = (
        2
        * np.pi
        * (2 * (days - 55920.40771662) / 1.6293932 - (days - 56233.93512) / 327.25685)
    )
    harmonic = np.column_stack([np.ones(len(days)), np.cos(angle), np.sin(angle)])
    coeff = np.linalg.lstsq(harmonic / sigma[:, None], signature / sigma, rcond=None)[0]
    # An orbital fit absorbs part of a pure sinusoid too. Project both trial
    # harmonics through the identical fit before estimating its original amplitude.
    tone = project(harmonic[:, 1:] / sigma[:, None])
    recovered_tone = np.linalg.lstsq(tone, signature / sigma, rcond=None)[0]
    bin_id = np.floor((angle / (2 * np.pi) % 1) * 16).astype(int)
    weights = 1 / sigma**2
    bins = np.bincount(bin_id, weights=signature * weights) / np.bincount(
        bin_id, weights=weights
    )
    return {
        "arrivals": len(days),
        "telescopes": dict(sorted(Counter(telescopes).items())),
        "first_last_barycentric_mjd": [float(days.min()), float(days.max())],
        "nuisance_columns": derivatives,
        "rank": int(use.sum()),
        "harmonic_amplitude_ns_per_ppm": float(np.hypot(*coeff[1:])),
        "joint_harmonic_amplitude_ns_per_ppm": float(np.linalg.norm(recovered_tone)),
        "signature_weighted_rms_ns_per_ppm": float(
            np.sqrt(np.average(signature**2, weights=weights))
        ),
        "phase_binned_signature_ns_per_ppm": bins.tolist(),
        "update_to_archived_delta_ppm": float(-correction),
        "formal_independent_toa_se_ppm": float(1 / np.sqrt(denom)),
        "grouped_uncertainties": grouped,
        "unit_injection_recovery_ppm": float(h @ project(y + d) / denom - correction),
    }


def nancay(directory):
    results = {}
    with tarfile.open(directory / "Data.tar.bz2", "r|bz2") as archive:
        for entry in archive:
            if entry.name.endswith("_clipped.tim"):
                days = [
                    float(f[2])
                    for line in archive.extractfile(entry)
                    if (f := line.split()) and f[0].startswith(b"nuppi_")
                ]
                results["arrivals"] = len(days)
                results["first_last_topocentric_mjd"] = [min(days), max(days)]
    runs = {f"Analysis/Synthesis/MCMC-{key}SEP.npz": key for key in ("PL3", "planet")}
    with tarfile.open(directory / "Analysis.tar.bz2", "r|bz2") as archive:
        for entry in archive:
            if entry.name in runs:
                with np.load(
                    io.BytesIO(archive.extractfile(entry).read()), allow_pickle=False
                ) as arrays:
                    sample = arrays["SEP_D"] * 1e6
                results[runs[entry.name]] = {
                    "retained_draws": len(sample),
                    "mean_ppm": float(np.mean(sample)),
                    "equal_tail_95_ppm": np.quantile(sample, [0.025, 0.975]).tolist(),
                    "abs_95_ppm": float(np.quantile(np.abs(sample), 0.95)),
                }
    if set(results) != {"arrivals", "first_last_topocentric_mjd", "PL3", "planet"}:
        raise ValueError("Missing source records")
    return results


def plot(result, path):
    import matplotlib.pyplot as plt

    from .records import fall_floor

    fig, (signal, prediction) = plt.subplots(
        1, 2, figsize=(9.4, 3.8), layout="constrained"
    )
    phase = (np.arange(16) + 0.5) / 16
    signal.axhline(0, color="0.75", lw=1)
    signal.plot(
        phase,
        result["archibald"]["phase_binned_signature_ns_per_ppm"],
        "o-",
        color="#197372",
    )
    signal.set(
        xlabel="Phase of the differential-fall signal (cycles)",
        ylabel="Timing response (ns per ppm)",
        title="Pulse times after refitting the orbit",
        xlim=(0, 1),
    )
    ns = np.arange(1, 7)
    lower = [float(fall_floor(int(n)).low * 10**6) for n in ns]
    prediction.plot(
        ns, lower, "o-", color="#933b23", label="Minimum allowed by material model"
    )
    for value, label, style in [
        (2.60, "2018 three telescopes", "--"),
        (2.29, "Nançay red noise", ":"),
        (1.46, "Nançay planet", "-."),
    ]:
        prediction.axhline(value, ls=style, lw=1.2, color="#394965", label=label)
    prediction.set(
        yscale="log",
        xlabel="Number of equal material transfers",
        ylabel="Differential fall (ppm)",
        title="Lower prediction and 95% upper limits",
        xticks=ns,
    )
    prediction.legend(frameon=False, fontsize=8)
    for ax in (signal, prediction):
        ax.spines[["top", "right"]].set_visible(False)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=Path("build/strong-fall"))
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Download missing public archives and verify the four MD5 values",
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--figure", type=Path, help="Draw the timing signature and the model floors"
    )
    args = parser.parse_args()
    inputs(args.archive, args.fetch)
    result = {"archibald": archibald(args.archive), "nancay": nancay(args.archive)}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if args.figure:
        plot(result, args.figure)


if __name__ == "__main__":
    main()
