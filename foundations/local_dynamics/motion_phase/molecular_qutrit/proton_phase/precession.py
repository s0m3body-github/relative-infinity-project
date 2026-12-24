"""Forecast a withheld echo quadrature from the precession measured by a separate pulse."""

import argparse
import csv
import gzip
import io
from math import tau
from pathlib import Path


import numpy as np

from ..phase_scan.scans import write
from . import extract, study


def run(root, out):
    out.mkdir(exist_ok=True, parents=True)
    data = study.readings()
    result = []
    freqs = []
    wave_records = []
    patterns = []
    for run, paths in extract.files(root, False).items():
        if "-echo-" not in run:
            continue

        def read(name):
            # extract.files has verified these release bytes against the tag.
            return (
                np.fromfile(paths[name], dtype="<c8", offset=32)
                .reshape(-1, 128, 4096)
                .astype(np.complex128)
                .conj()
            )

        ref = read("data1Pulse.2d")[0]
        signal = read("data.3d")
        spectra = abs(np.fft.fft(ref, axis=-1))
        indices = np.argmax(spectra, axis=1)
        bins = np.arange(len(indices))
        left, center, right = [
            np.log(spectra[bins, (indices + j) % 4096]) for j in (-1, 0, 1)
        ]
        fractional = 0.5 * (left - right) / (left - 2 * center + right)
        if not np.all(abs(fractional) <= 0.5):
            raise ValueError("Invalid local maximum in reference spectrum")
        frequencies = np.fft.fftfreq(4096, 0.0002)[indices]
        refined = frequencies + fractional / (4096 * 0.0002)
        select = {
            (r["group"], r["source"]): r for r in study.referenced(run, data[run], [0])
        }
        for g, freq in enumerate(frequencies):
            freqs.append(
                dict(
                    run=run,
                    group=g,
                    reference_hz=freq,
                    refined_hz=refined[g],
                    bin_hz=1 / (4096 * 0.0002),
                )
            )
            if g % 4 == 0:
                continue
            plus = (signal[0, g] - signal[2, g]) / 2
            minus = (signal[1, g] - signal[3, g]) / 2
            trace = (plus + minus) / 2
            noise = (plus - minus) / 2
            cycle = signal[:, g, :32]
            h, k = study.opposed(cycle)
            gram_h = np.vdot(h, h).real
            gram_k = np.vdot(k, k).real
            cross = np.vdot(h, k).real
            emin, emax = np.linalg.eigvalsh([[gram_h, cross], [cross, gram_k]])
            patterns.append(
                dict(
                    run=run,
                    group=g,
                    ratio=float(np.sqrt(max(0, emin) / emax)),
                    pair_mse=float(
                        np.mean(abs(study.fourth(cycle[:3], "pair") - cycle[3]) ** 2)
                    ),
                    quarter_mse=float(
                        np.mean(abs(study.fourth(cycle[:3], "quarter") - cycle[3]) ** 2)
                    ),
                    reverse_mse=float(
                        np.mean(abs(study.fourth(cycle[:3], "reverse") - cycle[3]) ** 2)
                    ),
                    duplication_mse=float(np.mean(abs(cycle[0] - cycle[1]) ** 2)),
                )
            )
            for j, (z, d) in enumerate(zip(trace[:32], noise[:32], strict=True)):
                wave_records.append(
                    (
                        run,
                        g,
                        j,
                        freq,
                        refined[g],
                        frequencies[0],
                        z.real,
                        z.imag,
                        d.real,
                        d.imag,
                    )
                )
            for n in (16, 32, 64):
                for ch in study.CHANNELS:
                    dest = study.other(ch)
                    sref = select[g, ch]
                    target = study.component(trace[:n].mean(), dest)
                    row = dict(
                        run=run,
                        group=g,
                        samples=n,
                        source=ch,
                        scalar_selected=sref["conditioned"],
                        hz=freq,
                        observed=target,
                        observed_wave_ms=float(
                            np.mean(study.component(trace[:n], dest) ** 2)
                        ),
                        scalar=sref["prediction"] if n == 32 else "",
                        duplicate_noise=study.component(noise[:n].mean(), dest),
                    )
                    for key, f in (
                        ("tracked", freq),
                        ("frozen", frequencies[0]),
                        ("refined", refined[g]),
                    ):
                        try:
                            pred, gain = study.time_forecast(
                                study.component(trace[:n], ch), tau * 0.0002 * f, ch
                            )
                            replica, _ = study.time_forecast(
                                study.component(noise[:n], ch), tau * 0.0002 * f, ch
                            )
                            wave = study.waveform(
                                study.component(trace[:n], ch), tau * 0.0002 * f, ch
                            )
                            row[key + "_wave_mse"] = float(
                                np.mean((wave - study.component(trace[:n], dest)) ** 2)
                            )
                            row[key] = pred
                            row[key + "_gain"] = gain
                            row[key + "_minus_observed"] = pred - target
                            row[key + "_noise"] = replica - row["duplicate_noise"]
                        except ValueError:
                            for field in (
                                "",
                                "_gain",
                                "_minus_observed",
                                "_noise",
                                "_wave_mse",
                            ):
                                row[key + field] = ""
                    if n == 32 and abs(target - sref["observed"]) > 1e-10:
                        raise ValueError(
                            "Measured window disagrees with archive reduction"
                        )
                    result.append(row)
    with (out / "echo_samples.csv.gz").open("wb") as file, gzip.GzipFile(
        fileobj=file, filename="", mode="wb", mtime=0
    ) as compressed, io.TextIOWrapper(compressed, newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "run",
                "group",
                "sample",
                "hz",
                "refined_hz",
                "frozen_hz",
                "i",
                "q",
                "difference_i",
                "difference_q",
            )
        )
        writer.writerows(wave_records)
    write(out / "wave_phase_patterns.csv", patterns)
    write(out / "precession.csv", result)
    write(out / "frequencies.csv", freqs)
    summaries = []
    for run in sorted(set(r["run"] for r in result)):
        for n in (16, 32, 64):
            for src in ("i", "q", "selected"):
                z = [
                    r
                    for r in result
                    if r["run"] == run
                    and r["samples"] == n
                    and (
                        r["scalar_selected"]
                        if src == "selected"
                        else r["source"] == src
                    )
                ]
                common = [r for r in z if r["tracked"] != "" and r["frozen"] != ""]
                keys = ["tracked", "frozen", "refined"] + (
                    ["scalar"] if n == 32 else []
                )
                d = study.diagnostics(common, keys)
                d.update(
                    {
                        key
                        + "_wave_rms": float(
                            np.sqrt(np.mean([r[key + "_wave_mse"] for r in common]))
                        )
                        for key in ("tracked", "frozen", "refined")
                    }
                )
                d["observed_wave_rms"] = float(
                    np.sqrt(np.mean([r["observed_wave_ms"] for r in common]))
                )
                refined_rows = [r for r in z if r["refined"] != ""]
                stable = [r for r in common if r["tracked_gain"] <= 1]
                extra = dict(
                    refined_n=len(refined_rows),
                    refined_all_rms=study.error(refined_rows, "refined"),
                    stable_n=len(stable),
                    stable_tracked_rms=study.error(stable, "tracked") if stable else "",
                    stable_frozen_rms=study.error(stable, "frozen") if stable else "",
                )
                summaries.append(
                    dict(
                        run=run,
                        samples=n,
                        source=src,
                        unresolved=len(z) - len(common),
                        high_gain=sum(r["tracked_gain"] > 1 for r in common),
                        max_gain=max(r["tracked_gain"] for r in common),
                        noise_rms=study.rms([r["tracked_noise"] for r in common]),
                        **extra,
                        **d
                    )
                )
    fields = dict.fromkeys(k for r in summaries for k in r)
    write(
        out / "precession_summary.csv",
        [{k: r.get(k, "") for k in fields} for r in summaries],
    )

    delays = []
    for run in sorted(set(r["run"] for r in result)):
        for start in range(0, 128, 32):
            rows = [
                r
                for r in result
                if r["run"] == run
                and r["samples"] == 32
                and r["scalar_selected"]
                and start <= r["group"] < start + 32
                and r["tracked"] != ""
            ]
            delays.append(
                dict(
                    run=run,
                    first_delay_index=start,
                    common_count=len(rows),
                    measured_wave_rms=float(
                        np.sqrt(np.mean([r["observed_wave_ms"] for r in rows]))
                    ),
                    tracked_wave_rms=float(
                        np.sqrt(np.mean([r["tracked_wave_mse"] for r in rows]))
                    ),
                    frozen_wave_rms=float(
                        np.sqrt(np.mean([r["frozen_wave_mse"] for r in rows]))
                    ),
                    tracked_beats_frozen_count=sum(
                        r["tracked_wave_mse"] < r["frozen_wave_mse"] for r in rows
                    ),
                )
            )
    write(out / "by_delay.csv", delays)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    run(a.root, a.out)
