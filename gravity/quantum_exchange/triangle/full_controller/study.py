"""Reproduce the full controller closure, contrast and supplementary waveform tests."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .dynamics import Circuit, DT, driven

HERE = Path(__file__).resolve().parent
PHASE = np.pi / 2
TIMES = np.arange(664) * float(DT)
WINDOWS = {"first": (TIMES <= 300), "later": (TIMES > 300)}
SITES = ("Q1", "Q2", "Q3")


def data(filename="figure_s3.csv"):
    cube = np.full((len(TIMES), 3, 3), np.nan)
    with (HERE / filename).open() as f:
        for row in csv.DictReader(f):
            cube[int(row["column"]), int(row["site"]) - 1] = [
                float(row[k]) for k in ("population", "graphic_low", "graphic_high")
            ]
    return cube.transpose(2, 0, 1)


def ripple(p):
    y = np.full_like(p, np.nan)
    y[3:-3] = (2 * p[3:-3] - p[:-6] - p[6:]) / 4
    return y


def ripple_bounds(lo, hi):
    lower, upper = [np.full_like(lo, np.nan) for _ in range(2)]
    lower[3:-3] = (2 * lo[3:-3] - hi[:-6] - hi[6:]) / 4
    upper[3:-3] = (2 * hi[3:-3] - lo[:-6] - lo[6:]) / 4
    return lower, upper


def save(path, header, rows):
    with path.open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def simulate():
    runs = {}
    for n in (12, 24):
        for reduced in (False, True):
            mode = "resonant" if reduced else "full"
            circuit = Circuit(n, resonant=reduced)
            for kind in ("fixed", "locked"):
                key = f"{kind}-{n}-{mode}"
                runs[key] = circuit.evolve(circuit.packet(PHASE, kind), DT, 663)
    return runs


def references(out):
    references = {
        "locked-full": driven(TIMES, PHASE),
        "resonant": driven(TIMES, PHASE, resonant=True),
        "locked-quarter": driven(TIMES, PHASE, common=np.pi / 2),
        "locked-author-rate": driven(TIMES, PHASE, modulation_mhz=4.1),
    }
    samples = np.array(
        [driven(TIMES, PHASE, common=t) for t in np.arange(16) * np.pi / 16]
    )
    references["averaged-full"] = samples.mean(axis=0)
    observed = ripple(data()[0])
    difference = np.asarray([ripple(p) - observed for p in samples])
    scores = {
        window: np.nanmean(difference[:, mask] ** 2, axis=(1, 2)) ** 0.5
        for window, mask in WINDOWS.items()
    }
    choice = int(np.argmin(scores["first"]))
    references["early-selected-phase"] = samples[choice]
    save(
        out / "phase_sensitivity.csv",
        ("common_phase_over_pi", "first_rms", "later_rms", "selected_on_first"),
        [
            (i / 16, scores["first"][i], scores["later"][i], i == choice)
            for i in range(16)
        ],
    )

    print(
        "8 vs 16 phase samples, max probability difference",
        abs(samples[::2].mean(axis=0) - samples.mean(axis=0)).max(),
    )
    return references


def diagnostics(out, runs, refs):
    obs, lo, hi = data()
    fobs = ripple(obs)
    flo, fhi = ripple_bounds(lo, hi)
    models = {key: rec[:, :3] for key, rec in runs.items()}
    models.update({f"drive-{key}": v for key, v in refs.items()})
    scores = []
    for name, p in models.items():
        fp = ripple(p)
        for window, time_mask in WINDOWS.items():
            for portion, mask in (
                ("all", np.broadcast_to(time_mask[:, None], obs.shape)),
                ("low", time_mask[:, None] & (refs["resonant"] < 0.20)),
            ):
                raw = np.where(mask, p - obs, np.nan)
                dif = np.where(mask, fp - fobs, np.nan)
                scores.append(
                    (
                        name,
                        window,
                        portion,
                        np.isfinite(raw).sum(),
                        np.nanmean(raw**2) ** 0.5,
                        np.isfinite(dif).sum(),
                        np.nanmean(dif),
                        np.nanmean(dif**2) ** 0.5,
                        *np.nanmean(dif**2, axis=0) ** 0.5,
                    )
                )
    save(
        out / "scores.csv",
        (
            "model",
            "window",
            "portion",
            "raw_count",
            "raw_rms",
            "ripple_count",
            "ripple_bias",
            "ripple_rms",
            *SITES,
        ),
        scores,
    )
    pairs = []
    signed = []
    for kind, ref in (("fixed", "averaged-full"), ("locked", "locked-full")):
        finite = runs[f"{kind}-24-full"][:, :3]
        standard = refs[ref]
        for window, mask in WINDOWS.items():
            for name, p, rwa in (
                ("finite", finite, runs[f"{kind}-24-resonant"][:, :3]),
                ("driven", standard, refs["resonant"]),
            ):
                x, y = ripple(p)[mask], ripple(rwa)[mask]
                d = x - y
                central = d * (x + y - 2 * fobs[mask])
                ends = [d * (x + y - 2 * bound[mask]) for bound in (flo, fhi)]
                pairs.append(
                    (
                        kind,
                        window,
                        name,
                        np.nanmean(central),
                        np.nanmean(np.minimum(*ends)),
                        np.nanmean(np.maximum(*ends)),
                    )
                )
        ff, fs = ripple(finite), ripple(standard)
        for k, s in zip(*np.where(np.isfinite(fobs))):
            fv, sv = ff[k, s], fs[k, s]
            signed.append(
                (
                    kind,
                    k,
                    TIMES[k],
                    SITES[s],
                    fobs[k, s],
                    flo[k, s],
                    fhi[k, s],
                    fv,
                    sv,
                    fv - fobs[k, s],
                    sv - fobs[k, s],
                    fv - sv,
                )
            )
    save(
        out / "paired_mse.csv",
        (
            "preparation",
            "window",
            "model",
            "full_minus_resonant_mse",
            "graphic_min",
            "graphic_max",
        ),
        pairs,
    )
    save(
        out / "ripple_residuals.csv",
        (
            "preparation",
            "column",
            "ns",
            "site",
            "observed",
            "graphic_low",
            "graphic_high",
            "finite",
            "standard",
            "finite_minus_observed",
            "standard_minus_observed",
            "finite_minus_standard",
        ),
        signed,
    )


def check_published_fit(out, refs):
    obs = data()[0]
    fit = data("figure_s3_fit.csv")[0]
    rows = []
    for window, times in WINDOWS.items():
        for operation in ("population", "ripple"):
            observed, fitted, reduced, full = (
                ripple(v) if operation == "ripple" else v
                for v in (obs, fit, refs["resonant"], refs["locked-author-rate"])
            )
            mask = times[:, None] & np.isfinite(observed) & np.isfinite(fitted)
            rms = lambda v: np.mean(v[mask] ** 2) ** 0.5
            rows.append(
                (
                    window,
                    operation,
                    mask.sum(),
                    rms(fitted - observed),
                    rms(reduced - observed),
                    rms(full - observed),
                    rms(full - fitted),
                )
            )
    save(
        out / "published_fit_check.csv",
        (
            "window",
            "observable",
            "count",
            "published_fit_vs_data",
            "nominal_resonant_vs_data",
            "reconstructed_4p1_full_vs_data",
            "reconstructed_4p1_full_vs_published_fit",
        ),
        rows,
    )


def contrasts(out):
    with (HERE.parent / "comparison.csv").open() as f:
        earlier = list(csv.DictReader(f))
    fixed = Circuit(128, band=32)
    locked = Circuit(24)
    rows = []
    ledger = []
    for order, sign in enumerate((1, 0, -1)):
        phase = sign * PHASE
        t = np.arange(101) * 2.0
        av = np.mean(
            [driven(t, phase, common=x) for x in np.arange(16) * np.pi / 16], axis=0
        )
        for kind, circuit, ref in (
            ("fixed", fixed, av),
            ("locked", locked, driven(t, phase)),
        ):
            r = circuit.evolve(circuit.packet(phase, kind), 2, 100)
            for i in (50, 100):
                row = earlier[2 * order + i // 50 - 1]
                obs = float(row["observed"])
                d = r[i, 2] - r[i, 1]
                s = ref[i, 2] - ref[i, 1]
                rows.append(
                    (
                        kind,
                        sign,
                        2 * i,
                        obs,
                        float(row["hajduch"]),
                        d,
                        s,
                        d - obs,
                        s - obs,
                        d - s,
                    )
                )
                ledger.append((kind, sign, 2 * i, *r[i], sum(r[i, 7:])))
    save(
        out / "contrasts.csv",
        (
            "packet",
            "phase_quarters",
            "ns",
            "observed",
            "original_finite",
            "finite",
            "standard",
            "finite_minus_observed",
            "standard_minus_observed",
            "finite_minus_standard",
        ),
        rows,
    )
    save(
        out / "energy.csv",
        (
            "packet",
            "phase_quarters",
            "ns",
            *SITES,
            "bare_A",
            "bare_B",
            "resonant",
            "counter",
            "sites_with_bonds",
            "A_with_bonds",
            "B_with_bonds",
            "total_change",
        ),
        ledger,
    )


def figure(out, runs, refs):
    obs, lo, hi = data()
    fr = ripple(obs)
    fig, axes = plt.subplots(2, 1, figsize=(8, 5.4), layout="constrained")
    plot = TIMES <= 300
    axes[0].plot(
        TIMES[plot],
        obs[plot, 2],
        ".",
        color="#535a65",
        ms=3,
        label="Published bright marks",
    )
    for name, values, c in (
        ("Fixed total, full", runs["fixed-24-full"], "#0b6691"),
        ("Trigger-locked, full", runs["locked-24-full"], "#c15c28"),
    ):
        axes[0].plot(TIMES[plot], values[plot, 2], color=c, lw=1.2, label=name)
    axes[0].set(ylabel="Q3 population", xlim=(0, 300), ylim=(-0.04, 1.04))
    axes[0].legend(
        frameon=False,
        fontsize=9,
        ncol=3,
        loc="lower left",
        bbox_to_anchor=(0, 1.01),
        borderaxespad=0,
    )
    plot = (TIMES >= 30) & (TIMES <= 120)
    lower, upper = ripple_bounds(lo, hi)
    axes[1].vlines(TIMES[plot], lower[plot, 2], upper[plot, 2], color="#a4a9b0", lw=1)
    axes[1].plot(TIMES[plot], fr[plot, 2], ".", color="#535a65", ms=4)
    for key, c in (("fixed-24-full", "#0b6691"), ("locked-24-full", "#c15c28")):
        axes[1].plot(TIMES[plot], ripple(runs[key][:, :3])[plot, 2], color=c, lw=1.3)
    axes[1].plot(
        TIMES[plot],
        ripple(refs["resonant"])[plot, 2],
        "--",
        color="#403a3e",
        lw=1,
        label="Resonant reference",
    )
    axes[1].set(
        ylabel="Q3 ripple (probability)",
        xlabel="Time after preparation (ns)",
        xlim=(30, 120),
    )
    axes[1].legend(frameon=False, fontsize=9)
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(out / "circulation.png", dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/triangle-full/report"))
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    runs = simulate()
    for key, r in runs.items():
        norm_error = abs(r[:, :3].sum(axis=1) - 1).max()
        closure_error = abs(r[:, 7:].sum(axis=1)).max()
        print(key, "max norm and energy errors", norm_error, closure_error)
        if max(norm_error, closure_error) > 1e-9:
            raise ArithmeticError("Norm or energy closure error")
    refs = references(out)
    diagnostics(out, runs, refs)
    check_published_fit(out, refs)
    contrasts(out)
    figure(out, runs, refs)


if __name__ == "__main__":
    main()
