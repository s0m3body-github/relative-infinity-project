"""Plot the measured three-cloud phase, two future pulse settings and the Stanford check."""

import json
from pathlib import Path


def main():
    import matplotlib.pyplot as plt
    import numpy as np

    job = "50885d4697b8445a84840717d0fac53d"
    packet = json.loads(
        (Path("build/brain-compute/results") / (job + ".json")).read_text()
    )
    if packet["run"]["id"] != job:
        raise ValueError("Unexpected Brain evidence.")
    data = packet["files"]["rubidium-return-validation.json"]["data"]
    cal = data["curvature"]
    prompt = data["forecasts"][0]
    matches = [
        r
        for r in data["forecasts"]
        if r["selection"] == "22 pointwise"
        and abs(r["nominal_minus_observed_rad"]) + r["numerical_allowance_rad"]
        < 2 * cal["se_rad"]
    ]
    fig, (phase, survey) = plt.subplots(
        1, 2, figsize=(11, 4.8), width_ratios=(1.35, 1), layout="constrained"
    )
    colors = ("#64727d", "#007a70", "#98465e")
    phases = [prompt, *matches]
    labels = [
        "Prompt scalar",
        *(f'{1000*r["half_period_s"]:.1f} ms half-period' for r in matches),
    ]
    base = np.array(
        [v["phase_rad"] for v in prompt["prospective_timings"]]
        + [prompt["nominal_curvature_rad"]]
    )
    for r, label, color in zip(phases, labels, colors, strict=True):
        y = np.array(
            [v["phase_rad"] for v in r["prospective_timings"]]
            + [r["nominal_curvature_rad"]]
        )
        phase.plot(
            [150, 155, 160],
            1000 * (y - base),
            marker="o",
            color=color,
            label=label,
            lw=1.6,
        )
    phase.errorbar(
        160,
        (cal["observed_rad"] - base[-1]) * 1000,
        yerr=1000 * cal["se_rad"],
        color="black",
        marker="o",
        mfc="white",
        capsize=4,
        ls="none",
        label="2015 observation ±1 SE",
    )
    phase.scatter(
        160,
        1000 * (cal["published_apparatus_rad"] - base[-1]),
        marker="D",
        s=27,
        color="#bc7f0e",
        label="Published apparatus at 160 ms",
    )
    phase.set(
        title="Florence, three-cloud phase",
        xlabel="Pulse spacing (ms)",
        ylabel="Phase above nominal prompt calculation (mrad)",
        xlim=(149.5, 161.4),
        xticks=[150, 155, 160],
    )
    phase.legend(frameon=False, fontsize=8, loc="best")
    limits = [
        r["two_reading_bound"]["minimum_largest_absolute_stat_pull"] for r in phases
    ]
    survey.barh(range(len(labels)), limits, color=colors, height=0.47)
    survey.axvline(2, color="black", linestyle="--", lw=1)
    for i, val in enumerate(limits):
        survey.text(
            val + 0.045, i, f"≥{np.floor(val*100)/100:.2f}", va="center", fontsize=9
        )
    survey.set(
        title="Stanford, shared 5 mm placement",
        xlabel="Lower bound on largest absolute residual\n(statistical standard errors)",
        yticks=range(len(labels)),
        yticklabels=["Prompt scalar", *(s.split(" half")[0] for s in labels[1:])],
        xlim=(0, max(limits) + 0.65),
    )
    survey.invert_yaxis()
    for ax in (phase, survey):
        ax.spines[["top", "right"]].set_visible(False)
    dest = Path("build/phase-memory/pulse-test.png")
    dest.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(dest, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
