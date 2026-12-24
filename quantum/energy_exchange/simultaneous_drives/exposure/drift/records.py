"""Test whether a common pulse exposure curve plus constant run offsets explains five spins."""

import json
from pathlib import Path

from simulator.evidence import Reading, Score, paired_report

DATA = Path(__file__).parent / "data"


def report(directory=DATA):
    fits = json.loads((directory / "fits.json").read_text())
    archive = json.loads((directory / "readouts.json").read_text())
    keys = [str(q) for q in range(1, 6)]
    obs = [
        Reading("Q" + k, fits[k]["rabi"]["value_kHz"], fits[k]["rabi"]["se_kHz"])
        for k in keys
    ]
    chi = sum((y.value / y.standard_error) ** 2 for y in obs)
    score = Score(
        [0.0] * 5,
        chi <= 11.070498,
        {"chi_square": chi, "dof": 5, "chi_square_95pct": 11.070498},
    )
    out = paired_report(
        "spin-matched-exposure",
        "Undseth et al., PRX Fig. 3 and Zenodo v2 shot voltages",
        "Five plotted double differences are jointly consistent with zero at 95% under independent conditional spectral errors.",
        "Common spectroscopy response to programmed exposure plus one constant offset per run",
        "kHz",
        obs,
        score,
        score,
        family="Spin thermometry",
    )
    sensitivity = {}
    for line in ("rabi", "gaussian"):
        a = [fits[k][line] for k in keys]
        sensitivity[line] = {
            "spectral_chi2": sum((v["value_kHz"] / v["se_kHz"]) ** 2 for v in a),
            "block_jackknife_chi2": sum(
                (v["value_kHz"] / v["jackknife_se_kHz"]) ** 2 for v in a
            ),
            "after_linear_drift_chi2": sum(
                (v["after_linear_drift_kHz"] / v["after_linear_drift_se_kHz"]) ** 2
                for v in a
            ),
            "by_spin": {
                "Q" + k: {s: v for s, v in fits[k][line].items() if s != "spectra"}
                for k in fits
            },
        }
    out.update(
        sensitivity=sensitivity,
        diagnostic_spin="Q6, whose high-duration setting was omitted from the published plot",
        audited_repetitions=sum(
            x["raw_shape"][0] * x["raw_shape"][1] * x["raw_shape"][2]
            for x in archive.values()
        ),
        audited_selection_bins=sum(x["compared_count_bins"] for x in archive.values()),
        audited_readouts=sum(x["compared_readout_bins"] for x in archive.values()),
        selected_mismatches=sum(
            x["selected_mismatched_bins"] for x in archive.values()
        ),
        readout_mismatches=sum(x["flip_mismatched_bins"] for x in archive.values()),
    )
    return out
