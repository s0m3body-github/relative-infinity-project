"""Use the two-standard-deviation widths printed in Williams 1981, Tables 1 and 2."""

from typing import NamedTuple

from simulator.comparison import Reading, paired_report
from ... import readout, records
from .. import experiment, mixture
from ..channel_transfer import measurements as earlier, transfer
from . import heldout, measurements

LABELS = {
    "s1": ("2s method 1", "two_s", "cco_s"),
    "s2": ("2s method 2", "two_s", "cco_s"),
    "p": ("2p", "two_p", "cco_p"),
}


class Point(NamedTuple):
    angle: int
    label: str
    channel: str
    observed: float
    two_sd: float
    reference: float
    later_observed: float | None = None
    later_width: float | None = None


def points(observable):
    if observable == "photon":
        later = {
            (r["angle"], r["parameter"]): r
            for r in records.rows(readout.DATA / "correlations_2006.csv")
        }
        for r in records.rows(heldout.HERE / "data/williams1981_photon.csv"):
            for name in ("lam", "real"):
                q = later[r["angle_deg"], name]
                yield Point(
                    int(r["angle_deg"]),
                    name,
                    name,
                    float(r[name]),
                    float(r[name + "_2sd"]),
                    float(q["pecs"]),
                    float(q["value"]),
                    float(q["quoted"]),
                )
        return
    cco = {r["angle_deg"]: r for r in records.rows(earlier.HERE / "orbitals.csv")}
    for r in records.rows(heldout.HERE / "data/williams1981_counts.csv"):
        a = int(r["angle_deg"])
        optical = cco[r["angle_deg"]]
        if observable == "summed":
            yield Point(
                a,
                "summed",
                "excitation",
                float(r["summed"]),
                float(r["summed_2sd"]),
                float(optical["cco_s"]) + float(optical["cco_p"]),
            )
        elif observable == "orbitals":
            for key, (label, channel, ref) in LABELS.items():
                yield Point(
                    a,
                    label,
                    channel,
                    float(r[key]),
                    float(r[key + "_2sd"]),
                    float(optical[ref]),
                    float(optical[key]),
                    float(optical[key + "_se"]),
                )
        else:
            raise ValueError(f"Unknown Williams measurement {observable}")


def report(observable):
    rows = list(points(observable))
    readings = [
        Reading(f"{r.angle} deg, {r.label}", r.observed, r.two_sd / 2) for r in rows
    ]
    groups = [r.label for r in rows]

    def score(p):
        return records.grouped_score(p, readings, groups, 2, True)

    photon = observable == "photon"
    reference = records.CORRECTION if photon else experiment.OPTICAL
    criterion = {
        "photon": "All 14 unrevised Table 1 photon readings",
        "orbitals": "All 33 Table 2 resolved readings as printed",
        "summed": "All eleven present-experiment summed Table 2 cross sections",
    }[observable]
    report = paired_report(
        f"hydrogen-williams-{observable}-two-sd",
        ", ".join((earlier.WILLIAMS, reference, mixture.SOURCE)),
        criterion
        + " within one printed two-standard-deviation width of Williams (1981).",
        (
            "Published propagating exterior complex scaling, curve in corrected Fig. 1"
            if photon
            else "Published coupled-channel optical calculation, Bray, Madison and McCarthy"
        ),
        "normalized correlation" if photon else "Bohr radii squared per steradian",
        readings,
        score(
            [
                measurements.prediction(54.4, r.angle, transfer.TARGET)[r.channel]
                for r in rows
            ]
        ),
        score([r.reference for r in rows]),
        family=(
            "Electron–atom coincidences" if photon else "Electron–hydrogen collisions"
        ),
    )
    report["excitation_calibration"] = earlier.training_record()
    for p, r in zip(report["comparison"]["points"], rows, strict=True):
        p["printed_two_sd"] = r.two_sd
        if r.later_observed is not None:
            p.update(
                later_observed=r.later_observed,
                later_quoted_width=r.later_width,
                later_hajduch_inside=abs(p["hajduch"] - r.later_observed)
                <= r.later_width,
                later_standard_inside=abs(p["standard"] - r.later_observed)
                <= r.later_width,
            )
    return report
