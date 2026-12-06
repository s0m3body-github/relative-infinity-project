"""Chronological holdout from the JPL silica analyzer, with the original tabulated polarizations."""

from bisect import bisect_left
import csv
from functools import cache
from . import detector, emission, study
from ... import readout
from .. import mixture
from ..material_channels import measurements
from simulator.comparison import Reading, paired_report

SOURCE = "James, Slevin, Dziczek and McConkey, JPL preprint 96-1686, Table I p. 17 and Appendix, https://ntrs.nasa.gov/citations/20060036758; later journal article doi:10.1103/PhysRevA.57.1787"
BORN = "hydrogen-jpl-polarization-born"
CCC = "hydrogen-jpl-polarization-ccc"


@cache
def table():
    with (detector.DATA / "jpl-polarization.csv").open() as stream:
        return {
            float(r.pop("energy_eV")): {
                key: float(v) if v else None for key, v in r.items()
            }
            for r in csv.DictReader(stream)
        }


def ccc_at(e):
    data = table()
    if data[e]["ccc"] is not None:
        return data[e]["ccc"], [e, e]
    energies = sorted(k for k, r in data.items() if r["ccc"] is not None)
    i = bisect_left(energies, e)
    lo, hi = energies[i - 1 : i + 1]
    return data[lo]["ccc"] + (e - lo) / (hi - lo) * (
        data[hi]["ccc"] - data[lo]["ccc"]
    ), [lo, hi]


def axial(p):
    direct = p / (1 - study.FRACTION)
    return (1 + 4 * direct / (emission.retention() * (3 - direct))) / 3


@cache
def report(reference):
    g = measurements.calibration(34, "mixed")
    return score_detector(
        reference,
        lambda e: study.prediction(34, "mixed", g, e),
        study.report(study.POLARIZATION)["material_calibration"],
    )


def score_detector(reference, prediction, material_calibration):
    if reference not in ("born", "ccc"):
        raise ValueError(reference)
    rows = []
    for e in (50, 100, 200):
        data = table()[e]
        central = data["polarization"]
        delta = data["width_high"]
        lo, hi = central - 2 * delta, central + 2 * delta
        q = prediction(e)
        s = q["models"]["spin"]
        calc, bracket = ccc_at(e)
        born = (1 - study.FRACTION) * emission.direct(
            *readout.archive(detector.DATA / f"magnetic34-{e}.json")["hydrogen_born"][
                "512"
            ],
            emission.retention(),
        )[0]
        direct = s["direct_polarization"]
        allowed = sorted([1 - lo / direct, 1 - hi / direct])
        rows.append(
            dict(
                energy=e,
                observed=central,
                lower=central - delta,
                upper=central + delta,
                acceptance_lower=lo,
                acceptance_upper=hi,
                reported_width_range=[data["width_low"], delta],
                finite=s["polarization"],
                born=born,
                ccc=calc,
                ccc_bracket=bracket,
                ccc_endpoints=[table()[x]["ccc"] for x in bracket],
                ccc_if_direct_then_diluted=(1 - study.FRACTION) * calc,
                allowed_isotropic_fraction=[max(0.0, allowed[0]), min(1.0, allowed[1])],
                axial_fraction=q["populations"]["2p"][0] / q["integrated"]["2p"],
                required_axial_fraction=[axial(lo), axial(hi)],
            )
        )
    obs = [
        Reading(
            f"{q['energy']} eV",
            q["observed"],
            q["reported_width_range"][0] if q["energy"] != 200 else None,
        )
        for q in rows
    ]
    finite = [q["finite"] for q in rows]
    ref = [q[reference] for q in rows]
    r = paired_report(
        BORN if reference == "born" else CCC,
        SOURCE + ", " + mixture.SOURCE,
        "All three silica-analyzer polarizations within two source widths, using the wider transcription bound at 200 eV.",
        (
            "Exact-hydrogen plane-wave Born excitation with the same spin evolution and 2% directional cascade"
            if reference == "born"
            else "CCC polarization as tabulated by James et al., interpolated only at 50 eV"
        ),
        "polarization fraction",
        obs,
        measurements.score(finite, rows),
        measurements.score(ref, rows),
        family="Electron–hydrogen collisions",
    )
    prior = study.report(study.POLARIZATION)
    r["material_calibration"] = material_calibration
    r["detector_calibration"] = prior["detector_calibration"]
    for p, q in zip(r["comparison"]["points"], rows, strict=True):
        p.update(
            q,
            finite_bars=mixture.signed_error(q["finite"], q),
            reference_bars=mixture.signed_error(q[reference], q),
        )
    return r
