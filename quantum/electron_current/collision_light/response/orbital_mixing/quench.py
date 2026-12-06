"""Kauppila, Ott and Fite's polarization-corrected metastable yield including cascades."""

import gzip
import json
from functools import cache
from math import pi
from simulator.comparison import Reading, Score, paired_report
from ... import readout
from .. import mixture
from ..material_channels import model, measurements, n3
from .contact import DATA
from .figure import observations
from . import ccc

SOURCE = "Kauppila, Ott and Fite (1970), Phys. Rev. A 1, 1099, doi:10.1103/PhysRevA.1.1099. Author report NASA-CR-106653 (1969), Eqs. 7 and 9 and Fig. 6, https://ntrs.nasa.gov/citations/19700001322"
CASCADE = 0.23


@cache
def extra(count):
    with gzip.open(DATA / f"open{count}-55.json.gz", "rt") as f:
        return json.load(f)


@cache
def orbitals(count, kind, g, energy, order=224):
    d = readout.archive(DATA / f"quench{count}-{energy}.json")
    if energy == 55:
        data = extra(count)
        blocks = {}
        for J, rows in d["born"].items():
            waves, _ = model.update(
                data, data["partials"]["55.0"][J], kind, g, dipole=data["dipoles"][J]
            )
            blocks[int(J)] = [(a, j, waves[a, j], first) for a, j, first in rows]
    else:
        blocks = n3.assemble_outgoing(count, kind, g, d)
    proj = d["projectors"][str(order)]
    integrated = n3.projected_totals(d, proj, blocks)
    born = {
        f"{l+i+1}{'spd'[l]}": proj["born_totals"][key]
        for key, (l, i) in d["targets"].items()
    }
    return dict(integrated=integrated, born=born)


def yield_in_plot_units(q):
    return (q["2s"] + CASCADE * q["3p"]) / pi


def predictions(count, kind, g, energies=(55, 100, 200)):
    result = []
    for energy in energies:
        values = orbitals(count, kind, g, energy)
        result.append(
            dict(
                energy=energy,
                **values,
                quench=yield_in_plot_units(values["integrated"]),
                direct_born=yield_in_plot_units(values["born"]),
                quadrature_change=yield_in_plot_units(
                    orbitals(count, kind, g, energy, 144)["integrated"]
                )
                - yield_in_plot_units(values["integrated"]),
            )
        )
    return result


def score(values, rows):
    z = [
        mixture.signed_error(
            v, dict(observed=r["observed"], lower=r["low"], upper=r["high"])
        )
        for v, r in zip(values, rows, strict=True)
    ]
    scale_low = max(
        v / (2 * r["high"] - r["observed"]) for v, r in zip(values, rows, strict=True)
    )
    scale_high = min(
        v / (2 * r["low"] - r["observed"]) for v, r in zip(values, rows, strict=True)
    )
    return Score(
        values,
        all(abs(s) <= 2 for s in z),
        dict(
            within_two=sum(abs(s) <= 2 for s in z),
            maximum_bars=max(map(abs, z)),
            total=len(z),
            shared_scale_lower=scale_low,
            shared_scale_upper=scale_high,
            common_scale_exists=scale_low <= scale_high,
        ),
    )


def report(reference="born"):
    rows = observations()
    g = measurements.calibration(34, "mixed")
    pred = predictions(34, "mixed", g)
    finite = [q["quench"] for q in pred]
    if reference == "born":
        case = "hydrogen-metastable-quench-yield"
        theory = "Plane-wave Born 2s plus 0.23 times 3p, solid curve in Kauppila, Ott and Fite, Fig. 6"
        ref = [q["reference"] for q in rows]
        source = SOURCE + ", " + mixture.SOURCE
    elif reference == "ccc":
        case = "hydrogen-metastable-quench-ccc"
        theory = "Curtin convergent close coupling, linear interpolation of tabulated 1s to 2s and 3p integrals with the published cascade"
        ref = [
            yield_in_plot_units(ccc.interpolation(q["energy"])["linear"]) for q in rows
        ]
        source = SOURCE + ", " + mixture.SOURCE + ", " + ccc.SOURCE
    else:
        raise ValueError("Unknown quench reference")
    r = paired_report(
        case,
        source,
        "All three yields within two side-specific plotted statistical bars at nominal published normalization.",
        theory,
        "pi times Bohr radius squared",
        [
            Reading(f"{q['energy']} eV", q["observed"], (q["high"] - q["low"]) / 2)
            for q in rows
        ],
        score(finite, rows),
        score(ref, rows),
        family="Electron–hydrogen collisions",
    )
    r["material_calibration"] = dict(
        orbitals=34,
        kind="mixed",
        strength=g,
        method="25-angle sum of squared side-specific bar residuals",
        energy_eV=100,
    )
    r["quench_calibration"] = dict(
        cascade=CASCADE,
        quench_polarization=-0.323,
        reference_scale="Long et al. prompt intensity normalized to the Born value at 200 eV",
        statistical_bars="one standard deviation",
        absolute_scale_covariance=None,
    )
    for p, q, v in zip(r["comparison"]["points"], rows, pred, strict=True):
        p.update(
            observed_lower=q["low"],
            observed_upper=q["high"],
            nominal_energy=q["energy"],
            plotted_energy=q["plotted_energy"],
            horizontal_pixel_range=q["pixel_energy_range"],
            extraction=q["extraction"],
            reference_extraction=(
                q["reference_extraction"] if reference == "born" else None
            ),
            **v,
        )
        if reference == "ccc":
            interp = ccc.interpolation(q["energy"])
            p.update(
                ccc_bracket_eV=interp["bracket"],
                ccc_loglog=yield_in_plot_units(interp["loglog"]),
                ccc_endpoints=[yield_in_plot_units(a) for a in interp["endpoints"]],
            )
        stat = dict(observed=q["observed"], lower=q["low"], upper=q["high"])
        p["finite_bars"] = mixture.signed_error(p["hajduch"], stat)
        p["reference_bars"] = mixture.signed_error(p["standard"], stat)
        lo = 2 * q["low"] - q["observed"]
        hi = 2 * q["high"] - q["observed"]
        uncertainty = 3 * q["extraction"]
        tight_lo, tight_hi = lo + uncertainty, hi - uncertainty
        p["finite_inside_all_pixel_choices"] = tight_lo <= p["hajduch"] <= tight_hi
        alternate = (
            [
                p["standard"] - q["reference_extraction"],
                p["standard"] + q["reference_extraction"],
            ]
            if reference == "born"
            else [*p["ccc_endpoints"], p["ccc_loglog"], p["standard"]]
        )
        p["reference_inside_all_pixel_and_reference_choices"] = (
            tight_lo <= min(alternate) and max(alternate) <= tight_hi
        )
    return r


if __name__ == "__main__":
    r = {}
    for n in (34, 36):
        r[str(n)] = {}
        for k in ("raw", "coulomb", *model.DIPOLE_CONTACTS):
            for m in ["joint", "historical"] if k == "elastic-mixed" else ["joint"]:
                g = measurements.calibration(n, k, m)
                r[str(n)][k + "-" + m] = predictions(n, k, g)
    (DATA / "quench.json").write_text(json.dumps(r, indent=2, allow_nan=False) + "\n")
