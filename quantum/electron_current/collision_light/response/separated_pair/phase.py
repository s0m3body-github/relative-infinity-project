"""Reproduce the measured 2p magnetic population and signed coherences in Williams Fig. 7."""

from simulator.comparison import Reading, Score, paired_report
from ... import readout, records
from .. import mixture
from ..pair_contact import figure
from . import PHASE
from .measurements import DATA

SOURCE = "https://www.publish.csiro.au/ph/pdf/p98023#page=10"
IMAGE = "4068ee57ab4512c073e90c6276687789fcee899741a887a4bdbab8611846f853"


def ordinate(x, y):
    # The 0 and 1 ticks on the two sides of the tilted native linear axis.
    u = (x - 347) / 1799
    zero = 1452 - 1.6 * u
    one = 177.5 - 1.6 * u
    return (zero - y) / (zero - one)


def observations():
    for row in records.rows(DATA / "williams1998_fig7.csv"):
        x = int(row["x"])

        def at(y):
            return ordinate(x, y)

        top, bottom = [int(row[k]) for k in ("bar_top", "bar_bottom")]
        # Markers are centred between their two caps; triangle tips are displaced.
        mid = (top + bottom) / 2
        out = dict(
            angle=int(row["angle_deg"]),
            parameter=row["parameter"],
            observed=at(mid),
            lower=at(bottom),
            upper=at(top),
            centre_range=[at(mid + 4), at(mid - 4)],
            inner_bar=[at(bottom - 4), at(top + 4)],
            outer_bar=[at(bottom + 4), at(top - 4)],
        )
        for label in ("wang", "scholz"):
            x0, y0, x1, y1 = [
                int(row[f"{label}_{k}"]) for k in ("x0", "y0", "x1", "y1")
            ]
            if not x0 <= x <= x1:
                raise ArithmeticError("The reference needs bracketing trace samples")
            yy = y0 + (y1 - y0) * (x - x0) / (x1 - x0)
            dy = 10 if x1 - x0 <= 75 else 15
            out[label] = at(yy)
            out[label + "_range"] = [at(yy + dy), at(yy - dy)]
        yield out


def report(n=34, law="d1-r8-a6"):
    states = readout.archive(DATA / "phase-columns.json")[str(n)][law]
    out = measured_panel(PHASE, states)
    f = readout.archive(DATA / "fit-d1-r8-a6.json")
    out["material_calibration"] = dict(
        orbitals=n,
        law=law,
        primary_shell_bohr=1.0,
        primary_strength=f["primary"]["strength"],
        scale=f["scale"],
        primary_energy_eV=100,
        method="25 independent helium-scale counts, squared side-specific bar residuals",
    )
    out["external_training"] = list(mixture.measurements())
    return out


def measured_panel(case, states):
    rows = list(observations())
    vals = [states[str(r["angle"])][r["parameter"]] for r in rows]

    def score(values):
        z = [abs(mixture.signed_error(v, r)) for r, v in zip(rows, values, strict=True)]
        return Score(
            values,
            max(z) <= 1,
            dict(
                within_one=sum(a <= 1 for a in z),
                within_two=sum(a <= 2 for a in z),
                total=len(z),
                maximum_bars=max(z),
            ),
        )

    names = {"lam": "lambda", "real": "R", "imag": "I"}
    out = paired_report(
        case,
        SOURCE + ", " + mixture.SOURCE,
        "All 21 signed 16.5 eV magnetic population and coherence readings within one displayed experimental bar.",
        "Wang et al. (1994), pseudostate convergent close coupling, dashed curves in Williams (1998) Fig. 7",
        "normalized correlation",
        [
            Reading(
                f"{r['angle']} deg, {names[r['parameter']]}",
                r["observed"],
                (r["upper"] - r["lower"]) / 2,
            )
            for r in rows
        ],
        score(vals),
        score([r["wang"] for r in rows]),
        family="Electron–atom coincidences",
    )
    for p, r in zip(out["comparison"]["points"], rows, strict=True):
        p.update(
            acceptance_lower=r["lower"],
            acceptance_upper=r["upper"],
            standard_trace_range=r["wang_range"],
            scholz=r["scholz"],
            scholz_trace_range=r["scholz_range"],
            outer_bar=r["outer_bar"],
            inner_bar=r["inner_bar"],
            centre_range=r["centre_range"],
            signed_hajduch_bars=mixture.signed_error(p["hajduch"], r),
            signed_standard_bars=mixture.signed_error(p["standard"], r),
            signed_scholz_bars=mixture.signed_error(r["scholz"], r),
        )
    out["figure_calibration"] = dict(
        figure=7,
        pdf_sha256=figure.PDF_SHA256,
        image_sha256=IMAGE,
        native_pixels=[2248, 2278],
        axis_zero=[1452, 1450.4],
        axis_one=[177.5, 175.9],
        trace_allowance_pixels=[10, 15],
        measurement_allowance_pixels=4,
    )
    return out
