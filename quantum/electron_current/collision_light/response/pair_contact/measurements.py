"""Measured optical normalization and independent angular coincidence test of the frozen contact."""

from functools import cache
from pathlib import Path
from simulator.comparison import Reading, Score, paired_report
from ... import readout
from .. import mixture
from ..orbital_mixing.contact import DATA as MIXING
from ..prompt_light import study as light
from . import OPTICAL, RESOLVED, figure

DATA = Path(__file__).parent / "data"


def result(n, radius, energy):
    if radius != 40:
        raise ValueError("The collision uses the frozen 40 Bohr target")
    return readout.archive(DATA / f"n{n}-{float(energy)}.json")


def calibration():
    f = readout.archive(DATA / "fit.json")
    return dict(
        orbitals=34,
        kind="singlet pair density",
        strength=f["primary"]["strength"],
        energy_eV=100,
        method="25-angle sum of squared side-specific bar residuals",
        phase_scale=f["scale"],
        strength_domain=[-1, 1],
        bound_radius=40,
        contact_radius=28,
        sectors=113,
    )


def optical():
    v = result(34, 40, 54.4)["laws"]["pair"]["totals"]["224"]["2p"]
    v200 = result(34, 40, 200)["laws"]["pair"]["light"]["integrated"]["2p"]
    out = light.optical_report(OPTICAL, v, light.optical_inputs(v, v200))
    out["independent_williams_test"] = dict(
        observed=2.79,
        printed_two_sd=0.24,
        hajduch=v,
        standard=2.8526,
        source="https://doi.org/10.1088/0022-3700/14/7/014",
    )
    return out


def resolved(n=34, mode="pair"):
    obs = list(figure.readings())

    def score(values):
        residuals = [
            mixture.signed_error(v, r) for v, r in zip(values, obs, strict=True)
        ]
        return Score(
            values,
            all(abs(z) <= 1 for z in residuals),
            dict(
                within_one=sum(abs(z) <= 1 for z in residuals),
                within_two=sum(abs(z) <= 2 for z in residuals),
                total=len(obs),
                maximum_bars=max(map(abs, residuals)),
            ),
        )

    law = result(n, 40, 16.5)["laws"][mode]
    values = [law["angles"][str(r["angle_deg"])][r["state"]] for r in obs]
    case = (
        RESOLVED
        if (n, mode) == (34, "pair")
        else f"hydrogen-pair-control-{n}-{mode}-16"
    )
    panel = paired_report(
        case,
        figure.SOURCE + ", " + mixture.SOURCE,
        "Every resolved 2s and 2p cross section at 16.5 eV within one plotted experimental bar on the side of the residual.",
        "Wang et al. (1994), pseudostate convergent close coupling, dashed curves in Williams (1998) Fig. 6",
        "Bohr radii squared per steradian",
        [
            Reading(
                f"{r['angle_deg']} deg, {r['state']}",
                r["observed"],
                (r["upper"] - r["lower"]) / 2,
            )
            for r in obs
        ],
        score(values),
        score([r["wang"] for r in obs]),
        family="Electron–hydrogen collisions",
    )
    for p, r in zip(panel["comparison"]["points"], obs, strict=True):
        p.update(
            acceptance_lower=r["lower"],
            acceptance_upper=r["upper"],
            centre_range=r["centre_range"],
            inner_bar=r["inner_bar"],
            outer_bar=r["outer_bar"],
            standard_trace_range=r["wang_range"],
            scholz=r["scholz"],
            scholz_trace_range=r["scholz_range"],
            signed_hajduch_bars=mixture.signed_error(p["hajduch"], r),
            signed_standard_bars=mixture.signed_error(r["wang"], r),
            signed_scholz_bars=(
                mixture.signed_error(r["scholz"], r)
                if r["scholz"] is not None
                else None
            ),
        )
    panel["figure_calibration"] = dict(
        figure=6,
        pdf_sha256=figure.PDF_SHA256,
        native_pixels=[2241, 2163],
        axis_left=figure.LEFT,
        axis_right=figure.RIGHT,
        uncertainty="displayed bars",
    )
    return panel


@cache
def registered(case):
    if case == OPTICAL:
        out = optical()
    elif case == RESOLVED:
        out = resolved()
    else:
        raise ValueError(case)
    out["material_calibration"] = calibration()
    out["external_training"] = list(mixture.measurements())
    return out


def same_optical_protocol(old, new):
    if old["case"] != light.OPTICAL or new["case"] != OPTICAL:
        return False
    original = light.report(light.OPTICAL)
    if (
        old["material_calibration"] != original["material_calibration"]
        or new.get("material_calibration") != calibration()
    ):
        return False
    if any(
        old[k] != new[k] or old[k] != original[k]
        for k in ("source", "criterion", "standard")
    ):
        return False
    if old["comparison"]["unit"] != new["comparison"]["unit"] or any(
        len(r["comparison"]["points"]) != 1 for r in (old, new)
    ):
        return False
    keys = (
        "setting",
        "observed",
        "observed_se",
        "standard",
        "acceptance_lower",
        "acceptance_upper",
        "ccc_bracket_eV",
    )
    for key in keys:
        expected = original["comparison"]["points"][0].get(key)
        if any(
            report["comparison"]["points"][0].get(key) != expected
            for report in (old, new)
        ):
            return False

    def fixed(r):
        return {
            k: v
            for k, v in r["absolute_calibration"].items()
            if k not in ("predicted_200", "finite_ratio_200_to_54")
        }

    if fixed(old) != fixed(new) or fixed(old) != fixed(original):
        return False
    rows = list(mixture.measurements())
    f = readout.archive(DATA / "fit.json")
    if new.get("external_training") != rows or f["training"] != rows:
        return False
    earlier = readout.archive(MIXING / "fit34.json")["mixed"]
    after = [
        result(34, 40, 100)["laws"]["pair"]["low"][str(r["angle_deg"])]["excitation"]
        for r in rows
    ]
    return old["material_calibration"]["strength"] == earlier["joint"] and all(
        abs(
            sum(
                mixture.signed_error(v, r) ** 2
                for v, r in zip(values, rows, strict=True)
            )
            - loss
        )
        < 1e-8
        for values, loss in (
            (earlier["predictions"], earlier["summed_squared_bars"]),
            (after, f["primary"]["objective"]),
        )
    )
