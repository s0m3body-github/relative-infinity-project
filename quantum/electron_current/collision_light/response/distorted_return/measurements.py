"""Replay externally calibrated, signed detector readings without numerical dependencies."""

from math import isclose
from pathlib import Path
from simulator.comparison import Reading, Score, paired_report
from ... import readout, records
from .. import mixture
from ..separated_pair import PHASE as PRIOR_PHASE
from ..separated_pair import measurements as previous, phase as panel
from . import PHASE, ION

DATA = Path(__file__).parent / "data"
FLETCHER = "https://doi.org/10.1103/PhysRevA.31.2854"
CCO = "https://doi.org/10.1103/PhysRevA.41.5916"


def result(n, radius, energy):
    if radius != 40:
        raise ValueError("This target has a 40 Bohr bound support")
    return readout.archive(DATA / f"n{n}-{energy:g}-channel.json")


def calibration(n=34):
    fit = readout.archive(DATA / "fit-channel.json")
    return dict(
        orbitals=n,
        law="one-Bohr pair with the exit orbital's electrostatic field",
        primary_shell_bohr=1.0,
        primary_strength=fit["primary"]["strength"],
        scale=fit["scale"],
        primary_energy_eV=100,
        method="25 independent helium-scale counts, squared side-specific bar residuals",
    )


def phase(n=34, mode="distorted"):
    states = result(n, 40, 16.5)["laws"][mode]["low"]
    out = panel.measured_panel(PHASE, states)
    out["material_calibration"] = calibration(n)
    out["material_calibration"]["primary_strength"] = result(n, 40, 16.5)["laws"][mode][
        "strength"
    ]
    out["external_training"] = list(mixture.measurements())
    return out


def same_phase_protocol(old, new):
    if (old["case"], new["case"]) != (PRIOR_PHASE, PHASE):
        return False
    if any(
        old[k] != new[k]
        for k in (
            "source",
            "criterion",
            "standard",
            "figure_calibration",
            "external_training",
        )
    ):
        return False
    actual_training = list(mixture.measurements())
    if actual_training != new["external_training"]:
        return False
    if old["comparison"]["unit"] != new["comparison"]["unit"]:
        return False
    keys = (
        "setting",
        "observed",
        "observed_se",
        "standard",
        "acceptance_lower",
        "acceptance_upper",
        "inner_bar",
        "outer_bar",
        "centre_range",
        "standard_trace_range",
        "scholz",
        "scholz_trace_range",
    )
    if len(new["comparison"]["points"]) != 21 or any(
        p[k] != q[k]
        for p, q in zip(
            old["comparison"]["points"], new["comparison"]["points"], strict=True
        )
        for k in keys
    ):
        return False
    for report, folder, mode, lookup, file in [
        (old, previous.DATA, "separated", previous.result, "fit-d1-r8-a6.json"),
        (new, DATA, "distorted", result, "fit-channel.json"),
    ]:
        fit = readout.archive(folder / file)
        cal = report["material_calibration"]
        if (
            cal["orbitals"],
            cal["primary_shell_bohr"],
            cal["primary_energy_eV"],
            cal["method"],
        ) != (34, 1, 100, calibration()["method"]):
            return False
        if (cal["primary_strength"], cal["scale"]) != (
            fit["primary"]["strength"],
            fit["scale"],
        ):
            return False
        if fit["training"] != actual_training:
            return False
        states = lookup(34, 40, 100)["laws"][mode]["low"]
        z = [
            mixture.signed_error(states[str(r["angle_deg"])]["excitation"], r)
            for r in actual_training
        ]
        if (
            max(
                abs(x - y)
                for x, y in zip(z, fit["primary"]["signed_bars"], strict=True)
            )
            > 1e-8
        ):
            return False
        if not isclose(
            sum(x * x for x in z), fit["primary"]["objective"], abs_tol=1e-7
        ):
            return False
    return True


def ion_rows():
    for row in records.rows(DATA / "fletcher-spin.csv"):
        yield {
            key: (value if key == "rev_note" else float(value) if value else None)
            for key, value in row.items()
        }


def ionization(n=34):
    rows = list(ion_rows())
    values = [
        readout.archive(DATA / f"ion-{n}-{r['energy_eV']:g}.json")["laws"]["distorted"][
            "finite"
        ]["asymmetry"]
        for r in rows
    ]
    reference = [r["cco"] for r in rows]

    def score(pred):
        z = [(v - r["rev"]) / r["rev_error"] for v, r in zip(pred, rows, strict=True)]
        return Score(
            pred,
            max(map(abs, z)) <= 2,
            dict(
                within_one=sum(abs(x) <= 1 for x in z),
                within_two=sum(abs(x) <= 2 for x in z),
                maximum_bars=max(map(abs, z)),
                total=len(z),
            ),
        )

    report = paired_report(
        ION,
        FLETCHER + ", " + CCO,
        "All five central-energy predictions within two reported reversed-field uncertainties, as compared in Bray et al. Table II.",
        "Bray, Madison and McCarthy (1990), coupled-channel optical calculation at the five central energies",
        "dimensionless total ionization spin asymmetry",
        [Reading(f"{r['energy_eV']:g} eV", r["rev"], r["rev_error"]) for r in rows],
        score(values),
        score(reference),
        family="Electron–atom spin exchange",
    )
    for p, r in zip(report["comparison"]["points"], rows, strict=True):
        p.update(
            beam_fwhm_eV=r["beam_fwhm_eV"],
            rev_note=r["rev_note"],
            combined=r["combined"],
            combined_minus=r["combined_minus"],
            combined_plus=r["combined_plus"],
        )
        for name in ("hajduch", "standard"):
            delta = p[name] - r["combined"]
            p[name + "_combined_bars"] = delta / (
                r["combined_plus"] if delta >= 0 else r["combined_minus"]
            )
            p[name + "_combined_residual"] = delta
    report["material_calibration"] = calibration(n)
    report["external_training"] = list(mixture.measurements())
    report["spin_measurements"] = rows
    report["detector"] = (
        "All open positive-energy target states, J=0..112, central incident energy, before Born completion."
    )
    return report


def registered(case):
    return {PHASE: phase, ION: ionization}[case]()
