"""Score the two collision energies with their original material calibrations and reference curves."""

from functools import cache
from pathlib import Path

from ... import readout, records
from . import CASES, JPL, RATIO
from .. import experiment, mixture
from ..material_channels import measurements as earlier

HERE = Path(__file__).parent
DATA = HERE / "data"
ENERGIES = (54.4, 19.6)


@cache
def rows(energy, total):
    if energy == 54.4 and not total:
        return earlier.observations()
    if energy not in ENERGIES:
        raise ValueError("No measured third-shell panel at that energy")
    path = (
        earlier.model.DATA / "williams2006_totals.csv"
        if energy == 54.4
        else HERE / ("williams19-totals.csv" if total else "williams19-angular.csv")
    )
    return [
        dict(
            orbital=r["orbital"],
            **{
                k: (int(v) if k == "angle_deg" else float(v))
                for k, v in r.items()
                if k != "orbital"
            },
        )
        for r in records.rows(path)
    ]


def result(count, radius, energy):
    return readout.archive(DATA / f"n{count}-r{radius}-{float(energy)}.json")


def target_controls(count, radius, energy):
    r = result(count, radius, energy)
    return {
        k: r[k]
        for k in (
            "states",
            "bound_radius",
            "contact_radius",
            "sectors",
            "oscillator_strengths",
        )
    }


def panel(energy, total, mode="raw", *, count=34, radius=40):
    obs = rows(energy, total)
    law = result(count, radius, energy)["laws"][mode]
    readings = [
        (law["totals"]["224"] if total else law["angles"][str(r["angle_deg"])])[
            r["orbital"]
        ]
        for r in obs
    ]
    prefix = (
        "hydrogen-spectral-"
        + {"calibrated": "contact-", "uniform": "uniform-"}.get(mode, "")
        + ("n3" if energy == 54.4 else "19")
    )
    case = prefix + ("-total" if total else "-angular")
    if (count, radius) != (34, 40) or mode == "transfer" or case not in CASES:
        case = f"hydrogen-spectral-control-{count}-r{radius}-{energy:g}-{mode}-" + (
            "total" if total else "angular"
        )
    out = earlier.panel_report(
        case,
        obs,
        readings,
        count,
        {"raw": "raw", "uniform": "uniform"}.get(mode, "coulomb"),
        law["strength"],
        total,
        energy,
        "1" if energy == 54.4 else "2(a)",
    )
    out["atomic_input"] = target_controls(count, radius, energy)
    if mode != "raw":
        out["external_training"] = list(mixture.measurements())
        out["strength_input"] = mode
        if case not in CASES:
            out["training_target"] = dict(
                orbitals=34,
                bound_shell=2 if mode == "transfer" else 3,
                bound_radius=28 if mode == "transfer" else 40,
            )
    if energy == 19.6 and not total:
        for p, r in zip(out["comparison"]["points"], obs, strict=True):
            p["pecs_line_range"] = [r["pecs_line_low"], r["pecs_line_high"]]
    return out


def registered(case):
    if case not in CASES:
        raise ValueError("Unknown seeded-target measurement")
    if case == RATIO:
        return seeded_ratio()
    if case == JPL:
        return seeded_jpl()
    return panel(
        19.6 if "-19-" in case else 54.4,
        case.endswith("-total"),
        (
            "calibrated"
            if "-contact-" in case
            else "uniform" if "-uniform-" in case else "raw"
        ),
    )


def seeded_ratio():
    def predict(e, a, path):
        return result(34, 40, e)["laws"]["raw"]["low"][str(a)]

    r = experiment.ratio_report(predict)
    r["case"] = RATIO
    r["material_calibration"] = dict(
        orbitals=34, kind="raw", strength=0.0, energy_eV=None, method="no extra contact"
    )
    r["atomic_inputs"] = [target_controls(34, 40, e) for e in (100, 200)]
    return r


def seeded_jpl():
    from ..prompt_light import later

    training = panel(54.4, False, "calibrated")
    r = later.score_detector(
        "ccc",
        lambda e: result(34, 40, e)["laws"]["calibrated"]["light"],
        training["material_calibration"],
    )
    r["case"] = JPL
    r["atomic_inputs"] = [target_controls(34, 40, e) for e in (50, 100, 200)]
    r["external_training"] = training["external_training"]
    return r


def same_jpl_protocol(old, new):
    from ..orbital_mixing.contact import DATA as mixing_data
    from ..prompt_light import later

    if old["case"] != later.CCC or new["case"] != JPL or new != seeded_jpl():
        return False
    original = later.report("ccc")
    if any(
        old.get(k) != original[k]
        for k in ("material_calibration", "detector_calibration", "standard")
    ):
        return False
    if any(
        old.get(k) != new.get(k)
        for k in ("criterion", "source", "standard", "detector_calibration")
    ):
        return False
    if old["comparison"]["unit"] != new["comparison"]["unit"]:
        return False
    fit = readout.archive(mixing_data / "fit34.json")["mixed"]
    score = sum(
        mixture.signed_error(v, r) ** 2
        for v, r in zip(fit["predictions"], new["external_training"], strict=True)
    )
    if (
        abs(score - fit["summed_squared_bars"]) > 1e-8
        or old["material_calibration"]["strength"] != fit["joint"]
    ):
        return False
    fields = (
        "setting",
        "observed",
        "observed_se",
        "acceptance_lower",
        "acceptance_upper",
        "reported_width_range",
        "standard",
        "born",
        "ccc",
        "ccc_bracket",
        "ccc_endpoints",
        "required_axial_fraction",
    )
    return [[p[k] for k in fields] for p in old["comparison"]["points"]] == [
        [p[k] for k in fields] for p in new["comparison"]["points"]
    ]


def same_ratio_protocol(old, new):
    """Compare the original six printed ratios, reference and all available molecular controls."""
    from simulator import evidence

    if new["case"] != RATIO or new != seeded_ratio():
        return False
    sources = {
        "hydrogen-impact-ratio": lambda: evidence.hydrogen_impact(True),
        "hydrogen-exchange-ratio": lambda: records.collision("ratio"),
        "hydrogen-target-ratio": experiment.ratio_report,
    }
    if old["case"] not in sources or "excitation_calibration" in old:
        return False
    expected = sources[old["case"]]()
    if any(
        old.get(k) != expected.get(k)
        for k in ("source", "criterion", "standard", "molecular_reductions")
    ):
        return False
    if (
        old["comparison"]["unit"] != expected["comparison"]["unit"]
        or old["source"] != new["source"]
    ):
        return False

    def readings(report):
        return [
            [p[k] for k in ("setting", "observed", "observed_se", "standard")]
            for p in report["comparison"]["points"]
        ]

    return readings(old) == readings(new) == readings(expected)


def correct_calibration(report, kind, seeded):
    if seeded and report.get("atomic_input") != target_controls(34, 40, 54.4):
        return False
    if kind == "raw":
        return (
            "external_training" not in report
            and report.get("strength_input") is None
            and report.get("material_calibration")
            == dict(
                orbitals=34,
                kind="raw",
                strength=0.0,
                energy_eV=None,
                method="no extra contact",
            )
        )
    space = DATA / "fit34-r40.json" if seeded else earlier.model.DATA / "fit34.json"
    fit = readout.archive(space)[kind]
    training = list(mixture.measurements())
    if seeded:
        mode = "calibrated" if kind == "coulomb" else "uniform"
        if (
            report.get("external_training") != training
            or report.get("strength_input") != mode
            or result(34, 40, 54.4)["laws"][mode]["strength"] != fit["joint"]
        ):
            return False
    if [q["angle_deg"] for q in fit["roots"]] != [q["angle_deg"] for q in training]:
        return False
    objective = sum(
        mixture.signed_error(v, q) ** 2
        for v, q in zip(fit["fitted_predictions"], training, strict=True)
    )
    return abs(objective - fit["summed_squared_bars"]) < 1e-8 and report.get(
        "material_calibration"
    ) == dict(
        orbitals=34,
        kind=kind,
        strength=fit["joint"],
        energy_eV=100,
        method="25-angle sum of squared side-specific bar residuals",
    )


def same_protocol(old, new):
    """Match both external fits, measurement, full reference and side-specific acceptance bands."""
    kinds = [r.get("material_calibration", {}).get("kind") for r in (old, new)]
    before, after = kinds
    if before not in ("raw", "uniform", "coulomb") or (
        before != after and (before, after) != ("uniform", "coulomb")
    ):
        return False
    total = old["case"].endswith("-total")
    suffix = "total" if total else "angular"
    prefix = {"raw": "", "uniform": "uniform-", "coulomb": "contact-"}
    seeded = old["case"].startswith("hydrogen-spectral-")
    expected_old = (
        "hydrogen-spectral-" + prefix[before] + "n3-" + suffix
        if seeded
        else "hydrogen-resolved-n3-" + before + ("-total" if total else "")
    )
    if (
        old["case"] != expected_old
        or new["case"] != "hydrogen-spectral-" + prefix[after] + "n3-" + suffix
        or old["criterion"] != new["criterion"]
        or old["standard"] != new["standard"]
        or old["source"] != new["source"]
        or old["comparison"]["unit"] != new["comparison"]["unit"]
        or old.get("absolute_scale_range") != new.get("absolute_scale_range")
        or new.get("absolute_scale_range") != [0.75, 1.25]
        or not correct_calibration(old, before, seeded)
        or not correct_calibration(new, after, True)
    ):
        return False
    fields = (
        "setting",
        "observed",
        "observed_se",
        "observed_lower",
        "observed_upper",
        "standard",
        "ccc",
        "wang",
    )
    return [[p.get(k) for k in fields] for p in old["comparison"]["points"]] == [
        [p.get(k) for k in fields] for p in new["comparison"]["points"]
    ]
