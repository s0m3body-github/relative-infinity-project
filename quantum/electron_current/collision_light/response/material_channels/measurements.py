"""One independently reserved hydrogen experiment with each specified material interaction."""

from functools import cache
from simulator.comparison import Reading, Score, paired_report
from ... import readout, records
from .. import mixture
from . import model, n3

SOURCE = "Williams et al. (2006), J. Phys. B 39, 719–728, Fig. 1, doi:10.1088/0953-4075/39/3/023"


@cache
def observations():
    return [
        dict(
            orbital=r["orbital"],
            angle_deg=int(r["angle_deg"]),
            **{
                k: float(r[k])
                for k in ("observed", "lower", "upper", "pecs", "ccc", "wang")
            },
        )
        for r in records.rows(model.DATA / "williams2006_54.csv")
    ]


def calibration(count, kind, method="joint"):
    if kind == "raw":
        return 0.0
    if kind in model.DIPOLE_CONTACTS:
        from ..orbital_mixing.contact import DATA

        fit = readout.archive(DATA / f"fit{count}.json")[kind]
        if method == "joint":
            return fit["joint"]
        historical = fit["historical"]["1"]["median"]["observed"]
        if method == "historical" and historical is not None:
            return historical
        raise ValueError(
            f"{kind} has no complete {method} calibration on {count} states"
        )
    key = "coulomb" if kind == "orbital-coulomb" else kind
    fit = readout.archive(model.DATA / f"fit{count}.json")[key]
    if method == "joint":
        return fit["joint"]
    if method != "historical" or fit["historical"]["observed"] is None:
        raise ValueError(
            f"{kind} has no complete {method} calibration on {count} states"
        )
    return fit["historical"]["observed"]


def shared_scale(predictions, rows, bars):
    """Feasible single absolute scale multiplying the observed values AND statistical bars."""
    low, high = 0.75, 1.25
    for v, r in zip(predictions, rows, strict=True):
        lower = r["observed"] + bars * (r["lower"] - r["observed"])
        upper = r["observed"] + bars * (r["upper"] - r["observed"])
        low = max(low, v / upper)
        if lower > 0:
            high = min(high, v / lower)
    return dict(lower=low, upper=high, feasible=low <= high)


def score(predictions, rows):
    z = [mixture.signed_error(v, r) for v, r in zip(predictions, rows, strict=True)]
    return Score(
        predictions,
        all(abs(s) <= 2 for s in z),
        dict(
            within_one=sum(abs(s) <= 1 for s in z),
            within_two=sum(abs(s) <= 2 for s in z),
            total=len(z),
            maximum_bars=max(map(abs, z)),
        ),
    )


def report(kind, count=34, g=None, *, total=False):
    if g is None:
        g = calibration(count, kind)
    if total:
        rows = [
            dict(
                orbital=r["orbital"],
                **{
                    k: float(r[k])
                    for k in ("observed", "lower", "upper", "pecs", "ccc")
                },
            )
            for r in records.rows(model.DATA / "williams2006_totals.csv")
        ]
        values = [n3.totals(count, kind, g)[q["orbital"]] for q in rows]
    else:
        rows = observations()
        values = [n3.detector(count, kind, g, r["angle_deg"])[r["orbital"]] for r in rows]
    case = "hydrogen-resolved-n3-" + kind + ("-total" if total else "")
    return panel_report(case, rows, values, count, kind, g, total, 54.4, "1")


def panel_report(case, rows, values, count, kind, g, total, energy, angular_figure):
    """Use the same signed statistical bars and common absolute normalization for each panel."""
    if total:
        observed = [Reading(q["orbital"], q["observed"], (q["upper"] - q["lower"]) / 2) for q in rows]
        criterion = f"All three integrated cross sections at {energy:g} eV within two side-specific plotted statistical bars at nominal absolute scale."
        reference_name = "Propagating exterior complex scaling, crosses in Williams et al. (2006), Fig. 5"
    else:
        observed = [
            Reading(f"{q['angle_deg']} deg, {q['orbital']}", q["observed"], (q["upper"] - q["lower"]) / 2)
            for q in rows
        ]
        criterion = f"All {len(rows)} differential cross sections at {energy:g} eV within two side-specific plotted statistical bars at nominal absolute scale."
        reference_name = f"Propagating exterior complex scaling, solid curves in Williams et al. (2006), Fig. {angular_figure}"
    reference = [r["pecs"] for r in rows]
    source = SOURCE.replace("Fig. 1", "Fig. 5" if total else f"Fig. {angular_figure}")
    if kind != "raw":
        source += ", " + mixture.SOURCE
    r = paired_report(
        case,
        source,
        criterion,
        reference_name,
        "Bohr radii squared" if total else "Bohr radii squared per steradian",
        observed,
        score(values, rows),
        score(reference, rows),
        family="Electron–hydrogen collisions",
    )
    r["material_calibration"] = dict(
        orbitals=count,
        kind=kind,
        strength=g,
        energy_eV=100 if kind != "raw" else None,
        method=(
            "25-angle sum of squared side-specific bar residuals"
            if kind != "raw"
            else "no extra contact"
        ),
    )
    r["absolute_scale_range"] = [0.75, 1.25]
    r["common_scale"] = {
        label: {str(b): shared_scale(pred, rows, b) for b in (1, 2)}
        for label, pred in (("hajduch", values), ("standard", reference))
    }
    for q, pred, p in zip(rows, values, r["comparison"]["points"], strict=True):
        p.update(
            observed_lower=q["lower"],
            observed_upper=q["upper"],
            ccc=q["ccc"],
            signed_hajduch_bars=mixture.signed_error(pred, q),
            signed_standard_bars=mixture.signed_error(q["pecs"], q),
        )
        if "wang" in q:
            p["wang"] = q["wang"]
    r["other_references"] = {
        key: score([q[key] for q in rows], rows).metrics
        for key in (("ccc",) if total else ("ccc", "wang"))
    }
    return r


def williams_ratios(observable, kind="coulomb", count=34, g=None):
    """Williams 1981 Table 2 measured both ratios and a separate total. Retain the printed rounding."""
    from ..channel_transfer import measurements as historical

    g = calibration(count, kind) if g is None else g
    Q = n3.totals(count, kind, g)["2p"]
    if observable == "p-total":
        rs = [Reading("54.4 eV, integrated 2p", 2.79, 0.24 / 2)]
        model_values = [Q]
        standard_values = [2.8526]
        unit = "Bohr radii squared"
    else:
        rs = []
        model_values = []
        standard_values = []
        unit = "dimensionless" if observable == "s-over-p" else "per steradian"
        col = {"s-over-p": "s_over_p", "p-over-total": "p_over_Q"}[observable]
        for row in records.rows(model.DATA / "williams1981_ratios.csv"):
            a = int(row["angle_deg"])
            x = n3.detector(count, kind, g, a)
            rs.append(
                Reading(f"{a} deg", float(row[col]), float(row[col + "_2sd"]) / 2)
            )
            model_values.append(
                x["2s"] / x["2p"] if observable == "s-over-p" else x["2p"] / Q
            )
            standard_values.append(float(row["kingston_" + col]))

    def rated(values):
        # The 90 degree reference for p/Q lies exactly on a printed decimal boundary.
        flags = [
            printed_inside(v, r.value, r.standard_error)
            for v, r in zip(values, rs, strict=True)
        ]
        return Score(values, all(flags), dict(within_two=sum(flags), total=len(flags)))

    result = paired_report(
        "hydrogen-material-" + ("" if kind == "coulomb" else kind + "-") + observable,
        historical.WILLIAMS + ", " + mixture.SOURCE,
        "Every reading within one printed two-standard-deviation width of Williams (1981), Table 2.",
        "Kingston et al. (1976), three-state close coupling and unitarised Born, as tabulated by Williams (1981)",
        unit,
        rs,
        rated(model_values),
        rated(standard_values),
        family="Electron–hydrogen collisions",
    )
    result["material_calibration"] = dict(
        orbitals=count,
        kind=kind,
        strength=g,
        energy_eV=100,
        method="25-angle sum of squared side-specific bar residuals",
    )
    return result


def printed_inside(v, observed, se):
    from decimal import Decimal

    return abs(Decimal(str(v)) - Decimal(str(observed))) <= 2 * Decimal(str(se))


def same_joint_calibration(old, new):
    """The two one-strength contacts use the same published panel and frozen joint objective."""
    if old["criterion"] != new["criterion"]:
        return False
    for report, kind in ((old, "coulomb"), (new, "mixed")):
        expected = dict(
            orbitals=34,
            kind=kind,
            strength=calibration(34, kind),
            energy_eV=100,
            method="25-angle sum of squared side-specific bar residuals",
        )
        if report.get("material_calibration") != expected:
            return False
    return True
