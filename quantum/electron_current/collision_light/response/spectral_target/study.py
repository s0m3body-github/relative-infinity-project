"""Replay the measured electron, lifetime and photon controls on one finite target."""

import argparse
from functools import cache
import json
from pathlib import Path

from ... import records
from .. import experiment, mixture, original
from ..angular_exchange import heldout, primary
from ..channel_transfer import measurements as transfers
from ..material_channels import measurements as historical
from ..prompt_light import figures, later, scale, study as photons
from ..orbital_mixing import ccc
from . import measurements as m


def point(setting, value, standard, observed, low, high, widths):
    row = dict(observed=observed, lower=low, upper=high)
    return dict(
        setting=setting,
        **row,
        finite=value,
        standard=standard,
        finite_bars=mixture.signed_error(value, row),
        standard_bars=mixture.signed_error(standard, row),
        widths=widths,
    )


def panel_counts(points):
    out = {}
    for key in ("finite", "standard"):
        z = [abs(p[key + "_bars"]) for p in points]
        out[key] = dict(
            within=sum(v <= p["widths"] for v, p in zip(z, points, strict=True)),
            maximum=max(z),
        )
    return dict(total=len(points), **out)


def symmetric(report, widths):
    return [
        point(
            p["setting"],
            p["hajduch"],
            p["standard"],
            p["observed"],
            p["observed"] - p["observed_se"],
            p["observed"] + p["observed_se"],
            widths,
        )
        for p in report["comparison"]["points"]
    ]


def controls(count, mode, radius=40, *, lookup=None):
    @cache
    def law(e):
        return (lookup or m.result)(count, radius, e)["laws"][mode]

    def predict(e, a, path=None):
        return law(e)["low"][str(a)]

    out = {}
    for name, r, bars in (
        ("six_weighted_ratios", records.collision("ratio", predictor=predict), 3),
        (
            "37_excitation",
            records.collision("excitation", predictor=predict, each_angle=True),
            2,
        ),
        ("51_elastic", experiment.elastic_report(predictor=predict), 2),
        ("later_resolved", transfers.orbitals(predict), 2),
        ("corrected_photon", records.corrected(predictor=predict), 2),
        ("stokes", records.stokes(predictor=predict), 2),
    ):
        out[name] = symmetric(r, bars)

    for name in ("summed", "orbitals", "photon"):
        out["original_" + name] = [
            point(
                f"{r.angle} deg, {r.label}",
                predict(54.4, r.angle)[r.channel],
                r.reference,
                r.observed,
                r.observed - r.two_sd / 2,
                r.observed + r.two_sd / 2,
                2,
            )
            for r in primary.points(name)
        ]
    out["50_eV_reserved"] = [
        point(
            r["angle_deg"],
            predict(50, r["angle_deg"])["excitation"],
            r["standard"],
            r["observed"],
            r["lower"],
            r["upper"],
            2,
        )
        for r in heldout.observations()
    ]
    integral = law(54.4)["totals"]["224"]["2p"]
    optics = scale.compatibility()
    out["absolute_2p_1981"] = [
        point("54.4 eV", integral, 2.8526, 2.79, 2.79 - 0.12, 2.79 + 0.12, 2)
    ]
    out["absolute_2p_1997"] = [
        point(
            "54.4 eV",
            integral,
            ccc.interpolation(54.4)["linear"]["2p"],
            optics["james"],
            *optics["james_interval"],
            1,
        )
    ]
    for name in ("s_over_p", "p_over_Q"):
        out[name] = []
        for r in records.rows(historical.model.DATA / "williams1981_ratios.csv"):
            a = int(r["angle_deg"])
            x = predict(54.4, a)
            v = x["two_s"] / x["two_p"] if name == "s_over_p" else x["two_p"] / integral
            obs, width, ref = [
                float(r[k]) for k in (name, name + "_2sd", "kingston_" + name)
            ]
            q = point(a, v, ref, obs, obs - width / 2, obs + width / 2, 2)
            # Williams printed one Kingston value precisely at the two-error boundary.
            for label, val in (("finite", v), ("standard", ref)):
                if (
                    historical.printed_inside(val, obs, width / 2)
                    and abs(q[label + "_bars"]) > 2
                ):
                    q[label + "_bars"] = 2 if val > obs else -2
            out[name].append(q)

    for case, field, energies in (
        (photons.POLARIZATION, "polarization", (50, 100, 200)),
        (photons.RATIO, "ratio", (55, 100, 200)),
        (photons.CCC_RATIO, "ratio", (55, 100, 200)),
    ):
        base = photons.report(case)
        rows = figures.observations(field)
        out[case] = [
            point(
                e,
                law(e)["light"]["models"]["spin"][field],
                p["standard"],
                p["observed"],
                rows[e]["lower"],
                rows[e]["upper"],
                2,
            )
            for e, p in zip(energies, base["comparison"]["points"], strict=True)
        ]
    for model in ("born", "ccc"):
        out["jpl_" + model] = []
        for r in later.report(model)["comparison"]["points"]:
            value = law(r["energy"])["light"]["models"]["spin"]["polarization"]
            q = point(
                r["energy"], value, r[model], r["observed"], r["lower"], r["upper"], 2
            )
            q["reported_width_range"] = r["reported_width_range"]
            q["ccc_bracket"] = r["ccc_bracket"]
            out["jpl_" + model].append(q)
    life = records.lifetime()
    for p in life["comparison"]["points"]:
        p["hajduch"] = law(54.4)["lifetime_ns"]
    out["lifetime"] = symmetric(life, 2)
    training = [
        dict(
            angle_deg=r["angle_deg"],
            observed=r["observed"],
            lower=r["lower"],
            upper=r["upper"],
            predicted=predict(100, r["angle_deg"])["excitation"],
            signed_bars=mixture.signed_error(
                predict(100, r["angle_deg"])["excitation"], r
            ),
        )
        for r in mixture.measurements()
    ]
    return dict(
        rows=out,
        counts={name: panel_counts(q) for name, q in out.items()},
        training=training,
        molecular_reductions=list(original.reductions(None, predict)),
    )


def joined_scale(count, radius, mode, energies=(54.4, 19.6)):
    observations, preds = [], {k: [] for k in ("finite", "pecs", "ccc")}
    for e in energies:
        law = m.result(count, radius, e)["laws"][mode]
        for total in (False, True):
            for r in m.rows(e, total):
                observations.append(r)
                pred = (
                    law["totals"]["224"]
                    if total
                    else law["angles"][str(r["angle_deg"])]
                )[r["orbital"]]
                preds["finite"].append(pred)
                for k in ("pecs", "ccc"):
                    preds[k].append(r[k])
    return {
        k: {str(b): historical.shared_scale(v, observations, b) for b in (1, 2)}
        for k, v in preds.items()
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--states", type=int, choices=(6, 8, 12, 34), default=34)
    p.add_argument(
        "--mode",
        choices=("raw", "transfer", "calibrated", "uniform"),
        default="calibrated",
    )
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if a.mode == "uniform" and a.states != 34:
        p.error("The full uniform-contact control was run on the 34-orbital target.")
    output = dict(
        states=a.states, bound_radius=40, mode=a.mode, **controls(a.states, a.mode)
    )
    data = json.dumps(output, indent=2, allow_nan=False) + "\n"
    if a.out:
        a.out.write_text(data)
    else:
        print(data, end="")
