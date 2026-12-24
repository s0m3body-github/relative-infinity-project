"""Preserve differential, integrated and signed residuals against each independent published reference."""

from ... import records
from .. import original
from ..angular_exchange import primary
from ..channel_transfer import measurements as transfers
from ..pair_contact import figure
from ..spectral_target import measurements as spectral, study
from . import measurements as m, phase


def historical(n, seeded):
    doc = m.archive(n, seeded)
    out = {}
    for mode, model in doc["models"].items():

        def predict(e, a, path=None):
            return model[str(float(e))]["readings"][str(a)]

        panels = {}
        for name, report in [
            ("ratios", records.collision("ratio", predictor=predict)),
            (
                "excitation",
                records.collision("excitation", predictor=predict, each_angle=True),
            ),
            ("resolved", transfers.orbitals(predict)),
            ("corrected", records.corrected(predictor=predict)),
        ]:
            panels[name] = study.symmetric(report, 3 if name == "ratios" else 2)
        for group in ("summed", "orbitals", "photon"):
            panels[group] = [
                study.point(
                    f"{r.angle} deg, {r.label}",
                    predict(54.4, r.angle)[r.channel],
                    r.reference,
                    r.observed,
                    r.observed - r.two_sd / 2,
                    r.observed + r.two_sd / 2,
                    2,
                )
                for r in primary.points(group)
            ]
        rows = model["50.0"]["panel"]
        critical = next(r for r in rows if r["angle_deg"] == 107)
        panels["reserved"] = [
            study.point(
                r["angle_deg"],
                r["finite"],
                r["standard"],
                r["observed"],
                r["lower"],
                r["upper"],
                2,
            )
            for r in rows
        ]
        sensitivity = dict(
            tight=sum(r["tight_low"] <= r["finite"] <= r["tight_high"] for r in rows),
            wide=sum(r["wide_low"] <= r["finite"] <= r["wide_high"] for r in rows),
        )
        for kind in ("pixels", "bars"):
            if all(r[kind] is not None for r in rows):
                sensitivity[kind] = sum(
                    2 * r["lower"] - r["observed"] <= r[kind][0]
                    and r[kind][1] <= 2 * r["upper"] - r["observed"]
                    for r in rows
                )
        out[mode] = dict(
            rows=panels,
            counts={name: study.panel_counts(v) for name, v in panels.items()},
            molecules=list(original.reductions(None, predict)),
            angle107=critical,
            pixel_sensitivity=sensitivity,
        )
    return out


def shell(n, *, mode="separated", lookup=m.result, phase_report=phase.report):
    rows = study.controls(n, mode, lookup=lookup)
    panels = rows["rows"]
    for e in (19.6, 54.4):
        law = lookup(n, 40, e)["laws"][mode]
        for total in (False, True):
            added = []
            for r in spectral.rows(e, total):
                key = r["orbital"]
                v = (
                    law["totals"]["224"]
                    if total
                    else law["angles"][str(r["angle_deg"])]
                )[key]
                added.append(
                    study.point(
                        key if total else f"{r['angle_deg']} deg, {key}",
                        v,
                        r["pecs"],
                        r["observed"],
                        r["lower"],
                        r["upper"],
                        2,
                    )
                )
            panels[f"third_{e}_{'total' if total else 'angular'}"] = added
    r16 = lookup(n, 40, 16.5)["laws"][mode]["angles"]
    panels["fig6"] = [
        study.point(
            f"{r['angle_deg']} deg, {r['state']}",
            r16[str(r["angle_deg"])][r["state"]],
            r["wang"],
            r["observed"],
            r["lower"],
            r["upper"],
            1,
        )
        for r in figure.readings()
    ]
    pp = phase_report(n)
    panels["fig7"] = [
        study.point(
            p["setting"],
            p["hajduch"],
            p["standard"],
            p["observed"],
            p["acceptance_lower"],
            p["acceptance_upper"],
            1,
        )
        for p in pp["comparison"]["points"]
    ]
    rows["counts"] = {name: study.panel_counts(q) for name, q in panels.items()}
    return rows
