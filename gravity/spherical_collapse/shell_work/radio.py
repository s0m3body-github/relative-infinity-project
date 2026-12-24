"""Solar bending relative to J1304 in the published BF080 astrometry."""

from collections import defaultdict
from functools import lru_cache
from math import sqrt
from statistics import fmean

from quantum.electron_current.field_analysis import dot, solve
from .solar import rows
from .work import ppn

SOURCE = "https://arxiv.org/abs/0904.3992"
BANDS = ("43GHz", "23GHz", "15GHz")


def fit(points, shared=False):
    x = [-p["D"] / 2 for p in points]
    y = [p["y"] for p in points]
    cov = []
    for i, p in enumerate(points):
        row = []
        for j, q in enumerate(points):
            val = p["se"] ** 2 if i == j else 0
            if shared and (p["src"], p["axis"]) == (q["src"], q["axis"]):
                val += dot(p["control_amplitudes"], q["control_amplitudes"])
            row.append(val)
        cov.append(row)
    invx, invy = zip(*solve(cov, zip(x, y)))
    weight = dot(x, invx)
    optimum = dot(x, invy) / weight
    chi0 = dot(y, invy)
    return dict(
        lambda_fit=optimum,
        lambda_se=1 / sqrt(weight),
        zero_chi2=chi0,
        reduced_chi2=(chi0 - weight * optimum**2) / (len(y) - 1),
        n=len(y),
    )


@lru_cache
def radio_result():
    raw = rows("vlba_positions.csv")
    geom = {
        (r["source"], r["session"], r["band"]): r for r in rows("vlba_geometry.csv")
    }
    errors = {
        (r["source"], r["session"], r["band"], r["axis"]): float(r["error_mas"])
        for r in rows("vlba_controls.csv")
    }
    sigma = {
        (r["source"], r["session"], r["band"], r["axis"]): float(r["error_mas"])
        for r in raw
    }
    points = defaultdict(list)
    for r in raw:
        src, day, band, axis = (r[k] for k in ("source", "session", "band", "axis"))
        d = []
        base = []
        control = []
        for freq in BANDS:
            w = [1 / errors[src, t, freq, axis] ** 2 for t in ("Oct01", "Oct18")]
            raw_d = float(geom[src, day, freq][axis + "_mas"])
            offset = sum(
                a * float(geom[src, t, freq][axis + "_mas"])
                for t, a in zip(("Oct01", "Oct18"), w)
            ) / sum(w)
            d.append(raw_d - offset)
            base.append(raw_d)
            control.append(1 / sqrt(sum(w)))
        if band == "corona_free":
            # The intercept of the authors' position versus inverse-frequency-squared fit.
            w = [1 / sigma[src, day, freq, axis] ** 2 for freq in BANDS]
            f = [float(freq[:-3]) ** -2 for freq in BANDS]
            s0 = sum(w)
            s1 = dot(w, f)
            s2 = sum(a * b * b for a, b in zip(w, f))
            coeff = [a * (s2 - s1 * b) / (s0 * s2 - s1 * s1) for a, b in zip(w, f)]
        else:
            coeff = [int(freq == band) for freq in BANDS]
        points[band].append(
            dict(
                src=src,
                day=day,
                axis=axis,
                y=float(r["position_mas"]),
                se=float(r["error_mas"]),
                D=dot(coeff, d),
                session_D=dot(coeff, base),
                control_amplitudes=[a * b for a, b in zip(coeff, control)],
            )
        )
    fits = {k: fit(v) for k, v in points.items()}
    for band in BANDS[:2]:
        fits[band + "_except_Oct05"] = fit(
            [p for p in points[band] if p["day"] != "Oct05"]
        )
    corona = points["corona_free"]
    fits["shared_controls"] = fit(corona, shared=True)
    fits["session_geometry_only"] = fit([dict(p, D=p["session_D"]) for p in corona])
    return dict(
        coordinate_count=len(corona),
        fits=fits,
        positions=corona,
        flat_rulers_rms_mas=sqrt(fmean((-p["D"] / 2 - p["y"]) ** 2 for p in corona)),
        full_rms_mas=sqrt(fmean(p["y"] ** 2 for p in corona)),
    )


def report():
    from simulator.evidence import Reading, Score, paired_report

    r = radio_result()
    p = r["positions"]

    def score(gamma):
        predicted = [float((1 + gamma) / 2 - 1) * v["D"] for v in p]
        chisq = sum(((a - v["y"]) / v["se"]) ** 2 for a, v in zip(predicted, p))
        return Score(
            predicted,
            chisq <= 31.411,
            dict(
                chi2=chisq,
                coordinates=len(p),
                lambda_fit=r["fits"]["corona_free"]["lambda_fit"],
                lambda_se=r["fits"]["corona_free"]["lambda_se"],
                half_bending_rms_mas=r["flat_rulers_rms_mas"],
            ),
        )

    return paired_report(
        "vlba-solar-shell-work",
        SOURCE,
        "20 corona-corrected Table 4 positions at the fixed prediction. Descriptive diagonal chi-square at most 31.411.",
        "First-order Schwarzschild bending through the same differential reduction",
        "mas",
        [
            Reading(" ".join((v["src"], v["day"], v["axis"])), v["y"], v["se"])
            for v in p
        ],
        score(ppn()[1]),
        score(1),
        family="General relativity",
    )
