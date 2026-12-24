"""Use the published PTB figure reduction and the frozen Earth-Sun ranges."""

from fractions import Fraction as F
from itertools import combinations
from math import sqrt

from clocks.solar_potential import hajduch_yb_solar as yb


def shifts(radius):
    """E3/E2 fractional shifts from 1 au in 1e-18. Fixed charge, k=0.

    For the imposed x=u control expand exp(K delta u). For the variational
    exterior use (1-u/2)^(-2K) and certify a rational bracket by powering.
    """
    u = yb.MASS_AU / radius
    z = yb.K * (u - yb.MASS_AU)
    if abs(z) >= F(2, 10**9):
        raise ValueError("outside the solar expansion")
    imposed = (z + z * z / 2 + z**3 / 6) * yb.UNIT
    delta = (1 - u / 2) / (1 - yb.MASS_AU / 2) - 1
    exponent = -2 * yb.K
    var = (
        exponent
        * delta
        * (1 + (exponent - 1) * delta / 2 * (1 + (exponent - 2) * delta / 3))
    )
    eps = F(1, 10**36)
    assert (1 + var - eps) ** 10 <= (1 + delta) ** 139 <= (1 + var + eps) ** 10
    return imposed, var * yb.UNIT


def rounded(value):
    return F(round(value * 10**12), 10**12)


def compare():
    orbit = yb.read("earth_sun")
    distances = {F(r["mjd"]): F(r["range_au"]) for r in orbit if r["role"] == "clock"}
    apses = {r["role"]: shifts(F(r["range_au"])) for r in orbit if r["role"] != "clock"}
    rows = []
    for source in yb.read("ptb_ratio"):
        time = F(source["mjd"])
        radius = distances.pop(time)
        imposed, forced = map(rounded, shifts(radius))
        observed = (F(source["ratio_offset_e18"]) - 376) / yb.RATIO
        rows.append(
            dict(
                mjd=time,
                range_au=radius,
                y=observed,
                sigma=F(source["total_e18"]) / yb.RATIO,
                drift=(time - 59097) / yb.YEAR,
                template=rounded(yb.K * yb.MASS_AU * (1 / radius - 1) * yb.UNIT),
                imposed=imposed,
                forced=forced,
                common=F(0),
                gr=F(0),
            )
        )
    assert not distances and len(rows) == 69
    summary = {}
    for model in ["gr", "common", "imposed", "forced"]:
        for r in rows:
            r["adjusted"] = r["y"] - r[model]
        coeff, _, chi = yb.fit(rows, [], "adjusted")
        summary[model + "_chi2"] = float(chi)
        summary[model + "_zero"] = float(coeff[0])
        for r in rows:
            r[model + "_residual"] = coeff[0] - r.pop("adjusted")
    for j, key in enumerate(["imposed", "forced"]):
        summary[key + "_amp_e18"] = float(
            (apses["perihelion"][j] - apses["aphelion"][j]) / 2
        )
    for extra, tag in [([], ""), (["drift"], "drift_")]:
        coeff, cov, chi = yb.fit(rows, ["template"] + extra)
        summary[tag + "slope"] = float(coeff[1])
        summary[tag + "error"] = sqrt(float(cov[1][1]))
        summary[tag + "free_chi2"] = float(chi)

    def contrast(pair):
        a, b = pair
        return (a["forced_residual"] - b["forced_residual"]) / (a["sigma"] + b["sigma"])

    a, b = max(combinations(rows, 2), key=lambda pair: abs(contrast(pair)))
    summary["contrast"] = dict(
        earlier=float(a["mjd"]),
        later=float(b["mjd"]),
        observed=float(a["y"] - b["y"]),
        forced=float(a["forced"] - b["forced"]),
        sum_errors=float(a["sigma"] + b["sigma"]),
        widths=abs(float(contrast((a, b)))),
    )
    return summary, [{k: float(v) for k, v in r.items()} for r in rows]
