"""Rank only exact matches under the declared interventions and resource units."""
from math import sqrt

from .links import arrival

ROUTES = {"spatial": (), "one": (1,), "two": (1, 1)}


def dominates(left, right):
    if any(v is None for v in [*left, *right]):
        return False
    pairs = list(zip(left, right, strict=True))
    return all(x <= y for x, y in pairs) and any(x < y for x, y in pairs)


def compare():
    """Equal delivery vectors imply identical signs on every shared input list.

    The ordinary 45-degree target must be met. A cut is an added distinguishing
    intervention, with no imported requirement for what should happen after it.
    """
    out = {}
    for task, operations in (("ordinary", (False,)), ("one_cut", (False, True))):
        rows = {}
        for key, routes in ROUTES.items():
            received = [arrival(routes, cut) <= 1 for cut in operations]
            # Count the ordinary message and every additional copy launched
            # at preparation of the interrogation, even if it arrives too late.
            rows[key] = dict(delivery=received,
                             at_45=[sqrt(.5) if i else .5 for i in received],
                             cost=[len(routes), 1+len(routes), arrival(routes)])
        valid = {k: v for k, v in rows.items() if v["delivery"][0]}
        beaten = {}
        for name, row in valid.items():
            by = [k for k, other in valid.items() if other["delivery"] == row["delivery"]
                  and dominates(other["cost"], row["cost"])]
            if by:
                beaten[name] = by
        out[task] = dict(candidates=rows, dominated=beaten,
                         rejected=sorted(rows.keys()-valid.keys()),
                         retained=sorted(valid.keys()-beaten.keys()))
    return out


def static_map():
    """Map the published static, isotropic exteriors to two weak coefficients."""
    rows = {}
    for clock, d in (("one", .5), ("split", .5), ("limit", .5), ("checks", .25)):
        # f = 1-u+d*u², h = 1+u+e*u². The optical index is h/f.
        for ruler, e in (("inverse", 1-d), ("harmonic", .25)):
            beta = .5+d
            residual = (beta-1) - (-2.7e-5)
            rows[clock+"/"+ruler] = dict(
                beta=beta, gamma=1., bend2_pi=2+(2+e-d),
                park_signed=residual, inside=abs(residual) <= 2*3.9e-5,
                open=["xi", "alpha1", "alpha2", "alpha3", "zeta1", "zeta2", "zeta3", "zeta4"])
    return rows
