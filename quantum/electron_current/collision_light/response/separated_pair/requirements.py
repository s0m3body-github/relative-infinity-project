"""Invert the angular measurements for every allowed transfer on the physical rotation branch."""

from math import atan, pi
from ... import readout
from ..angular_exchange import heldout, primary, exchange
from ..channel_transfer import transfer

DEN = (1.0, 0.0, 2.0, 0.0, 1.0)


def windows(numerator, denominator, low, high):
    """Both inequalities must hold for x=tan(alpha/2) in [-1,1]."""
    polynomials = [
        [n - low * d for n, d in zip(numerator, denominator, strict=True)],
        [high * d - n for n, d in zip(numerator, denominator, strict=True)],
    ]
    cuts = {-1.0, 1.0}
    for coeff in polynomials:
        cuts.update(transfer._turns(coeff, -1.0, 1.0))
        # A double root can be a single admissible angle.
        deriv = [i * c for i, c in enumerate(coeff) if i]
        for x in transfer._turns(deriv, -1.0, 1.0):
            if abs(transfer._poly(coeff, x)) < 5e-14 * max(map(abs, coeff)):
                cuts.add(x)
    cuts = sorted(cuts)

    def inside(x):
        return all(
            transfer._poly(p, x) >= -5e-14 * max(map(abs, p)) for p in polynomials
        )

    ranges = [(l, h) for l, h in zip(cuts, cuts[1:]) if inside((l + h) / 2)]
    ranges += [(x, x) for x in cuts if inside(x)]
    return [[2 * atan(l), 2 * atan(h)] for l, h in merge(ranges)]


def merge(ranges):
    result = []
    for a, b in sorted(ranges):
        if result and a <= result[-1][1] + 2e-14:
            result[-1][1] = max(result[-1][1], b)
        else:
            result.append([a, b])
    return result


def joint(groups):
    feasible = [[-pi / 2, pi / 2]]
    for group in groups:
        feasible = merge(
            (max(a, c), min(b, d))
            for a, b in feasible
            for c, d in group
            if max(a, c) <= min(b, d)
        )
    return feasible


def ratio_extrema(numerator, denominator):
    # Stationary points solve N' D - N D' = 0 on the half-angle coordinate.
    derivative = [0.0] * (len(numerator) + len(denominator) - 2)
    for i, c in enumerate(numerator):
        for j, d in enumerate(denominator):
            if i != j:
                derivative[i + j - 1] += (i - j) * c * d
    xs = [-1.0, *transfer._turns(derivative, -1.0, 1.0), 1.0]
    pairs = [
        (transfer._poly(numerator, x) / transfer._poly(denominator, x), 2 * atan(x))
        for x in xs
    ]
    return dict(minimum=min(pairs), maximum=max(pairs))


def study(n, seeded):
    from ..pair_contact import diagnostics
    from . import crossing_build as build

    tables = {}
    extrema = {}
    full_turn = {}
    groups = {}
    for energy in (50.0, 54.4):
        raw = build.columns(n, seeded, energy)
        modes = exchange.modes(raw, "outside")

        def coeff(angle, observable):
            return transfer.curve(raw, energy, angle, observable, modes).coefficients

        if energy == 50:
            obs = list(heldout.observations())
            for key in ("nominal", "tight", "wide"):
                rows = {}
                for r in obs:
                    a = r["angle_deg"]
                    band = (
                        [2 * r["lower"] - r["observed"], 2 * r["upper"] - r["observed"]]
                        if key == "nominal"
                        else [r[key + "_low"], r[key + "_high"]]
                    )
                    rows[a] = windows(coeff(a, "excitation"), DEN, *band)
                tables[key] = rows
                groups[key] = joint(rows.values())
            continue
        sums, ratios = diagnostics.angular_data()
        for a, r in sums.items():
            tables[f"sum{a}"] = windows(
                coeff(a, "excitation"),
                DEN,
                r.observed - r.two_sd,
                r.observed + r.two_sd,
            )
            obs, err = (float(ratios[a][k]) for k in ("s_over_p", "s_over_p_2sd"))
            p = coeff(a, "two_p")
            if min(transfer.Curve(p).envelope(-pi / 2, pi / 2)) <= 0:
                raise ValueError("The ratio needs a positive denominator")
            s = coeff(a, "two_s")
            tables[f"ratio{a}"] = windows(s, p, obs - err, obs + err)
            extrema[a] = ratio_extrema(s, p)

        # Cover the second half of a whole period by alpha = beta + pi.
        # Multiplication by z^4 maps N(-1/z) to another quartic, including z=0.
        def shifted(numbers):
            return tuple((-1) ** i * c for i, c in reversed(list(enumerate(numbers))))

        s, p = (shifted(coeff(100, k)) for k in ("two_s", "two_p"))
        if transfer.Curve(p).envelope(-pi / 2, pi / 2)[0] <= 0:
            raise ValueError("Unbounded ratio on the second chart")
        other = ratio_extrema(s, p)
        for key in ("minimum", "maximum"):
            v, beta = other[key]
            alpha = (beta + 2 * pi) % (2 * pi) - pi
            pair = extrema[100][key], (v, alpha)
            full_turn[key] = (min if key == "minimum" else max)(pair)
        v, alpha = full_turn["maximum"]
        projected = exchange.transform(raw, {energy: alpha}, "outside", modes)
        direct = readout.intensities(projected, energy, 100)
        full_turn["direct_maximum"] = direct["two_s"] / direct["two_p"]
        if abs(full_turn["direct_maximum"] - v) > 1e-11:
            raise ArithmeticError("Direct rotation and polynomial maximum disagree")
        for r in primary.points("orbitals"):
            tables[f"{r.angle}_{r.label}"] = windows(
                coeff(r.angle, r.channel),
                DEN,
                r.observed - r.two_sd,
                r.observed + r.two_sd,
            )
    for name, keys in [
        ("forward", ["10_2p"]),
        ("backward", ["sum100"]),
        ("sum_and_split", ["sum100", "ratio100"]),
        ("forward_and_backward", ["10_2p", "sum100"]),
        ("forward_backward_split", ["10_2p", "sum100", "ratio100"]),
    ]:
        groups[name] = joint(tables[k] for k in keys)
    cal = readout.archive(
        build.DATA / f"crossing-{n}-{'seeded' if seeded else 'original'}.json"
    )["median"]
    order = {}
    for fifty in ("nominal", "tight", "wide"):
        for obs in (
            "forward",
            "backward",
            "forward_and_backward",
            "forward_backward_split",
        ):
            for tag, (a, b) in {
                "central": (cal["observed"], cal["observed"]),
                "pixels": (cal["pixel_lower"], cal["pixel_upper"]),
                "bars": (cal["lower"], cal["upper"]),
            }.items():
                monotone = {"increasing": False, "decreasing": False}
                for l, h in groups[fifty]:
                    for i, j in groups[obs]:
                        monotone["increasing"] |= max(l, i) <= min(j, b)
                        monotone["decreasing"] |= max(a, i) <= min(j, h)
                order[f"{fifty}/{obs}/{tag}"] = monotone
    return dict(
        angle_domain=[-pi / 2, pi / 2],
        tables=tables,
        ratio_extrema=extrema,
        backward_ratio_full_turn=full_turn,
        groups=groups,
        calibration=cal,
        monotone=order,
    )


if __name__ == "__main__":
    from ... import generate
    from . import crossing_build as build

    for seeded in (False, True):
        generate.save_json(
            build.DATA / f"windows-34-{'seeded' if seeded else 'original'}.json",
            study(34, seeded),
        )
