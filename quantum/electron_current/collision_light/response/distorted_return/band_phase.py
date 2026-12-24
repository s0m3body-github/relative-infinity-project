"""Cross-angle feasibility of rotating the Born-subtracted J=5..16 amplitude together."""

import csv
import json
from math import acos, atan2, cos, degrees, fsum, hypot, pi, radians, sin
from pathlib import Path
from ..angular_exchange import primary

HERE = Path(__file__).parent
BAND = "J 5–16"


def intensity(fixed, rotated, weight):
    cross = 2 * weight * fixed.conjugate() * rotated
    return (weight * (abs(fixed) ** 2 + abs(rotated) ** 2), cross.real, -cross.imag)


def add(lhs, rhs, scale=1):
    return tuple(a + scale * b for a, b in zip(lhs, rhs, strict=True))


def value(coeff, angle):
    a, b, c = coeff
    t = radians(angle)
    return a + b * cos(t) + c * sin(t)


def intervals(constraints):
    """Closed intervals in signed degrees for a+b cos(phi)+c sin(phi) >= 0."""
    cuts = {-pi, pi}
    for a, b, c in constraints:
        radius = hypot(b, c)
        if radius and abs(a) <= radius:
            centre = atan2(c, b)
            delta = acos(-a / radius)
            cuts.update(
                (t + pi) % (2 * pi) - pi for t in (centre - delta, centre + delta)
            )
    cuts = sorted(cuts)

    def inside(t):
        return all(
            a + b * cos(t) + c * sin(t) >= -2e-14 * (abs(a) + abs(b) + abs(c))
            for a, b, c in constraints
        )

    spans = [(a, b) for a, b in zip(cuts, cuts[1:]) if inside((a + b) / 2)]
    spans.extend((t, t) for t in cuts if inside(t))
    merged = []
    for a, b in sorted(spans):
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
        else:
            merged.append((a, b))
    return [(degrees(a), degrees(b)) for a, b in merged]


def ratio_rows():
    path = HERE.parent / "material_channels/data/williams1981_ratios.csv"
    with path.open() as stream:
        return {
            int(r["angle_deg"]): tuple(
                float(r[k]) for k in ("s_over_p", "s_over_p_2sd", "kingston_s_over_p")
            )
            for r in csv.DictReader(stream)
        }


def observable(parts, kind):
    s, p = parts
    if kind == "summed":
        return add(s, p), (1, 0, 0)
    if kind == "two_s":
        return s, (1, 0, 0)
    if kind == "two_p":
        return p, (1, 0, 0)
    if kind == "s_over_p":
        if p[0] <= hypot(*p[1:]):
            raise ArithmeticError("The ratio needs a positive 2p denominator")
        return s, p
    raise ValueError(kind)


def constraint(parts, kind, reading, width):
    num, den = observable(parts, kind)
    low = add(num, den, -(reading - width))
    high = add(tuple((reading + width) * x for x in den), num, -1)
    return [low, high]


def readings(parts, angle):
    s, p = (value(v, angle) for v in parts)
    return dict(summed=s + p, s_over_p=s / p)


def summed_channels(channels):
    return tuple(tuple(fsum(v[k] for v in part) for k in range(3)) for part in channels)


def preflight():
    saved = json.loads((HERE / "data/williams-bands.json").read_bytes())["targets"]
    ratio, width, _ = ratio_rows()[100]
    out = {}
    all_constraints = []
    for n, r in saved.items():
        channels = [[], []]
        for name, part in r["contributions"].items():
            z = {k: complex(*v) for k, v in part["amplitudes"].items()}
            strongest = max(z, key=lambda key: abs(z[key]))
            weight = part["diagonal"][strongest] / abs(z[strongest]) ** 2
            d = z.pop(BAND)
            channels[0 if name.startswith("2s ") else 1].append(
                intensity(sum(z.values()), d, weight)
            )
        parts = summed_channels(channels)
        limits = constraint(
            parts, "summed", r["observed"], r["printed_two_sd"]
        ) + constraint(parts, "s_over_p", ratio, width)
        all_constraints += limits
        baseline = readings(parts, 0)
        if abs(baseline["summed"] - r["predicted"]) > 1e-12:
            raise ArithmeticError("Archived intensity changed")
        out[n] = dict(
            baseline=baseline,
            minus_45=readings(parts, -45),
            allowed_degrees=intervals(limits),
        )
    return dict(
        convention="Multiply the Born-subtracted J=5..16 correction by exp(+i phi)",
        targets=out,
        common_degrees=intervals(all_constraints),
    )


def angular_coefficients(low, angle):
    from ... import readout

    early, through, full = (
        readout.amplitudes(low, 54.4, angle, lmax=j) for j in (4, 16, 112)
    )
    channels = [[], []]
    for i in (1, 2, 3):
        speed, spins = full[i]
        for s, z in enumerate(spins):
            d = through[i][1][s] - early[i][1][s]
            weight = speed * readout.SPIN_WEIGHTS[s] * (2 if i == 3 else 1)
            channels[0 if i == 1 else 1].append(intensity(z - d, d, weight))
    parts = summed_channels(channels)
    direct = readout.intensities(low, 54.4, angle)
    if (
        max(
            abs(value(x, 0) - direct[k])
            for x, k in zip(parts, ("two_s", "two_p"), strict=True)
        )
        > 1e-12
    ):
        raise ArithmeticError("Phase-zero orbital detector changed")
    return parts


def panel(low):
    specs = [
        (
            r.angle,
            r.label,
            "summed" if family == "summed" else r.channel,
            r.observed,
            r.two_sd,
            r.reference,
        )
        for family in ("summed", "orbitals")
        for r in primary.points(family)
    ]
    specs.extend((a, "2s/2p", "s_over_p", *r) for a, r in ratio_rows().items())
    coeff = {a: angular_coefficients(low, a) for a in sorted({s[0] for s in specs})}
    anchor = []
    joint = []
    reference = []
    rows = []
    for a, label, kind, obs, width, ref in specs:
        limits = constraint(coeff[a], kind, obs, width)
        num, den = observable(coeff[a], kind)
        baseline = value(num, 0) / value(den, 0)
        if a == 100 and kind in ("summed", "s_over_p"):
            anchor += limits
        if abs(ref - obs) <= width:
            reference += limits
            if abs(baseline - obs) <= width:
                joint += limits
        rows.append(
            dict(
                angle_deg=a,
                label=label,
                observable=kind,
                observed=obs,
                printed_two_sd=width,
                reference=ref,
                reference_residual=ref - obs,
                baseline=baseline,
                baseline_residual=baseline - obs,
                inequalities=limits,
                allowed_degrees=intervals(limits),
            )
        )
    conflicts = [
        dict(angle_deg=r["angle_deg"], label=r["label"])
        for r in rows
        if abs(r["reference_residual"]) <= r["printed_two_sd"]
        and not intervals(anchor + r["inequalities"])
    ]
    return dict(
        anchor_degrees=intervals(anchor),
        anchor_and_joint_control_degrees=intervals(anchor + joint),
        all_reference_passing_degrees=intervals(reference),
        individual_conflicts_with_anchor=conflicts,
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(preflight(), indent=2, allow_nan=False))
