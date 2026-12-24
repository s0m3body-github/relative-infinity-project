"""One TDB Double Pulsar orbit. SI except for GM/c³, quoted times and angles."""

import math
from synthesis.relativity.motion import rotation

G, C = rotation.G, rotation.C
SUN = 4.9254909476412675e-6
NU = 44.05406864196281
YEAR_DEG = 365.25 * 86400 * 180 / math.pi
DAYS = 0.1022515592973
N = 2 * math.pi / (DAYS * 86400)
E = 0.087777023
TRUNCATED = dict(mf=0.0, second=0.0, wave=0.0)
# Value, lower and upper error. See README for the dependent reductions.
DATA = {
    "x": (1.415028603, 92e-9, 92e-9),
    "x_h": (1.415028299, 88e-9, 88e-9),
    "advance": (16.899323, 0.000013, 0.000013),
    "advance_h": (16.899321, 0.000037, 0.000037),
    "zs": (9.65, 0.15, 0.15),
    "zs_h": (9.669, 0.077, 0.077),
    "range": (6.162, 0.021, 0.021),
    "range_h": (6.163, 0.016, 0.016),
    "b": (1.5161, 0.0016, 0.0016),
    "gamma": (384.045, 0.094, 0.094),
    "decay": (-1.247752, 0.000079, 0.000079),
    "spin": (5.16, 0.34, 0.32),
    "spin_subband": (5.31, 0.41, 0.42),
    "spin_iterative": (5.27, 0.08, 0.07),
    "spin_breton": (4.77, 0.65, 0.66),
    "scintillation": (1.9, 0.5, 0.5),
    "eclipse": (0.501, 0.001, 0.001),
    "coles": (0.29, 0.14, 0.14),
    "polarization": (1.6, 0.1, 0.1),
}
TARGETS = ("b", "gamma", "range", "range_h", "decay", "spin", "spin_breton")
MAIN = ("x", "x_h", "advance", "advance_h", "zs", "zs_h", *TARGETS)


def bounds(name):
    mean, lo, hi = DATA[name]
    return (mean - 2 * lo, mean + 2 * hi)


def common(name):
    a, b = bounds(name), bounds(name + "_h")
    if min(a[1], b[1]) < max(a[0], b[0]):
        raise ValueError("inconsistent calibration")
    return max(a[0], b[0]), min(a[1], b[1])


COMMON_X = common("x")
KRAMER = (0.65 - 2 * 0.05, 0.65 + 2 * 0.05)
RICKETT = bounds("scintillation")
MERGED = (min(KRAMER[0], RICKETT[0]), max(KRAMER[1], RICKETT[1]))
ALL_GEOMETRY = (bounds("coles")[0], MERGED[1])


def distance(x, band):
    return max(0.0, band[0] - x, x - band[1])


def tilt(zs):
    return math.degrees(2 * math.asin(math.sqrt(0.5 * math.exp(-zs))))


def controls(campaign):
    if campaign == "common":

        def pick(name):
            return sum(common(name)) / 2

    elif campaign in ("kramer", "hu"):

        def pick(name):
            return DATA[name + ("_h" if campaign == "hu" else "")][0]

    else:
        raise ValueError(campaign)
    return dict(angle=tilt(pick("zs")), x=pick("x"), advance=pick("advance"))


def solve(
    inertia,
    angle=tilt(9.65),
    x=DATA["x"][0],
    advance=DATA["advance"][0],
    n=N,
    e=E,
    spin=1.0,
    second=1.0,
    mf=1.0,
    loss=1.0,
    wave=1.0,
    current=1.0,
    transport=1.0,
    mp=math,
):
    """I in 10^38 kg m². Broadcast over controls using numpy as mp if desired."""
    d = 1 - e * e
    s = mp.cos(angle * (math.pi / 180))
    base = advance / (n * YEAR_DEG) * d / 3
    beta = mp.sqrt(base)
    b = n * x / (beta * s)
    # Coupled projection and apsidal inversion. S/L in SI with T=GM/c³.
    for _ in range(7):
        a = 1 - b
        t = beta**3 / n
        corr = 1 + mf * (3 - a * b / 3) * beta**2
        f = (39 * a * a / 4 + 27 * b * b / 4 + 15 * a * b) / d - (
            13 * a * a / 4 + b * b / 4 + 13 * a * b / 3
        )
        orbital = a * b * t * t * float(C**5) / G * mp.sqrt(d) / beta
        spin_a = spin * beta**2 * b * (4 * a * current + 3 * b * transport) / (2 * d)
        drag = -2 * spin_a * (2 * math.pi * NU * inertia * 1e38) / orbital
        two = 3 * f * beta**4 / d * second
        b = n * x * corr / (beta * s)
        beta = mp.sqrt(base - (drag + two) * d / 3)
    scale = n * YEAR_DEG
    xp = beta * b * s / (n * corr)
    omega = scale * (3 * beta**2 / d + two + drag)
    potential = 1e6 * e / n * beta**2 * b
    motion = potential * b
    ecc = (1 + 73 * e**2 / 24 + 37 * e**4 / 96) / d**3.5
    quad = -192 * math.pi * rotation.SHEAR * beta**5 * a * b * ecc * 1e12
    spin_loss = loss * 0.000023 * inertia
    return dict(
        mass_a=t * a / SUN,
        mass_b=t * b / SUN,
        beta=beta,
        tilt=angle,
        x=xp,
        b=xp * a / b,
        zs=-mp.log(2 * mp.sin(angle * (math.pi / 360)) ** 2),
        advance=omega,
        second=scale * two,
        drag=scale * drag,
        range=1e6 * t * b,
        spin=spin
        * scale
        * beta**2
        * a
        * (4 * b * current + 3 * a * transport)
        / (2 * d),
        gamma=potential + motion,
        potential=potential,
        motion=motion,
        quadrupole=quad,
        spin_loss=spin_loss,
        decay=quad + spin_loss - 0.0000175 * wave,
    )


def reading(q, k):
    if k in ("scintillation", "eclipse", "coles", "polarization"):
        return q["tilt"]
    if k.startswith("spin_"):
        return q["spin"]
    return q[k.removesuffix("_h")]


def signed(q, mp=math):
    out = {}
    for k, (v, lo, hi) in DATA.items():
        delta = reading(q, k) - v
        out[k] = delta / (
            lo
            if lo == hi
            else (
                (hi if delta >= 0 else lo)
                if mp is math
                else mp.where(delta >= 0, hi, lo)
            )
        )
    return out


def spin_bounds():
    """Conservative outer bounds, independent of the shell-density profile."""
    from gravity.orbits.geodetic.records import report

    (point,) = report()["comparison"]["points"]
    geo = sorted(
        (point["observed"] + j * 1.96 * point["observed_se"]) / point["hajduch"]
        for j in (-1, 1)
    )
    current = rotation.earth()["common"]
    # Allow either campaign's x box, both inclination senses and all reductions.
    xl, xh = bounds("x_h")[0], bounds("x")[1]
    bl, bh = bounds("b")
    al, ah = bl / (bl + xh), bh / (bh + xl)
    nl, nh = [2 * math.pi / ((DAYS + j * 2e-12) * 86400) for j in (1, -1)]
    # beta = n(x_A+x_B) * corr / sin i on beta<.01, e<.09
    vl = nl * (xl + bl)
    vh = nh * (xh + bh) * (1 + 3 * 0.01**2) / math.cos(math.radians(ALL_GEOMETRY[1]))
    Lmin = al * (1 - ah) * vl**5 / nh**2 * float(C**5) / G * math.sqrt(1 - 0.09**2)
    torque = 2 * math.pi * NU * 4e38 / Lmin
    drag = (1 - al) * (4 * current[1] * ah + 3 * geo[1] * (1 - al)) * torque / 3
    # Positive f<10. a*(4c*(1-a)+3g*a) increases over this range.
    kl, kh = bounds("advance")
    low = (
        kl * al * (4 * current[0] * (1 - al) + 3 * geo[0] * al) / (6 * (1 + 10 * vh**2))
    )
    high = kh * ah * (4 * current[1] * (1 - ah) + 3 * geo[1] * ah) / (6 * (1 - drag))
    # With current scale free, include its change to the back reaction too.
    target = bounds("spin_iterative")[0]
    rhs = 6 * target
    # Upper bound on numerator uses a=ah for c within [0.9,1.1].
    need = (rhs - 3 * geo[1] * (kh * ah**2 + rhs * (1 - al) ** 2 * torque / 3)) / (
        4 * (kh * ah * (1 - ah) + rhs * (1 - al) * ah * torque / 3)
    )
    return dict(
        current=current,
        transport=geo,
        mass_fraction=[al, ah],
        beta=[vl, vh],
        max_drag_fraction=drag,
        precession=[low, high],
        min_iterative_current=need,
    )


def eclipse_geometry():
    """Separation-only hypothesis. Positive epoch weights, straight rays, rigid radius."""
    # Lower Table 2, both fixed and free precession fits. Use the larger upper ends.
    zmax = max(0.5408 + 2 * 0.0009, 0.5406 + 2 * 0.0009)
    xmax = 0.927 + 2 * 0.002
    # Cover all of 2019 through 2023, padding the conjunction argument by two degrees.
    start, end = [
        204.753686 + (mjd - 55700.23301754) * DATA["advance"][0] / 365.25
        for mjd in (58484, 60310)
    ]
    low, high = 331, 421
    if not low < start - 2 < end + 2 < high:
        raise ValueError("outside apsidal range")
    ratio = (1 + 0.088 * math.sin(math.radians(high))) / (
        1 + 0.088 * math.sin(math.radians(low))
    )
    product = math.radians(zmax * xmax)
    hu_min = tilt(bounds("zs_h")[1])
    return dict(
        angle_product=0.5408 * 0.927,
        apsides=[start, end],
        max_radius_ratio=ratio,
        same_weights=math.degrees(math.asin(product)),
        free_weights=math.degrees(math.asin(product * ratio)),
        hu_min=hu_min,
        kramer_min=tilt(bounds("zs")[1]),
        needed_radius_ratio=math.sin(math.radians(hu_min)) / (product * ratio),
    )
