"""Outward rational error bounds for the same echo on every finer grid."""

from fractions import Fraction as F
from flint import fmpq as Q
from gravity.static_fields.compare_static_gravity import root_bounds
from .experiment import MODES
from .transfer import susceptibility, rest_frame, relative_transfer_bound


def frac(x):
    return F(int(x.p), int(x.q))


def certificate(tilt, cells):
    if cells < 8 or cells % 4:
        raise ValueError("Specify a grid containing both marker centres")
    pi_lo, pi_hi = F(333, 106), F(355, 113)
    theta2 = (2 * pi_hi / cells) ** 2
    k2, B = rest_frame(tilt)
    inv = B.inv()
    kap_lo, _ = root_bounds(frac(k2), 10**15)
    scale_lo, scale_hi = root_bounds(frac(B[0, 0]), 10**15)
    length_hi = scale_hi / 4
    echo = recoil = F(0)
    for n in MODES:
        num, den = susceptibility(tilt, n)
        rational = frac(
            relative_transfer_bound(tilt, n, Q(theta2.numerator, theta2.denominator))
        )
        # sin(theta/2) >= (theta/2)(1-theta^2/24).
        phase_error = (1 + rational) / (1 - theta2 / 24) ** 2 - 1
        axes = sum(abs(v) for v in n)
        shape = F(1, 2**axes)
        # Each of deposition and interpolation is a contraction.  Both differ
        # from their continuous mode by at most axes*theta²/6. At a grid
        # centre the derivative uses sin(theta)/theta on the differentiated axis.
        total = phase_error + 2 * axes * theta2 / 6
        phi = 3 * shape * abs(frac(num[0] / den[0])) / (2 * pi_lo * kap_lo**3)
        accel = 2 * pi_hi * abs(n[0]) / scale_lo
        echo += phi * total * (4 * length_hi + 3 * length_hi**2 * accel)
        cm = 2 * pi_hi * shape * abs(sum(frac(inv[0, j]) * n[j] for j in range(3)))
        recoil += phi * total * cm

    # Outward rounding to a millionth in coefficient units.
    def upper(v):
        return (int(-(-v * 10**6 // 1))) / 10**6

    return dict(
        tilt=tilt,
        cells=cells,
        echo_to_limit=upper(echo),
        echo_between_grids=upper(2 * echo),
        recoil_to_limit=upper(recoil),
        recoil_between_grids=upper(2 * recoil),
    )


if __name__ == "__main__":
    import json

    print(
        json.dumps(
            [certificate(t, n) for t in (1, -1) for n in (16, 32, 64, 128, 256, 1024)],
            indent=2,
        )
    )
