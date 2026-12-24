"""Rigorous angular count-ratio bounds for the archived finite collision, using Arb balls."""

import argparse
import csv
from math import inf, nextafter
from pathlib import Path

from flint import acb, arb, ctx

from .. import readout

# Target orbital, magnetic substate, spin-averaged multiplicity.
CHANNELS = ((0, 0, 1), (1, 0, 1), (2, 0, 1), (2, 1, 2))
SPINS = (arb(1) / 4, arb(3) / 4)


def outward(ball, upper):
    return nextafter(
        float(ball.upper() if upper else ball.lower()), inf if upper else -inf
    )


def harmonics(degree):
    # P_j(cos theta) follows by multiplying the two binomial generating functions.
    central = [arb(1)]
    for n in range(1, degree + 1):
        central.append(central[-1] * (2 * n - 1) / (2 * n))
    result = []
    for j in range(degree + 1):
        result.append(
            [
                (p, central[(j - p) // 2] * central[(j + p) // 2] * (2 if p else 1))
                for p in range(j % 2, j + 1, 2)
            ]
        )
    return result


def electric_cg(j, total, m):
    """<1 m j -m | total 0> for allowed incident parity j=total±1."""
    den = arb(2 * j + 1)
    if total == j + 1:
        return (arb(j) / (2 * den)).sqrt() if m else (arb(j + 1) / den).sqrt()
    if total == j - 1:
        return (arb(j + 1) / (2 * den)).sqrt() if m else -(arb(j) / den).sqrt()
    raise ValueError("Invalid dipole partial wave")


class Scattering:
    def __init__(self, run, energy):
        target = run["target"]
        self.incident = (2 * arb(energy) / arb(readout.HARTREE_EV)).sqrt()
        self.outgoing = [
            (self.incident**2 + 2 * (arb(target["energies"][0]) - arb(e))).sqrt()
            for e in target["energies"]
        ]
        self.r = list(map(arb, target["edge"]))
        self.overlaps = [list(map(arb, v)) for v in target["overlaps"]]
        self.degree = run["settings"]["lmax"] + 1
        series = harmonics(self.degree)
        self.coefficients = [
            [[acb(0) for _ in series] for _ in SPINS] for _ in CHANNELS
        ]
        partials = run["partials"][str(float(energy))]
        for total in range(self.degree):
            for a, j, singlet, triplet, born in partials[str(total)]["columns"]:
                k = self.outgoing[a]
                factor = (
                    arb((2 * total + 1) * (2 * j + 1)) / (4 * self.incident * k)
                ).sqrt()
                # Exact fourth root of unity from i^(L-j)/i.
                phase = (1, acb(0, 1), -1, acb(0, -1))[(total - j - 1) % 4]
                for channel, (orbital, m, _) in enumerate(CHANNELS):
                    if orbital != a or (m and j == 0):
                        continue
                    weight = factor * (electric_cg(j, total, m) if a == 2 else 1)
                    if m:
                        weight /= arb(j * (j + 1)).sqrt()
                    for spin, pair in enumerate((singlet, triplet)):
                        column = (acb(*pair) - acb(0, born)) * phase * weight
                        coeff = self.coefficients[channel][spin]
                        for p, legendre in series[j]:
                            coeff[p] += column * legendre * (p if m else 1)
        self.moments = [
            [
                sum(abs(w) * r**i for w, r in zip(overlap, self.r, strict=True))
                for i in range(3)
            ]
            for overlap in self.overlaps
        ]
        self.wave_curvature = [
            [sum(abs(c) * p * p for p, c in enumerate(spin)) for spin in channel]
            for channel in self.coefficients
        ]
        self.rates = [
            [s * mult * self.outgoing[a] / self.incident for s in SPINS]
            for a, _, mult in CHANNELS
        ]

    def amplitudes(self, theta):
        sine, cosine = theta.sin_cos()
        q2, radial = [], []
        for a, k in enumerate(self.outgoing):
            d = (self.incident - k) ** 2 + 4 * self.incident * k * (
                theta / 2
            ).sin() ** 2
            q = d.sqrt()
            moment = arb(0)
            for r, w in zip(self.r, self.overlaps[a], strict=True):
                x = q * r
                sx, cx = x.sin_cos()
                j0 = sx / x
                moment += w * ((j0 - cx) / x if a == 2 else j0)
            radial.append(moment)
            q2.append(d)
        q = q2[2].sqrt()
        born = [
            -2 * (radial[0] - 1) / q2[0],
            -2 * radial[1] / q2[1],
            -2
            * acb(0, 1)
            * arb(3).sqrt()
            * (self.incident - self.outgoing[2] * cosine)
            * radial[2]
            / (q * q2[2]),
            -2
            * acb(0, 1)
            * (arb(3) / 2).sqrt()
            * self.outgoing[2]
            * sine
            * radial[2]
            / (q * q2[2]),
        ]
        trig = [(theta * p).sin_cos() for p in range(self.degree + 1)]
        return [
            [
                born[i]
                + sum(c * v[0 if m else 1] for c, v in zip(spin, trig, strict=True))
                for spin in self.coefficients[i]
            ]
            for i, (_, m, _) in enumerate(CHANNELS)
        ]

    def curvatures(self, start):
        """Bound |f''| in angle radians on [start, pi] for each complex component."""
        result = []
        for i, (a, _, _) in enumerate(CHANNELS):
            k = self.outgoing[a]
            d = (self.incident - k) ** 2 + 4 * self.incident * k * (
                start / 2
            ).sin() ** 2
            u = 2 * self.incident * k
            m0, m1, m2 = self.moments[a]
            # Plane-wave angular representation and normalized harmonic integral.
            b0, b1, b2 = m0 + (a == 0), k * m1, k * m1 + k**2 * m2
            born = 2 * (b2 / d + 2 * b1 * u / d**2 + b0 * (2 * u**2 / d**3 + u / d**2))
            result.append([v + born for v in self.wave_curvature[i]])
        return result

    def support(self, lower_deg, upper_deg, steps):
        if not (
            0 < lower_deg < upper_deg < 180 and isinstance(steps, int) and steps > 0
        ):
            raise ValueError(
                "Supply an interior polar-angle interval and a positive number of steps"
            )
        start = arb(lower_deg) * arb.pi() / 180
        h = (arb(upper_deg) - arb(lower_deg)) * arb.pi() / (180 * steps)
        error = [[v * h * h / 8 for v in channel] for channel in self.curvatures(start)]
        previous = self.amplitudes(start)
        min_x = min_ratio = max_ratio = None
        for n in range(1, steps + 1):
            current = self.amplitudes(start + n * h)
            left, right, slack = [arb(0), arb(0)], [arb(0), arb(0)], [arb(0), arb(0)]
            for i, (a, _, _) in enumerate(CHANNELS):
                sector = int(a > 0)
                for u, v, eps, rate in zip(
                    previous[i], current[i], error[i], self.rates[i], strict=True
                ):
                    left[sector] += rate * abs(u) ** 2
                    right[sector] += rate * abs(v) ** 2
                    # |linear amplitude|^2 differs from linear endpoint intensity by
                    # t(1-t)|u-v|^2. The remaining amplitude error is <= h^2 sup|f''|/8.
                    slack[sector] += rate * (
                        abs(u - v) ** 2 / 4 + 2 * abs(u).max(abs(v)) * eps + eps**2
                    )
            x = left[1].min(right[1]) - slack[1]
            if not x > 0:
                raise ArithmeticError("Refine to resolve the excited-count denominator")
            ra, rb = left[0] / left[1], right[0] / right[1]
            peak = ra.max(rb)
            dr = (slack[0] + peak * slack[1]) / x
            lo, hi = ra.min(rb) - dr, peak + dr
            min_x = x if min_x is None else min_x.min(x)
            min_ratio = lo if min_ratio is None else min_ratio.min(lo)
            max_ratio = hi if max_ratio is None else max_ratio.max(hi)
            previous = current
        return dict(
            ratio_lower=outward(min_ratio, False),
            ratio_upper=outward(max_ratio, True),
            excited_lower=outward(min_x, False),
        )


def certify(side_path, destination, steps=500, half_width=5, nominal_only=False):
    side = readout.archive(side_path)
    centre = side if nominal_only else readout.archive(readout.DATA / "nominal.json")
    rows = []
    with ctx.workprec(176):
        energies = (
            (100, 200)
            if nominal_only
            else sorted({100, 200} | {float(k) for k in side["partials"]})
        )
        for energy in energies:
            if float(energy).is_integer():
                energy = int(energy)
            model = Scattering(centre if energy in (100, 200) else side, energy)
            for angle in (30, 45, 60):
                bounds = model.support(angle - half_width, angle + half_width, steps)
                rows.append(
                    dict(
                        energy_eV=energy,
                        angle_deg=angle,
                        half_width_deg=half_width,
                        segments=steps,
                        precision_bits=ctx.prec,
                        **bounds
                    )
                )
    with destination.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("side_columns", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--steps", type=int, default=500)
    parser.add_argument("--half-width", type=int, default=5)
    parser.add_argument(
        "--nominal-only",
        action="store_true",
        help="Use this target's 100 and 200 eV columns",
    )
    args = parser.parse_args()
    certify(
        args.side_columns, args.output, args.steps, args.half_width, args.nominal_only
    )
