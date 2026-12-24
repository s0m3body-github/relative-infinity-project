"""Independent vacuum-bin, closed-oscillator and refinement checks."""

from dataclasses import replace
from math import cos, exp, pi, sin, sqrt
from pathlib import Path
import argparse

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

from ..apparatus import CAL
from .model import Pulse, conditional_cutoff_error, effects, line_modes, literal
from .study import BRANCHES, instant, save


def bin_counts(pulse, steps):
    """Rotate each fresh vacuum bin explicitly after displacing the incident carrier."""
    a = pulse.apparatus
    dt = a.pulse_us / steps
    times = (np.arange(steps) + 0.5) * dt
    weights = np.array([pulse.mode(t) for t in times])
    weights /= np.linalg.norm(weights)
    k0 = np.diag([1, cos(sqrt(a.line_rate * dt))])
    k1 = np.array([[0, -sin(sqrt(a.line_rate * dt))], [0, 0]])
    up = a.bath_excited * a.relaxation_rate
    down = a.relaxation_rate - up - a.line_rate
    damp = (up + down) / 2 + a.dephasing_rate
    cache = {}

    def half_step(x, drive):
        if drive not in cache:
            g = np.array(
                [
                    [-up, -drive, -drive, down],
                    [drive, -damp, 0, -drive],
                    [drive, 0, -damp, -drive],
                    [up, drive, drive, -down],
                ]
            )
            cache[drive] = expm(g * dt / 2)
        return (x.reshape(-1, 4) @ cache[drive].T).reshape(-1, 2, 2)

    x = np.zeros((4, 2, 2))
    x[0] = np.diag([1 - a.initial_excited, a.initial_excited])
    for t, w in zip(times, weights, strict=True):
        drive = a.omega(t, pi * pulse.angle_pi) / 2
        x = half_step(x, drive)
        emitted = k1 @ x[0] @ k1.T
        mixed = k1 @ x[1].T @ k0.T
        nxt = k0 @ x @ k0.T + k1 @ x @ k1.T
        nxt[1] += w * k1 @ x[0] @ k0.T
        nxt[2] += w * (mixed + mixed.T) + w**2 * emitted
        nxt[3] += emitted
        x = half_step(nxt, drive)
    result = {}
    for rule, e in effects().items():
        p = e @ x[0].diagonal()
        interference, mode, total = (e @ q.diagonal() / p for q in x[1:])
        result[rule] = (total - mode, 2 * pulse.beta * interference + total)
    return result


def exact_oscillator(pulse):
    """Excitation-doublet rotation and an undisplaced Poisson input, square lossless pulse."""
    a = pulse.apparatus
    mu = pulse.beta**2
    weight = exp(-mu)
    energy, p = np.zeros(2), np.zeros(2)
    for n in range(100):
        for initial, prob in ((0, 1 - a.initial_excited), (1, a.initial_excited)):
            flip = sin(sqrt(a.line_rate * a.pulse_us * (n + initial))) ** 2
            for final in (0, 1):
                joint = prob * weight * (flip if final != initial else 1 - flip)
                p[final] += joint
                energy[final] += joint * (n + initial - final - mu)
        weight *= mu / (n + 1)
    assert abs(p.sum() - 1) < 1e-13
    return {name: (e @ energy) / (e @ p) for name, e in effects().items()}


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    square = replace(
        CAL,
        edge_us=0,
        relaxation_rate=CAL.line_rate,
        bath_excited=0,
        dephasing_rate=0,
        initial_excited=1,
    )
    pulse = Pulse(0, square)
    gamma_t = square.line_rate * square.pulse_us
    exact_total = -np.expm1(-gamma_t)
    exact_mode = 4 * np.expm1(-gamma_t / 2) ** 2 / gamma_t
    vacuum = line_modes(pulse)["nominal"]
    np.testing.assert_allclose(
        [vacuum["total_excess"][0], vacuum["mode_excess"][0]],
        [exact_total, exact_mode],
        rtol=0,
        atol=3e-12,
    )
    assert abs(literal(pulse)["nominal"][0] - sin(sqrt(gamma_t)) ** 2) < 3e-12
    pulse = Pulse(0.4, replace(square, initial_excited=0.19))
    standard = exact_oscillator(pulse)
    for rule, counts in literal(pulse).items():
        np.testing.assert_allclose(counts, standard[rule], atol=2e-10, rtol=0)

    assert min(np.min(e) for e in effects().values()) > 1 / 4000
    assert conditional_cutoff_error(10) < 11 / 10000
    rows = []
    cutoffs = []
    budgets = []
    for angle in (0.4, 1.0, 2.6, 5.71614):
        pulse = Pulse(angle)
        norm = quad(
            lambda t: pulse.mode(t) ** 2,
            0,
            CAL.pulse_us,
            points=[2 * CAL.edge_us, CAL.pulse_us - 2 * CAL.edge_us],
        )[0]
        assert abs(norm - 1) < 1e-12
        ordinary = literal(pulse)
        refined = literal(pulse, cutoff=12, tolerance=1e-11)
        coarse = literal(pulse, cutoff=6)
        for rule, vals in ordinary.items():
            for i, branch in enumerate(BRANCHES):
                cutoffs.append(
                    dict(
                        angle_pi=angle,
                        rule=rule,
                        branch=branch,
                        six_minus_ten=coarse[rule][i] - vals[i],
                        ten_minus_twelve=vals[i] - refined[rule][i],
                    )
                )
                assert abs(vals[i] - refined[rule][i]) < 2e-7
        target = line_modes(pulse)
        # Integrate the time-resolved insertion independently of the count-moment ODE.
        nodes, weights = np.polynomial.legendre.leggauss(40)
        edges = (0, 2 * CAL.edge_us, CAL.pulse_us - 2 * CAL.edge_us, CAL.pulse_us)
        grid = [
            (lo + (hi - lo) * (x + 1) / 2, w * (hi - lo) / 2)
            for lo, hi in zip(edges, edges[1:])
            for x, w in zip(nodes, weights)
        ]
        parts = instant(pulse, [t for t, w in grid])
        for rule, m in target.items():
            summed = sum(1000 * w * np.asarray(parts[t, rule]) for t, w in grid)
            for i, branch in enumerate(BRANCHES):
                cross = summed[0, i] - m["interference"][i]
                remaining = (
                    summed[1, i] - m["mode_fluctuations"][i] - m["orthogonal"][i]
                )
                assert abs(cross) < 2e-7 and abs(remaining) < 2e-8
                budgets.append(
                    dict(
                        angle_pi=angle,
                        rule=rule,
                        branch=branch,
                        integrated_interference_difference=cross,
                        fluctuation_difference_minus_outside=remaining,
                    )
                )
        for steps in (128, 256, 512, 1024):
            result = bin_counts(pulse, steps)
            for rule, (outside, total) in result.items():
                for i, branch in enumerate(BRANCHES):
                    diff = outside[i] - target[rule]["orthogonal"][i]
                    diff_total = total[i] - target[rule]["total_excess"][i]
                    rows.append(
                        dict(
                            angle_pi=angle,
                            steps=steps,
                            rule=rule,
                            branch=branch,
                            outside=outside[i],
                            outside_minus_ode=diff,
                            excess=total[i],
                            excess_minus_ode=diff_total,
                        )
                    )
                    assert outside[i] >= -1e-12
                    if steps == 1024:
                        assert abs(diff) < 1e-5 and abs(diff_total) < 0.001
    save(out, "bin_refinement.csv", rows)
    save(out, "cutoff_refinement.csv", cutoffs)
    save(out, "flux_integrals.csv", budgets)
    print(
        "Analytic vacuum emission, closed oscillator, normalization, bin and cutoff checks passed."
    )
    print("Uniform cutoff bound in photons", float(conditional_cutoff_error(10)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/drive-pulse-mode"))
    main(parser.parse_args().out)
