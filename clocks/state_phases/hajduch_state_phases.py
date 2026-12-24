"""State-phase consistency, finite cavity/atom propagation, and measured spectral cycles."""

import argparse
import csv
from collections import defaultdict, deque
from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from quantum.electron_current.field_analysis import decimal, dot, outward, solve, write
from quantum.electron_current.hajduch_electron_current import ONE, add, conj, mul, norm, phase, scale

CLOCKS = Path(__file__).resolve().parents[1]
ZERO = (F(0), F(0))


def step(field_and_atom, cosine, sine, atom):
    """Folded delay line with a local reversible exchange at the readout port."""
    returning, excitation = field_and_atom[-2:]
    forward = add(scale(returning, cosine), scale(excitation, -sine))
    excited = mul(atom, add(scale(returning, sine), scale(excitation, cosine)))
    return [forward, *field_and_atom[:-2], excited]


def check_cavity():
    c, s = phase(F(1, 4))
    h = phase(F(3, 8))
    for length in (2, 4, 7):
        for initial_site in range(length + 1):
            initial = [ONE if j == initial_site else ZERO for j in range(length + 1)]
            history = [initial]
            for _ in range(length + 1):
                history.append(step(history[-1], c, s, h))
                assert sum(map(norm, history[-1])) == 1
            # The round trip eliminates the links and gives this polynomial in U.
            for j in range(length + 1):
                residual = add(history[-1][j], mul(h, initial[j]))
                rhs = scale(add(mul(h, history[length][j]), history[1][j]), c)
                assert residual == rhs


def closure_determinant():
    # One valid baseline phase for each of two equal adjacent gaps.
    a, q = F(1, 3), F(1, 2)
    combined = 2 * a / (1 - a * a)
    assert mul(phase(a), phase(a)) == phase(combined)
    adjacent = phase(q * a)
    direct = phase(q * combined)
    product = mul(adjacent, adjacent)
    det = -norm(add(product, scale(direct, -1))) / 27
    assert det == (2 * mul(product, conj(direct))[0] - 2) / 27 < 0
    return det


def check_molecular_readout():
    """Compare a two-site dipole correlation with its spectral expansion exactly."""
    # Dimensionless rational matrices exercise the identity; these are not iodine line data.
    c, s = phase(F(2, 7))
    evecs = [(c, s), (-s, c)]
    lower = phase(F(1, 5))  # a normalized, real lower-state eigenvector
    prepared = (lower[0], 2 * lower[1])  # local dipole diag(1,2) on the separation grid
    weights = [dot(v, prepared) ** 2 for v in evecs]
    upper_phase = [phase(F(1, 6)), phase(F(3, 7))]
    lower_phase = phase(F(1, 9))
    for shift in (ONE, phase(F(-2, 11))):
        upper = [mul(shift, h) for h in upper_phase]
        lower_link = mul(shift, lower_phase)
        step_matrix = [
            [add(*(scale(upper[k], evecs[k][i] * evecs[k][j]) for k in range(2))) for j in range(2)]
            for i in range(2)
        ]
        state = [(component, F(0)) for component in prepared]
        gaps = [mul(h, conj(lower_phase)) for h in upper_phase]
        powers = [ONE, ONE]
        reference = ONE
        for _ in range(9):
            direct = mul(conj(reference), add(*(scale(v, w) for v, w in zip(state, prepared))))
            spectral = add(*(scale(v, w) for v, w in zip(powers, weights)))
            assert direct == spectral
            state = [add(*(mul(v, w) for v, w in zip(row, state))) for row in step_matrix]
            reference = mul(reference, lower_link)
            powers = [mul(v, w) for v, w in zip(powers, gaps)]


@dataclass(frozen=True)
class Line:
    tag: str
    lower: tuple
    upper: tuple
    freq: F
    uncertainty: F


def read_lines(name):
    lines = []
    for line in (CLOCKS / "state_phases" / name).read_text().splitlines():
        fields = line.split()
        if fields and fields[0][0].isdigit():
            lines.append(
                Line(
                    fields[14], tuple(fields[8:14]), tuple(fields[2:8]), F(fields[0]), F(fields[1])
                )
            )
    return lines


def path_in_tree(tree, start, end):
    """Return oriented tree-edge indices along the unique path, or None if disconnected."""
    parent = {start: None}
    todo = deque([start])
    while todo:
        here = todo.popleft()
        if here == end:
            route = {}
            while parent[here] is not None:
                here, edge, sign = parent[here]
                route[edge] = sign
            return route
        for there, edge, sign in tree[here]:
            if there not in parent:
                parent[there] = (here, edge, sign)
                todo.append(there)
    return None


def cycle_fit(lines, dataset):
    tree = defaultdict(list)
    cycles = []
    for i, line in enumerate(lines):
        route = path_in_tree(tree, line.lower, line.upper)
        if route is None:
            tree[line.lower].append((line.upper, i, 1))
            tree[line.upper].append((line.lower, i, -1))
        else:
            route[i] = -1
            cycles.append(route)
    residuals = [sum(sign * lines[i].freq for i, sign in cycle.items()) for cycle in cycles]
    covariance = [
        [
            sum(si * other.get(i, 0) * lines[i].uncertainty ** 2 for i, si in cycle.items())
            for other in cycles
        ]
        for cycle in cycles
    ]
    solved = solve(covariance, [[v] for v in residuals]) if cycles else []
    chi = dot(residuals, [r[0] for r in solved])
    table = []
    for n, (cycle, y) in enumerate(zip(cycles, residuals)):
        # A closed path must have zero net incidence at EVERY state.
        counts = defaultdict(int)
        for i, sign in cycle.items():
            counts[lines[i].upper] += sign
            counts[lines[i].lower] -= sign
        assert not any(counts.values())
        lo, hi = root_bounds(covariance[n][n], 10**10)
        labels = " ".join(
            ("+" if sign > 0 else "-") + lines[i].tag for i, sign in sorted(cycle.items())
        )
        table.append([dataset, n + 1, len(cycle), decimal(y, 3), *outward(lo, hi, 5), labels])
    vertices = len({state for row in lines for state in (row.upper, row.lower)})
    components = vertices - len(lines) + len(cycles)
    return [dataset, len(lines), vertices, components, len(cycles), decimal(chi, 8)], table


def selective_hyperfine():
    with (CLOCKS / "process_rates/tobar_boost.csv").open() as stream:
        obs = next(r for r in csv.DictReader(stream) if r["component"] == "combined_published")
    with (CLOCKS / "phase_updates/inputs.csv").open() as stream:
        params = {r["quantity"]: F(r["value"]) for r in csv.DictReader(stream)}
    u0 = params["u0"]
    p = F(obs["p_kt_in_1e_minus8"]) / 10**8
    sigma = F(obs["standard_error_in_1e_minus8"]) / 10**8
    rows = []
    for convention, gain in [
        ("paper_eq8", F(1)),
        ("12_GHz", params["sapphire"] / params["normalization"]),
    ]:
        unit = gain / (2 * (1 - u0))
        low, high = [(p + k * sigma) / unit for k in (F("-1.96"), F("1.96"))]
        assert low < 0 < high < 1
        rows.append(
            [
                convention,
                decimal(unit, 10),
                decimal(p, 12),
                decimal(sigma, 12),
                *outward(low, high, 12),
            ]
        )
    return rows


def iodine_band_constraint():
    # Extra upper-manifold frequency offset per unit u, normalized by the optical gap.
    with (CLOCKS / "phase_updates/inputs.csv").open() as stream:
        inputs = {r["quantity"]: F(r["value"]) for r in csv.DictReader(stream)}
    magnitude = abs(inputs["brax_estimate"]) + F("1.96") * inputs["brax_error"]
    iodine = inputs["iodine_harmonic"] * inputs["optical_cavity"]
    return [decimal(magnitude, 8), decimal(magnitude * iodine / 10**9, 5)]


def run(output):
    det = closure_determinant()
    check_cavity()
    check_molecular_readout()
    print("Equal-superposition determinant under independent gap gates:", det)
    nice = read_lines("sd1.txt")
    other = read_lines("sd2.txt")
    assert len(nice) == 156 and len(other) == 28 and len({r.tag for r in nice + other}) == 184
    summaries, all_cycles = [], []
    for name, lines in (("NICE", nice), ("all", nice + other)):
        summary, rows = cycle_fit(lines, name)
        summaries.append(summary)
        all_cycles.extend(rows)
        print(*summary)
    controls = selective_hyperfine()
    print(*controls, sep="\n")
    optical = iodine_band_constraint()
    print("Iodine band-only offset, fractional and GHz per unit u:", *optical)
    if output:
        output.mkdir(exist_ok=True, parents=True)
        write(
            output, "iodine_band", "fractional_slope_envelope nominal_absolute_GHz_per_u", [optical]
        )
        write(
            output,
            "water_network",
            "subset measured_lines levels components dof chi_squared",
            summaries,
        )
        write(
            output,
            "water_cycles",
            "subset cycle length tree_minus_direct_kHz u_low_kHz u_high_kHz signed_lines",
            all_cycles,
        )
        write(
            output,
            "hydrogen_selective",
            "readout P_for_lambda_1 P_observed P_uncertainty lambda_low lambda_high",
            controls,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    run(parser.parse_args().output)
