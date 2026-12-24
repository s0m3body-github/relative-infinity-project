"""Reconstruct local energy changes with gauge-invariant transfers on a finite ring."""

from collections import deque
from fractions import Fraction as F
from itertools import product


def gauge_sector(sites, modulus):
    states = []
    for plus, minus, winding in product(range(sites), range(sites), range(modulus)):
        incoming = winding
        flux = []
        for x in range(sites):
            incoming = (incoming + int(x == plus) - int(x == minus)) % modulus
            flux.append(incoming)
        assert flux[-1] == winding
        states.append((plus, minus, tuple(flux)))
    return states


def open_neighbors(state, modulus):
    plus, minus, flux = state
    sites = len(flux)
    for position, charge in ((plus, 1), (minus, -1)):
        for direction in (1, -1):
            destination = (position + direction) % sites
            edge = position if direction == 1 else destination
            updated = list(flux)
            updated[edge] = (flux[edge] - direction * charge) % modulus
            if charge == 1:
                yield destination, minus, tuple(updated)
            else:
                yield plus, destination, tuple(updated)


def walk(graph, source):
    parents = {source: None}
    distance = {source: 0}
    queue = deque([source])
    while queue:
        here = queue.popleft()
        for target in graph[here]:
            if target not in parents:
                parents[target] = here
                distance[target] = 1 + distance[here]
                queue.append(target)
    return parents, max(distance.values())


def compare_heights(contact, phase_contact=F(0)):
    """Signed transfer work and phase-resolved means at lapses 1 and 4/5."""
    lapse = F(4, 5)
    states = gauge_sector(4, 5)
    graph = {s: tuple(open_neighbors(s, 5)) for s in states}
    start = states[0]
    parents, _ = walk(graph, start)
    diameter = max(walk(graph, s)[1] for s in states)

    def diagonal(n, s):
        plus, minus, flux = s
        electric = sum(min(e, 5 - e) ** 2 for e in flux) * F(1, 2)
        return n * electric + (n - 1) * contact * int(plus != minus)

    def impulse(n, s, t):
        return diagonal(n, t) - diagonal(n, s)

    def work(s, t):
        return impulse(lapse, s, t) / lapse - impulse(1, s, t)

    recovered = {start: F(0)}
    for target, parent in parents.items():
        if parent is not None:
            recovered[target] = recovered[parent] + work(parent, target)

    def offset(s):
        return diagonal(lapse, s) / lapse - diagonal(1, s)

    error = max(abs(recovered[s] - offset(s) + offset(start)) for s in states)

    # The imaginary hopping has a fixed orientation on each undirected edge.
    # A two-site normalized state with amplitudes (1, phase)/sqrt(2)
    # has energy (h_ss+h_tt)/2 + Re(h_st * phase).
    def phase_energy(n, s, t, phase):
        real = -n * F(1, 5)
        imag = (n * F(1, 13) + (n - 1) * phase_contact) * (1 if s < t else -1)
        return (diagonal(n, s) + diagonal(n, t)) / 2 + real * phase[0] - imag * phase[1]

    def quadratures(n, s, t):
        return (
            (phase_energy(n, s, t, (1, 0)) - phase_energy(n, s, t, (-1, 0))) / 2,
            (phase_energy(n, s, t, (0, -1)) - phase_energy(n, s, t, (0, 1))) / 2,
        )

    max_row = F(0)
    max_phase = F(0)
    phase_error = F(0)
    largest_work = F(0)
    for s, neighbors in graph.items():
        row = F(0)
        for t in neighbors:
            largest_work = max(largest_work, abs(work(s, t)))
            q1, q2 = quadratures(1, s, t), quadratures(lapse, s, t)
            real, imag = (b / lapse - a for a, b in zip(q1, q2, strict=True))
            expected = (lapse - 1) / lapse * phase_contact * (1 if s < t else -1)
            phase_error = max(phase_error, abs(real), abs(imag - expected))
            max_phase = max(max_phase, abs(real), abs(imag))
            row += abs(real) + abs(imag)
        max_row = max(max_row, row)

    def closed(s):
        return s[0], s[1], tuple((e + 1) % 5 for e in s[2])

    return {
        "configurations": len(states),
        "reachable": len(parents),
        "open_graph_diameter": diameter,
        "closed_flux_signal": max(abs(work(s, closed(s))) for s in states),
        "open_transfer_signal": largest_work,
        "phase_signal": max_phase,
        "reconstruction_error": error,
        "phase_matrix_error": phase_error,
        "diagonal_range": max(recovered.values()) - min(recovered.values()),
        "gap_error_bound": diameter * largest_work + 2 * max_row,
    }
