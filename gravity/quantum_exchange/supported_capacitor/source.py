"""Exact work balances and source counterexamples for two capacitors on one support."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path


def example(x=F(1, 3), switch_speed=F(3, 7), microwave_moves=True):
    """Evaluate Hamilton's equations and the energy derivatives at a rational state.

    Quantities are in consistent example units. The moving plate area coefficient
    is one in both circuits, and the RF mode has a unit shunt capacitance.
    """
    gap = 2 - x
    ag = gap
    ar = gap / (1 + gap) if microwave_moves else F(1)
    dag = -F(1)
    dar = -1 / (1 + gap) ** 2 if microwave_moves else F(0)
    mm, ms = F(3), F(5)
    mu = mm * ms / (mm + ms)
    k, lg, lr = 3, 2, 5
    p, qg, qr = F(2, 3), F(3, 2), -F(4, 3)
    phig, phir = -F(5, 4), F(7, 6)
    xdot, ig, ir = p / mu, phig / lg, phir / lr
    fg, fr = -dag * qg**2 / 2, -dar * qr**2 / 2
    vg, vr = ag * qg, ar * qr
    s, total_charge, cb = F(3, 4), F(3), 4
    vb = (total_charge - s * qg) / cb
    voltage = s * vb

    pdot = -k * x + fg + fr
    phig_dot, phir_dot = voltage - vg, -vr
    switch_momentum_dot = -s + vb * qg  # unit inertia and spring
    kinetic_spring = p * pdot / mu + k * x * xdot
    gate_cap = dag * xdot * qg**2 / 2 + ag * qg * ig
    gate_ind = phig * phig_dot / lg
    rf_cap = dar * xdot * qr**2 / 2 + ar * qr * ir
    rf_ind = phir * phir_dot / lr
    switch = switch_speed * (switch_momentum_dot + s)
    supply = -vb * (switch_speed * qg + s * ig)
    device = sum([kinetic_spring, gate_cap, gate_ind, rf_cap, rf_ind])
    # Give the two masses an arbitrary common velocity.
    vcm = F(1, 4)
    vm, vs = vcm + ms * xdot / (mm + ms), vcm - mm * xdot / (mm + ms)
    assert mm * vm + ms * vs == (mm + ms) * vcm
    assert pdot * vm - pdot * vs == p * pdot / mu
    assert device == voltage * ig and switch + supply == -device
    assert kinetic_spring == (fg + fr) * xdot
    assert rf_cap + rf_ind == -fr * xdot
    assert gate_cap == vg * ig - fg * xdot

    cuts = {}
    for beta in (F(0), F(1, 3), F(1)):
        inside = gate_ind + beta * gate_cap
        incoming = voltage * ig - (1 - beta) * vg * ig - beta * fg * xdot
        assert inside == incoming
        assert (
            1 - beta
        ) * gate_cap + rf_cap + rf_ind + kinetic_spring + switch + supply == -inside
        cuts[str(beta)] = inside
    return {
        "device_rate": device,
        "gate_port_power": voltage * ig,
        "switch_rate": switch,
        "reservoir_rate": supply,
        "relative_velocity": xdot,
        "microwave_energy_rate": rf_cap + rf_ind,
        "cut_rates": cuts,
        "whole_rate": device + switch + supply,
    }


def finite_event(h=F(1, 3)):
    """Construct one step of a discrete-gradient update from two coordinate tuples.

    A coordinate increment fixes the mean momentum. Its force fixes the
    difference, so both endpoint momenta can be reconstructed without rounding.
    """
    x, qg, qr, s = F(1, 3), F(3, 2), -F(4, 3), F(3, 4)
    X, Qg, Qr, S = x + h / 5, qg - h / 4, qr + h / 6, s + h / 7
    mu, lg, lr, inertia, spring, cb, total = F(15, 8), 2, 5, 1, 3, 4, 3

    def mean(a, b):
        return (a + b) / 2

    def plates(position):
        gap = 2 - position
        return gap, gap / (1 + gap)

    def capacitor(a, A, q, Q):
        voltage = mean(a, A) * mean(q, Q)
        force = -(A - a) / (X - x) * mean(q * q, Q * Q) / 2
        change = (A * Q**2 - a * q**2) / 2
        assert change == voltage * (Q - q) - force * (X - x)
        return voltage, force

    ag, ar = plates(x)
    Ag, Ar = plates(X)
    vg, fg = capacitor(ag, Ag, qg, Qg)
    vr, fr = capacitor(ar, Ar, qr, Qr)
    z, Z = total - s * qg, total - S * Qg
    vb = mean(z, Z) / cb
    u = mean(s, S) * vb

    def endpoints(delta, mass, force):
        average = mass * delta / h
        return average - h * force / 2, average + h * force / 2

    p, P = endpoints(X - x, mu, fg + fr - spring * mean(x, X))
    g, G = endpoints(Qg - qg, lg, u - vg)
    r, R = endpoints(Qr - qr, lr, -vr)
    t, T = endpoints(S - s, inertia, vb * mean(qg, Qg) - mean(s, S))

    def device_energy(x, p, qg, g, qr, r):
        ag, ar = plates(x)
        return (
            p * p / (2 * mu)
            + spring * x * x / 2
            + ag * qg * qg / 2
            + g * g / (2 * lg)
            + ar * qr * qr / 2
            + r * r / (2 * lr)
        )

    device = device_energy(X, P, Qg, G, Qr, R) - device_energy(x, p, qg, g, qr, r)
    switch = (T * T - t * t) / (2 * inertia) + (S * S - s * s) / 2
    reservoir = (Z * Z - z * z) / (2 * cb)
    assert device == u * (Qg - qg) and switch == vb * mean(qg, Qg) * (S - s)
    assert device + switch + reservoir == 0
    return {
        "duration": h,
        "delivered_gate_work": device,
        "switch_work": switch,
        "reservoir_change": reservoir,
        "closed_energy_change": device + switch + reservoir,
    }


def counterexamples():
    # A unit change of total internal energy between two closed preparations.
    weights = [F(1), F(2)]
    # Fixed sources at -ell, 0, +ell. Phi(z) = constant + slope*z + curvature*z^2/2.
    ell, ec, curvature, eta = F(2, 3), F(3, 4), F(5, 7), F(2)
    charges = [eta * ec / 2, -eta * ec, eta * ec / 2]
    z = [-ell, F(0), ell]
    monopole = sum(charges)
    dipole = sum(a * b for a, b in zip(charges, z))
    tidal_work = sum(
        a * (7 - 3 * b + curvature * b * b / 2) for a, b in zip(charges, z)
    )
    assert monopole == dipole == 0 and tidal_work == eta * ec * curvature * ell**2 / 2
    # The two remaining RF equations at x=0 and 1 have nonzero determinant.
    qr, phir, lr = -F(4, 3), F(7, 6), 5
    ar0, ar1 = F(2, 3), F(1, 2)
    det = (phir / lr) * qr * (ar0 - ar1)
    assert det != 0
    return {
        "monopole_increments_per_unit_energy": weights,
        "rf_determinant": det,
        "extra_monopole": monopole,
        "extra_dipole": dipole,
        "tidal_work_times_c_squared": tidal_work,
    }


def main(out):
    result = {
        "finite_event": finite_event(),
        "moving_switch": example(),
        "stationary_switch": example(switch_speed=F(0)),
        "fixed_rf_capacitance": example(microwave_moves=False),
        "alternatives": counterexamples(),
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, default=str, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, default=Path("build/supported-capacitor/source.json")
    )
    main(parser.parse_args().out)
