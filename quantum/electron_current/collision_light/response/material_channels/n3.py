"""Spin-summed electron cross sections into the resolved 2s through 3d bound states."""

from functools import cache
from math import cos, fsum, hypot, pi, radians, sin, sqrt
from ... import readout
from . import model


@cache
def outgoing(count, kind, g):
    direct = readout.archive(model.DATA / f"born{count}.json")
    return assemble_outgoing(count, kind, g, direct)


def assemble_outgoing(count, kind, g, direct):
    data = model.material(count)
    e = str(float(direct["energy"]))
    strength = model.local_strength(model.collision(count), kind, g, float(e))
    result = {}
    for J, row in data["partials"][e].items():
        waves, _ = model.update_sector(data, e, J, kind, strength)
        result[int(J)] = [
            (a, j, waves[a, j], first) for a, j, first in direct["born"][J]
        ]
    return result


@cache
def detector(count, kind, g, angle, maximum=112):
    d = readout.archive(model.DATA / f"born{count}.json")
    return angular_readout(d, outgoing(count, kind, g), angle, maximum)


def angular_readout(d, blocks, angle, maximum=112):
    """Project a specified target and its two complete outgoing spin columns."""
    ki = d["ki"]
    cosine = cos(radians(angle))
    sine = sin(radians(angle))
    out = {}
    for key, (l, index) in d["targets"].items():
        a = int(key)
        k = d["k"][key]
        qz = ki - k * cosine
        q = hypot(k * sine, qz)
        moment = fsum(
            w * readout.spherical_bessel(l, q * r)
            for w, r in zip(d["overlaps"][key], d["edge"], strict=True)
        )
        cross = 0.0
        for m in range(l + 1):
            born = (
                -2
                * 1j**l
                * sqrt(4 * pi)
                * readout.sign(m)
                * readout.harmonic(l, m, qz / q)
                * moment
                / q**2
            )
            spins = [born, born]
            for J in range(maximum + 1):
                for b, j, pair, first in blocks[J]:
                    if b != a:
                        continue
                    term = (
                        sqrt(pi * (2 * J + 1))
                        / (1j * sqrt(ki * k))
                        * 1j ** (J - j)
                        * readout.cg(l, m, j, -m, J)
                        * readout.harmonic(j, -m, cosine)
                    )
                    for s in (0, 1):
                        spins[s] += term * (pair[s] - 1j * first)
            cross += (
                (1 if m == 0 else 2)
                * k
                / ki
                * sum(w * abs(v) ** 2 for w, v in zip(readout.SPIN_WEIGHTS, spins))
            )
        out[f"{l+index+1}{'spd'[l]}"] = cross
    return out


@cache
def totals(count, kind, g, order=224):
    """Integrate the analytic Born amplitude plus the finite collision correction."""
    d = readout.archive(model.DATA / f"born{count}.json")
    p = readout.archive(model.DATA / f"integral{count}.json")[str(order)]
    return projected_totals(d, p, outgoing(count, kind, g))


def projected_totals(d, p, blocks):
    terms = {int(a): [x] for a, x in p["born_totals"].items()}
    for J, row in blocks.items():
        weight = pi * (2 * J + 1) / d["ki"] ** 2
        for (a, j, spins, first), (b, k, r, i) in zip(
            row, p["projected"][str(J)], strict=True
        ):
            if (a, j) != (b, k):
                raise ValueError("Born projection and outgoing channels are misaligned")
            full = complex(r, i)
            for spin, w in zip(spins, readout.SPIN_WEIGHTS, strict=True):
                delta = spin - 1j * first
                terms[a].append(
                    w * weight * (abs(delta) ** 2 + 2 * (full.conjugate() * delta).real)
                )
    return {
        f"{l+i+1}{'spd'[l]}": fsum(terms[int(a)]) for a, (l, i) in d["targets"].items()
    }
