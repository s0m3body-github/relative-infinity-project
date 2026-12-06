"""Resolve a collision at each energy into the actual outgoing material channels."""

from copy import deepcopy
from functools import cache
import gzip
import json
from math import hypot
from pathlib import Path

from ... import readout
from .. import experiment
from ..angular_exchange import exchange, heldout
from ..channel_transfer import compact
from . import rules

HERE = Path(__file__).parent
DATA = HERE / "data"
SCALARS = ("uniform", "unpropagated", "ceiling", "full")
CONTACTS = ("coulomb", "orbital-coulomb")
DIPOLE_CONTACTS = ("mixed", "sequential-dipole", "elastic-mixed")


@cache
def material(count):
    with gzip.open(DATA / f"open{count}.json.gz", "rt") as stream:
        return json.load(stream)


@cache
def collision(count):
    original = readout.archive(experiment.COLUMNS / f"target{count}.json")
    extra = readout.archive(heldout.HERE / f"data/target{count}-50.json")
    return dict(original, partials={**original["partials"], **extra["partials"]})


def split(data, row):
    ground, *excited = data["visible"]
    opened = row["open"]
    if opened[0][0] != ground:
        raise ValueError("First outgoing state must be the elastic channel")
    b = [v for v in opened if v[0] in excited]
    u = [v for v in opened if v[0] not in data["visible"]]
    return b, u


def covector(data, u, hidden, kind):
    if kind == "full":
        n = hypot(*(abs(z) for z in hidden))
        return [z.conjugate() / n if n else 0 for z in hidden]
    factors = []
    for c, v in zip(u, hidden, strict=True):
        overlap = data["orbitals"][c[0]][3]
        if kind == "uniform":
            factors.append(overlap * complex(*c[4]))
        elif kind == "unpropagated":
            factors.append(overlap)
        elif kind == "ceiling":
            factors.append(abs(overlap) * v.conjugate() / abs(v) if v else abs(overlap))
        else:
            raise ValueError(f"Unknown scalar direction {kind}")
    return factors


def scalar_input(data, row, u, h, spin, kind):
    c = covector(data, u, h, kind)
    spectator = exchange.contact_factor(complex(*row["open"][0][2 + spin]), "outside")
    return c, spectator


def update(data, row, kind, strength, *, dipole=None):
    """Return all physical S amplitudes and the two scalar completion amplitudes per spin."""
    b, u = split(data, row)
    out = {}
    dark = []
    for spin in range(2):
        v = [complex(*a[2 + spin]) for a in b]
        h = [complex(*a[2 + spin]) for a in u]
        if kind in SCALARS:
            c, spectator = scalar_input(data, row, u, h, spin, kind)
            new_v, new_h, extra = rules.scalar_pair(v, h, c, spectator, strength)
        elif kind in CONTACTS:
            new_v, new_h = rules.cayley_pair(v, h, row["coupling"], strength)
            extra = ()
        elif kind in DIPOLE_CONTACTS:
            from ..orbital_mixing.contact import spin_update

            if dipole is None:
                raise ValueError("Missing sector dipole integral")
            if kind == "elastic-mixed":
                from ..orbital_mixing.contact import with_elastic

                ground = row["open"][0]
                new_v, new_h, elastic = with_elastic(
                    v,
                    h,
                    complex(*ground[2 + spin]),
                    row["coupling"],
                    dipole["dipole"],
                    dipole["ground"],
                    strength,
                )
                out.setdefault((ground[0], ground[1]), []).append(elastic)
            else:
                new_v, new_h = spin_update(
                    kind,
                    v,
                    h,
                    row["coupling"],
                    dipole["dipole"],
                    strength,
                    data["states"],
                )
            extra = ()
        elif kind == "raw":
            new_v, new_h, extra = v, h, ()
        else:
            raise ValueError(f"Unknown material law {kind}")
        for a, z in zip(b + u, new_v + new_h, strict=True):
            out.setdefault((a[0], a[1]), []).append(z)
        dark.append(extra)
    return out, dark


def update_sector(data, energy, angular, kind, strength):
    dipole = None
    if kind in DIPOLE_CONTACTS:
        from ..orbital_mixing.contact import dipoles

        dipole = dipoles(data["states"])[energy][angular]
    return update(
        data, data["partials"][energy][angular], kind, strength, dipole=dipole
    )


def local_strength(run, kind, g, energy):
    return (
        compact.orbital_angle(run, g, energy)
        if kind in (*SCALARS, "orbital-coulomb")
        else g
    )


@cache
def wave_model(count, kind, g):
    data = material(count)
    run = deepcopy(collision(count))
    for e, blocks in run["partials"].items():
        strength = local_strength(run, kind, g, float(e))
        for J, row in blocks.items():
            waves, _ = update_sector(data, e, J, kind, strength)
            if kind == "elastic-mixed":
                ground = row["columns"][0]
                for spin, z in enumerate(waves[data["visible"][0], ground[1]]):
                    ground[2 + spin] = [z.real - 1, z.imag]
            for column in row["columns"][1:]:
                index, j = column[:2]
                for spin, z in enumerate(waves[data["visible"][index], j]):
                    column[2 + spin] = [z.real, z.imag]
    return run


def modes(data, run, kind):
    """The detected and return directions used by the original exact scalar inversions."""
    detected, returned = deepcopy(run), deepcopy(run)
    for e, blocks in run["partials"].items():
        for J, _ in blocks.items():
            row = data["partials"][e][J]
            b, u = split(data, row)
            for spin in range(2):
                v = [complex(*a[2 + spin]) for a in b]
                h = [complex(*a[2 + spin]) for a in u]
                c, spec = scalar_input(data, row, u, h, spin, kind)
                norm = hypot(*(abs(z) for z in v))
                active = bool(norm and any(c))
                amplitude = spec * abs(rules.scalar_projection(c, h))
                for a, z, d, r in zip(
                    b,
                    v,
                    detected["partials"][e][J]["columns"][1:],
                    returned["partials"][e][J]["columns"][1:],
                    strict=True,
                ):
                    if (a[0], a[1]) != (data["visible"][d[0]], d[1]):
                        raise ValueError("Detector column order changed")
                    projected = z if active else 0j
                    w = amplitude * z / norm if active else 0j
                    d[2 + spin] = [projected.real, projected.imag]
                    r[2 + spin] = [w.real, w.imag]
    return detected, returned
