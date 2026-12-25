"""One physical register, three different operations.

obj advances all bodies. project and obs inspect a receiver already in that
history. infer is an external consistency check, with no route back into obj.
"""
from dataclasses import dataclass
from math import cos, isfinite, pi, sin

import numpy as np

from . import observer_register as law


@dataclass(frozen=True, slots=True)
class Body:
    x: float
    p: float
    mass: float
    modes: tuple[complex, ...]

    def __post_init__(self):
        # Detach solver buffers, including values supplied as NumPy scalars.
        for key in ("x", "p", "mass"):
            object.__setattr__(self, key, float(getattr(self, key)))
        object.__setattr__(self, "modes", tuple(map(complex, self.modes)))
        if len(self.modes) != 4 or self.mass <= 0 or not all(
            isfinite(v) for v in (self.x, self.p, self.mass, *map(abs, self.modes))
        ):
            raise ValueError("need finite coordinates, positive mass and four modes")


@dataclass(frozen=True, slots=True)
class World:
    bodies: tuple[Body, ...]
    links: tuple[tuple[int, int, int], ...]

    def __post_init__(self):
        object.__setattr__(self, "bodies", tuple(self.bodies))
        object.__setattr__(self, "links", tuple(tuple(edge) for edge in self.links))
        if not self.bodies or any(type(b) is not Body for b in self.bodies):
            raise ValueError("need physical bodies")
        for kind, i, j in self.links:
            if (not all(isinstance(v, (int, np.integer)) for v in (kind, i, j))
                    or not 0 <= kind <= 4 or i == j
                    or not 0 <= min(i, j) <= max(i, j) < len(self.bodies)):
                raise ValueError("invalid physical link")

    @classmethod
    def from_arrays(cls, x, p, mass, modes, links):
        bodies = tuple(Body(*row) for row in zip(x, p, mass, modes, strict=True))
        return cls(bodies, tuple(map(tuple, links)))


@law.njit
def _advance(x, p, mass, modes, links, steps, dt):
    for _ in range(steps):
        law.advance(x, p, mass, modes, links, dt)


def obj(before: World, steps: int, dt: float) -> World:
    """Advance a closed assembly by a specified integration interval."""
    if type(steps) is not int or steps < 0 or not isfinite(dt) or dt <= 0:
        raise ValueError("need a nonnegative step count and a positive finite step")
    x = np.array([b.x for b in before.bodies])
    p = np.array([b.p for b in before.bodies])
    mass = np.array([b.mass for b in before.bodies])
    modes = np.array([b.modes for b in before.bodies])
    links = np.asarray(before.links, dtype=np.int64).reshape(-1, 3)
    _advance(x, p, mass, modes, links, steps, float(dt))
    return World.from_arrays(x, p, mass, modes, links)


@dataclass(frozen=True, slots=True)
class ReaderMemory:
    first_pair: tuple[complex, complex]
    second_pair: tuple[complex, complex]


def project(after: World, reader_index: int) -> ReaderMemory:
    """Select just the local memory of a declared receiver."""
    if not 0 <= reader_index < len(after.bodies):
        raise IndexError(reader_index)
    a, b, c, d = after.bodies[reader_index].modes
    return ReaderMemory((a, b), (c, d))


@dataclass(frozen=True, slots=True)
class Record:
    first: float
    second: float | None


def obs(memory: ReaderMemory, *, second: bool = True) -> Record:
    """Read the selected populations. Masking a channel is an offline operation."""
    if type(memory) is not ReaderMemory:
        raise TypeError("expected the projected reader memory")

    def imbalance(pair):
        a, b = pair
        return abs(b)**2 - abs(a)**2

    return Record(imbalance(memory.first_pair),
                  imbalance(memory.second_pair) if second else None)


def infer(record: Record, *, error: float = .01) -> tuple[int, ...]:
    """All compatible counts for ideal unit-action inputs in the nominal 0–8 range.

    An empty set indicates incompatible readings. The calibration is inapplicable
    to arbitrary action errors, unbounded counts or a different reader.
    """
    if type(record) is not Record:
        raise TypeError("expected population readings")
    if not isfinite(error) or error < 0:
        raise ValueError("invalid component error")
    candidates = []
    for n in range(9):
        angle = 2*pi*n/9
        if abs(record.first - sin(pi*cos(angle)/3)) <= error and (
            record.second is None or abs(record.second - sin(pi*sin(angle)/3)) <= error
        ):
            candidates.append(n)
    return tuple(candidates)
