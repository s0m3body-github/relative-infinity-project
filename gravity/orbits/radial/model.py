"""Fixed loads. No information about scores, observations or numerical inversion."""
from dataclasses import dataclass
from math import isfinite, prod

import numpy as np

BLOCKS = {"one": (1,), "two": (1, 1), "four": (1,)*4, "sixteen": (1,)*16,
          "unequal": (3, 1), "near": (31, 1), "closer": (1023, 1)}
CLOCKS = (*BLOCKS, "limit", "checks")
RULERS = ("inverse", "harmonic")


def transfer(x):
    return (2-x)/(2+x)


@dataclass(frozen=True)
class Model:
    clock: str
    ruler: str

    def __post_init__(self):
        if self.clock not in CLOCKS or self.ruler not in RULERS:
            raise ValueError((self.clock, self.ruler))

    @property
    def weights(self):
        parts = BLOCKS.get(self.clock, ())
        return tuple(v/sum(parts) for v in parts)

    @property
    def edge_lapse(self):
        """One-sided limit only. No exterior evaluation at or past the edge."""
        if self.clock == "limit":
            return float(np.exp(-2))
        if self.clock == "checks":
            return 0.
        return prod(transfer(2*w) for w in self.weights)

    def field(self, u):
        """Lapse, ruler, negative log lapse slope and log ruler slope."""
        if np.ndim(u):
            u = np.asarray(u)
            valid = np.all((0 <= u) & (u < 2))
        else:
            valid = isfinite(u) and 0 <= u < 2
        if not valid:
            raise ValueError("outside common exterior")
        if self.clock == "limit":
            f, a = np.exp(-u), 1.
        elif self.clock == "checks":
            f, a = (1-u/2)**2, 1/(1-u/2)
        else:
            f, a = 1., 0.
            for w in self.weights:
                f = f*transfer(w*u)
                a = a+w/(1-(w*u/2)**2)
        if self.ruler == "inverse":
            return f, 1/f, a, a
        return f, (1+u/2)**2, a, 1/(1+u/2)
