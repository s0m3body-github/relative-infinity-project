"""Common inputs in fixed units of the initial total bare mass."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Pair:
    masses: tuple[float, float] = (.2, .8)
    rest: float = .98
    neutral: float = .14744485991091
    hop: float = .00039730314852143

    def symbol(self, t):
        s = np.sin(t/2)
        return 2*s*(1+s*s/6+3*s**4/40)

    def filter(self, t):
        return 1-self.neutral*np.sin(t/2)**6


PAIR = Pair()
