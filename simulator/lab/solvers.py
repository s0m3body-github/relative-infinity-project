"""Interchangeable, deterministic averages over direction cosine in [-1, 1]."""
from math import fsum, sqrt

from .contracts import Integrand


def simpson(f: Integrand, panels: int) -> float:
    if panels < 1:
        raise ValueError("Need a positive panel count")
    return fsum(f(-1 + 2*i/panels) + 4*f(-1 + (2*i+1)/panels) + f(-1 + (2*i+2)/panels)
                for i in range(panels)) / (6*panels)


def gauss(f: Integrand, panels: int) -> float:
    if panels < 1:
        raise ValueError("Need a positive panel count")
    x = sqrt(3/5)
    return fsum(5*f(-1 + (2*i+1-x)/panels) + 8*f(-1 + (2*i+1)/panels)
                + 5*f(-1 + (2*i+1+x)/panels) for i in range(panels)) / (18*panels)
