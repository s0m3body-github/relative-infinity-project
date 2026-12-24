"""Detector contrast for antiparallel and parallel fully polarized incident spins."""


def asymmetry(singlet, triplet):
    if min(singlet, triplet) < 0 or singlet + triplet <= 0:
        raise ValueError("The two cross sections must be nonnegative and carry flux")
    return (singlet - triplet) / (singlet + 3 * triplet)
