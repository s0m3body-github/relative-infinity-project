"""Lossless rotation with an empty bank, then a differential kinetic observation."""
import numpy as np


def split(x,fraction):
    if not 0<=fraction<=1:
        raise ValueError("unphysical division")
    return np.sqrt(fraction)*x,np.sqrt(1-fraction)*x


def record(a,b,separate):
    """Equal initial kinetic energies are integer multiples of the resolution."""
    if separate:
        return np.rint(a.work)-np.rint(b.work)
    return np.rint(a.work-b.work)


def classify(change):
    return np.where(change==0,-1,(change<0).astype(int))
