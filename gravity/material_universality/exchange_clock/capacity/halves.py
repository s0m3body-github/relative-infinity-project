"""Pair the two outer shear roundings without an external record of earlier kicks."""
import numpy as np
from . import carry as c


def split(z):
    first = np.rint(z)
    return first, np.rint(2*z)-first


def setup(u, v, cfg):
    def units(grid, right):
        gain = 1/np.sqrt(np.diff(grid, axis=1))
        one = np.ones_like(gain)
        scaled = gain if right else gain/8
        return np.stack([one]*6+[scaled]*3, axis=-1)[..., None, None, None]
    return dict(cfg, units=(units(v, True), units(u, False)))


def gate(args, i, j, cfg):
    u, v = cfg["units"]
    ratio = u[:, j, 1:]/v[:, i, 1:]
    backwards = args[2].flat[0] < 0
    switches = np.array([False, False, True, False, False, False, False, False])
    mask = np.broadcast_to(switches, (len(i), len(switches))).copy()
    mask[:, 4] = mask[:, 7] = (i+j)%2
    mask = mask[None, :, :, None, None, None]
    ordering = iter((False, None, True))

    def rounding(q, coefficient, group):
        outer = next(ordering)
        z = c.visible(q, group)*coefficient
        if outer is None:
            return np.rint(z)
        a, b = split(z)
        out = np.where(mask ^ backwards ^ outer, b, a)
        out[:, :, 0] = a[:, :, 0]
        return out
    return c.shear(*args, ratio=ratio, rounding=rounding)


CONFIG = dict(c.BASE, name="halves", setup=setup, gate=gate, reps=20,
              rules=(("reference", 0), ("rounded", 0), ("left", 0),
                     ("paired", 0), ("opposite", 0), ("right-paired", 0),
                     ("staggered", 0), ("scaled-pair", 0),
                     ("right-scaled", 0), ("scaled-stagger", 0)))


if __name__ == "__main__":
    from . import test_halves
    c.main(CONFIG, test_halves)
