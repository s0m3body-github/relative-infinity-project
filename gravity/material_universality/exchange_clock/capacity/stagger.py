"""Spend counter bits to stagger quantization, or reuse externally marked sites."""
import numpy as np
from . import carry as c


def mark(k, n):
    return ((k % n)+.5)/n


def disperse(z, threshold):
    return np.copysign(np.floor(abs(z)+threshold), z)


def setup(u, v, cfg):
    # First two controls after the reference use all available bits.
    # In positions 3 and 4 a phase counter replaces 2 and 4 amplitude bits.
    # Position 5 uses the same counter supplied by the geometry for free.
    share = np.array([1., 1., .25, 1/16, 1., 1., 1., 1.])[None, None, :, None, None, None]
    shape = (u.shape[1]-1, v.shape[1]-1, 2)
    seeds = cfg.get("seeds", [[777, j] for j in range(len(u))])
    marks = np.stack([np.random.default_rng([913]+seed).integers(
        0, 256, size=shape, dtype=np.uint8) for seed in seeds])
    return dict(cfg, units=(share, share), range=share, marks=marks)


def gate(args, i, j, cfg):
    # A pulse on an R ray sees counters i mod k, an L pulse sees j mod k.
    # Counter state starts at zero on the edge. The reverse visits the same
    # crossings in reverse order, decrementing the counter before reading it.
    raw = cfg["marks"][:, i, j]
    def thresholds(k, slot):
        site = (raw[:, :, slot].astype(float)+.5)/256
        shared = (raw[:, :, 0].astype(float)+.5)/256
        return np.stack(np.broadcast_arrays(0.*site, mark(k, 4), mark(k*5, 16),
                                            mark(k*5, 16), shared, site, site),
                        axis=-1)[..., None, None, None]
    r = thresholds(i, 0)
    l = thresholds(j, 1)
    # All outer kicks are on L. Only the left-first control uses nearest.
    choices = iter((l, r, l))
    def update(q, coefficient, group):
        z = c.visible(q, group)*coefficient
        out = disperse(z, next(choices))
        out[:, :, 0] = np.rint(z[:, :, 0])
        return out
    return c.shear(*args, rounding=update)


CONFIG = dict(c.BASE, name="stagger", gate=gate, setup=setup, reps=16,
              rules=(("reference", 0), ("rounded", 0), ("left", 0), ("clock2", 0),
                     ("clock4", 0), ("given4", 0), ("one-mark", 0),
                     ("two-marks", 0), ("two-marks", 2)))


if __name__ == "__main__":
    from . import test_stagger
    c.main(CONFIG, test_stagger)
