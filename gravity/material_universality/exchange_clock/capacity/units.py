"""Choose message units from each ray spacing before either pulse arrives."""
import numpy as np
from . import carry as c


def setup(u, v, cfg):
    def units(grid, right):
        gain = 1/np.sqrt(np.diff(grid, axis=1))
        one = np.ones_like(gain)
        symmetric = gain/8
        scaled = gain if right else symmetric
        binary = np.exp2(np.floor(np.log2(scaled)))
        # Control, left-first, symmetric, scaled, binary, carry,
        # right-first, dyadic multipliers at 12 and 20 fractional bits.
        return np.stack((one, one, symmetric, scaled, binary, scaled, scaled, scaled, scaled),
                        axis=-1)[..., None, None, None]
    return dict(cfg, units=(units(v, True), units(u, False)))


def gate(args, i, j, cfg):
    ur, ul = cfg["units"]
    ratio = ur[:, j, 1:]/ul[:, i, 1:]
    p, q, t, s, group, order, bound = args
    def coefficient(z):
        shape = ratio.shape[:3]+z.shape[3:]
        out = np.broadcast_to(z, shape).copy()
        for ix, bits in ((-2, 12), (-1, 20)):
            out[:, :, ix] = np.rint(z[:, :, 0]*2**bits)/2**bits
        return out
    return c.shear(p, q, coefficient(t), coefficient(s), group, order, bound, ratio)


CONFIG = dict(c.BASE, name="units", setup=setup, gate=gate, reps=20,
              rules=(("reference", 0), ("rounded", 0), ("left", 0),
                     ("symmetric", 0), ("scaled", 0), ("binary", 0), ("scaled", 2),
                     ("right-scaled", 0), ("scaled-12", 0), ("scaled-20", 0)))


if __name__ == "__main__":
    from . import test_units
    c.main(CONFIG, test_units)
