"""Keep the gain, costs and orientation fixed while varying reversible rounding."""
import sys
import numpy as np
from . import coupled as f, area, carry as c


def increment(z,last):
    nearest = np.rint(z)
    other = np.rint(2*z)-nearest
    # Slot 0 reproduces the earlier rule. The complementary choice reverses
    # the rounding order. All three rewind using the last donor first.
    out = nearest.copy()
    j = 0 if last else 2
    out[:,:,j] = other[:,:,j]
    return out


def marked(du,dv,key):
    return f.gains(du,dv,"marked")


def exact(i,j,reverse,cfg):
    du,dv = cfg["edges"]
    if cfg["turned"]:
        i,j = j,i
    cell = du[:,i]*dv[:,j]
    return area.factors(c.MODES[:,None]*(-1 if reverse else 1),cell[:,:,None,None,None,None],8.)


COMMON = dict(f.CONFIG,seed=113623,encodings=("original","nearest","complement"),
              increment=increment)
MARK = dict(COMMON,name="round-mark",gains=marked)
AREA = dict(COMMON,name="round-area",gains=area.gains,coefficients=exact)


if __name__=="__main__":
    from . import test_rounding
    cfg = {"mark":MARK,"area":AREA}[sys.argv.pop(1)]
    f.main(cfg,test_rounding)
