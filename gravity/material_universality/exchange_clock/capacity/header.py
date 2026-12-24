"""Choose a fixed gain on entry from the first crossing on a derivative ray."""
import numpy as np
from . import coupled as f, carry as c, area


def code(du,dv,key):
    # For all test layouts du/dv0 <= 7. Even a full ramp slope at m=1
    # then needs at most 32 sqrt(7)/12 < 8, or 3.5 for the floor K=4.
    target = 1/(12*np.sqrt(du*dv[:,:1]))
    if key=="two":
        return np.exp2(2*np.clip(np.floor(np.log2(target)/2),1,4))
    return np.exp2(np.clip(np.floor(np.log2(target)),1,8))


def gains(du,dv,key):
    return 1/np.sqrt(dv),np.sqrt(du)*code(du,dv,key)


def coefficients(i,j,reverse,cfg):
    du,dv = cfg["edges"]
    if cfg["turned"]:
        i,j = j,i
    if "code" not in cfg:
        cfg["code"] = np.stack([code(du,dv,k) for k in cfg["encodings"]],axis=2)
    cell = (du[:,i]*dv[:,j])[:,:,None,None,None,None]
    return area.factors(c.MODES[:,None]*(-1 if reverse else 1),cell,
                        cfg["code"][:,i,:,None,None,None])


# Fixed-width packets reserve header space on both rays. The scalar does not
# use its spare field. 'given' supplies the scale externally for comparison.
CONFIG = dict(f.CONFIG,name="header",gains=gains,coefficients=coefficients,
              encodings=("two","three","given"),debits=(3,4,1))


if __name__=="__main__":
    from . import test_header
    f.main(CONFIG,test_header)
