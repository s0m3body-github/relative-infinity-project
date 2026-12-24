"""A change of variables eliminates the two separate spacings from each gate."""
import numpy as np
from . import carry as c, coupled as f


def factors(m,cell,code):
    half = m/(4*code)
    back = m*code*cell/(2*(1+m*m*cell/16))
    cosine = 1-half*back
    return half,back,cosine,half*(1+cosine)


def area_code(cell,bits):
    return np.rint(cell*2.**bits)*2.**(-bits)


def gains(du,dv,key):
    return 1/np.sqrt(dv),8*np.sqrt(du)


def coefficients(i,j,reverse,cfg):
    du,dv = cfg["edges"]
    if cfg["turned"]:
        i,j = j,i
    area = du[:,i]*dv[:,j]
    cells = np.stack([area_code(area,20),area_code(area,26),area],axis=2)
    m = c.MODES[:,None]*(-1 if reverse else 1)
    return factors(m,cells[:,:,:,None,None,None],8.)


CONFIG = dict(f.CONFIG,name="area",gains=gains,coefficients=coefficients,
              encodings=("area20","area26","exact"))


if __name__=="__main__":
    from . import test_area
    f.main(CONFIG,test_area)
