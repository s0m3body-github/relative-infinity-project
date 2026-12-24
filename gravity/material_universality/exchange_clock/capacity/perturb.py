"""Two local records. The physical amplitude is the carrier plus a scaled response."""
import numpy as np
from . import ledger as m

RULES = ("reference","fixed","balanced","carrier","response","given")


def words(bits):
    # Four pairs of real words per two-component site.
    half = (bits+4)//2
    a = np.array([half,half,half+3,half-3,bits+4])
    b = bits+4-a
    b[-1] = bits+4
    return a,b


def trace(n,a,eps,law,bits,origin,kind,reverse=False):
    value,alpha,field,theory = m.setup(n,a,eps,law,origin,kind)
    carrier = m.setup(n,a,0.,law,origin,kind)[0]
    scalar = kind=="scalar"
    ba,bb = words(bits)
    sa,sb = np.exp2(ba),np.exp2(bb-4)
    beta = np.array([1/64,eps,eps,eps,eps])
    x = np.rint(carrier[:,:,None,:]*sa[:,None])
    y = np.rint((value-carrier)[:,:,None,:]*(sb/beta)[:,None])
    wraps = np.zeros(len(RULES),dtype=np.int64)
    def clip(z,b):
        span = np.exp2(b-1)[:,None]
        for q in (z.real,z.imag):
            bad = (q>=span)|(q< -span)
            if bad.any():
                wraps[1:] += bad.sum(axis=(0,1,3))
                q[:] = (q+span)%(2*span)-span
    clip(x,ba)
    clip(y,bb)
    def decode():
        return np.concatenate((ref[:,:,None,:],x/sa[:,None]+y*(beta/sb)[:,None]),axis=2)
    ref = value.copy()
    initial = decode()
    if reverse:
        x0,y0 = x.copy(),y.copy()
    # The correction is a translation depending only on the newly mixed
    # carrier at this site. No access to another experiment is required.
    c = -2*np.sin(field/2)**2
    s = np.sin(field)
    def add(back):
        gain = (sb/(sa*beta))*(-1 if back else 1)
        if scalar:
            y[:] += np.rint((c-1j*s)[:,:,None,None]*x*gain[:,None])
        else:
            p,q = x[...,0],x[...,1]
            y[...,0] += np.rint((c[...,None]*p+s[...,None]*q)*gain)
            y[...,1] += np.rint((c[...,None]*q-s[...,None]*p)*gain)
    def transfer(z,sign):
        for i,k in enumerate((sign,-sign)):
            z[...,i] = np.roll(z[...,i],k,axis=1)
    def rotate(z,angle,back):
        z[...,0],z[...,1] = m.mix(z[...,0],z[...,1],angle[...,None],back)
    angle = alpha if scalar else alpha+field
    def step(back):
        if back:
            transfer(x,-1)
            transfer(y,-1)
            add(True)
            if scalar:
                y[:] = m.rotate(y,field[:,:,None,None],True)
        rotate(x,alpha,back)
        rotate(y,angle,back)
        clip(x,ba)
        if not back:
            if scalar:
                y[:] = m.rotate(y,field[:,:,None,None])
            add(False)
            transfer(x,1)
            transfer(y,1)
        clip(y,bb)
    def exact(z,angle):
        co,si = np.cos(angle),np.sin(angle)
        p,q = z[...,0],z[...,1]
        return np.stack((co*p+si*q,co*q-si*p),axis=-1)
    gauge = 0.
    alt,pert = carrier.copy(),(value-carrier)/eps
    for tick in range(n//4):
        ref = exact(ref,angle)
        if scalar:
            ref *= np.exp(-1j*field)[...,None]
        transfer(ref,1)
        step(False)
        if reverse:
            alt = exact(alt,alpha)
            pert = exact(pert,angle)
            if scalar:
                pert = pert*np.exp(-1j*field)[...,None]+(c-1j*s)[...,None]*alt/eps
            else:
                p,q = alt[...,0],alt[...,1]
                pert += np.stack((c*p+s*q,c*q-s*p),axis=-1)/eps
            transfer(alt,1)
            transfer(pert,1)
            gauge = max(gauge,float(np.max(abs(alt+eps*pert-ref))))
        if tick==0:
            z = decode()[18:]
            phase_one = (np.conj(z)*np.roll(z,-1,axis=1)).sum(axis=(1,3))
    final = decode()
    if reverse:
        for tick in range(n//4):
            step(True)
        np.testing.assert_array_equal(x0,x)
        np.testing.assert_array_equal(y0,y)
    return m.readings(n,a,eps,initial,final,phase_one,wraps,theory,origin,gauge)


CONFIG = dict(m.CONFIG,name="perturb",trace=trace,rules=RULES)


if __name__=="__main__":
    from . import test_perturb
    m.main(CONFIG,test_perturb)
