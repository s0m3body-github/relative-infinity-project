"""Forward calculation of the two HUST-09 torsional frequency contrasts."""
from pathlib import Path
import csv
import numpy as np
from .. import transfer

HERE = Path(__file__).parent
A = transfer.a
G0 = A.G*1.e11
CORRECTION = 1+(-211.80+17.54)*1.e-6
TU = (
    dict(sep=157.16154,mass=[778.1794,778.1763],diameter=[57.15101,57.15063],
         heights=[34.176,34.188],pendulum=34.250,tilt=[4.06,-1.91],
         coefficient=25202.85,source=1.682275,background=.000030,difference=1.682245,
         statistical=.000031,G=6.67352,error=.00019),
    dict(sep=157.37011,mass=[778.1796,778.1756],diameter=[57.15123,57.15074],
         heights=[34.229,34.218],pendulum=34.205,tilt=[4.07,-1.63],
         coefficient=25066.58,source=1.673407,background=.000272,difference=1.673135,
         statistical=.000039,G=6.67346,error=.00021))
LENGTHS = np.array([91.465463,12.014705,26.216178])/1000
GLASS = .06338388
LAYER = 49.863e-6
INERTIA = 4.5057e-5
CHIPS = np.array([[45.,6.,13.,-2.96],[22.,-6.,-13.,-3.30],[-40.,6.,-13.,-2.93]])


def aba(y,t,near):
    assert np.all(near[1:]!=near[:-1])
    weight = (t[1:-1]-t[:-2])/(t[2:]-t[:-2])
    return np.where(near[1:-1],1.,-1.)*(y[1:-1]-(y[:-2]+weight*(y[2:]-y[:-2])))


def periods():
    with (HERE/"periods.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows)==54
    series = []
    for group in (rows[:20],rows[20:28],rows[28:40],rows[40:]):
        near = np.array([r["setting"]=="Near" for r in group])
        periods = np.array([float(r["period_s"]) for r in group])
        time = np.array([float(r["time_day"]) for r in group])
        y = (2*np.pi/periods)**2*1.e6
        contrast = aba(y,time,near)
        series.append(dict(near_first=bool(near[0]),periods=periods.tolist(),
                           differences=contrast.tolist(),mean=float(contrast.mean()),
                           equal=float(aba(y,np.arange(len(y)),near).mean()),
                           same_start=float(aba(y,time,np.arange(len(y))%2==0).mean())))
    results = []
    for k,(i,j) in enumerate(((0,1),(3,2))):
        q = TU[k]
        f = CORRECTION*1.e5/q["coefficient"]
        p,z = series[i],series[j]
        contrast = p["mean"]-z["mean"]
        results.append(dict(contrast=contrast,source=p["mean"],empty=z["mean"],
                            equal=p["equal"]-z["equal"],same_start=p["same_start"]-z["same_start"],
                            residual=contrast-q["difference"],inferred=f*contrast,
                            from_table=f*q["difference"],G_residual=f*contrast-q["G"],
                            predicted=G0/f,at_unit_residual=G0/f-q["difference"]))
    return dict(series=series,estimates=results)


def lens(r,R,b):
    if b==0:
        return np.ones_like(r),np.zeros_like(r)
    q = (r+R-b)**2*(b*b+2*b*(r+R)-3*(r-R)**2)/(16*b*R**3)
    g = 3*r*(R**2-(r-b)**2)/(4*b*R**3)
    return (np.where(b<=r-R,1.,np.where(b>=r+R,0.,q)),
            np.where(abs(r-b)<R,g,0.))


def profile(r,w,R,b,derivative=False):
    """Sum the cubic and reciprocal terms only on their active radius intervals."""
    assert min(r)>R and np.all(np.diff(b)>0)
    left = np.searchsorted(b,r-R,side="right")
    right = np.searchsorted(b,r+R)
    def accumulate(ix,v):
        return np.bincount(ix,weights=v,minlength=len(b)+1)[:-1].cumsum()
    def active(v):
        return accumulate(left,v)-accumulate(right,v)
    inv = np.divide(1.,b,out=np.zeros_like(b),where=b>0)
    if derivative:
        w = w*3*r/(4*R**3)
        return active(w*(R**2-r**2))*inv+active(2*w*r)-b*active(w)
    full = w.sum()-accumulate(left,w)
    w = w/(16*R**3)
    return (full+b**3*active(w)-6*b*active(w*(r**2+R**2))+
            8*active(w*(r**3+R**3))-3*inv*active(w*(r**2-R**2)**2))


def rotation(q,theta,level=False):
    x,y = np.zeros(2) if level else np.array(q["tilt"])*.001
    sx,sy,st = np.sin([x,y,theta])
    cx,cy,ct = np.cos([x,y,theta])
    basis = np.array([[cy,0.,-sy],[sx*sy,cx,sx*cy],[cx*sy,-sx,cx*cy]])
    return basis@np.array([[ct,st,0.],[-st,ct,0.],[0.,0.,1.]])


def nodes(n,axis=None,sign=1):
    values = []
    for j,length in enumerate(LENGTHS):
        if j==axis:
            values.append(np.array([[sign*length/2],[1.]]))
        else:
            values.append(np.array(A.gauss4(-length/2,length/2,n*(2 if j==0 else 1))).T)
    p = np.meshgrid(*(x for x,w in values),indexing="ij")
    w = np.einsum("i,j,k->ijk",*(w for x,w in values))
    return np.stack(p,axis=-1).reshape(-1,3),w.ravel()


def surfaces(n,rot):
    xyz,flow,coating = [],[],[]
    for axis in range(3):
        for sign in (-1,1):
            p,w = nodes(n,axis,sign)
            x = p@rot
            normal = rot[axis]*sign
            flux = x[:,0]*normal[1]-x[:,1]*normal[0]
            thick = (1.,.824,.782)[axis]
            if axis==2 and sign>0:
                thick = .51-.286*np.exp(-abs(p[:,0])/.0133)
            xyz.append(x)
            flow.append(w*flux)
            coating.append(w*thick)
    coat = np.concatenate(coating)
    mass = GLASS-CHIPS[:,3].sum()*1.e-8
    return (np.vstack(xyz),np.concatenate(flow)*mass/np.prod(LENGTHS),
            coat*(LAYER/coat.sum()))


def response(q,xyz,b,weight,material=None,point=False):
    x,y,z = xyz.T
    result = np.zeros_like(b)
    for i,side in enumerate((-1,1)):
        D = side*q["sep"]*.0005
        R = q["diameter"][i]*.0005
        dz = z-(q["heights"][i]-q["pendulum"])*.001
        M = q["mass"][i]*.001
        for sign,X,Y in ((1,D,0.),(-1,0.,D)):
            r = np.sqrt((x-X)**2+(y-Y)**2+dz**2)
            h,j = x*X+y*Y,y*X-x*Y
            if weight is not None:
                w = weight*j/r**3
                if point:
                    cut = np.searchsorted(b,r,side="right")
                    a = w.sum()-np.bincount(cut,weights=w,minlength=len(b)+1)[:-1].cumsum()
                else:
                    a = profile(r,w,R,b)
                result += sign*M*a
            if material is not None:
                base = material*(h/r**3-3*j*j/r**5)
                slope = material*j*j/r**4
                if weight is None:
                    # Independent volume check uses the unexpanded lens.
                    a = []
                    for edge in b:
                        f,df = lens(r,R,edge)
                        a.append(base@f+slope@df)
                    total = np.array(a)
                else:
                    total = profile(r,base,R,b)+profile(r,slope,R,b,True)
                result += sign*M*total
    return result/INERTIA


def simulate(i,n,mode,b,theta=0.):
    q = TU[i]
    if mode=="swing":
        t = np.pi*np.arange(1,6)/6
        return sum((np.sin(v)**2/3)*simulate(i,n,"full",b,.003*np.cos(v)) for v in t)
    rot = rotation(q,theta,mode=="level")
    if mode=="volume":
        p,w = nodes(n)
        mass = GLASS-CHIPS[:,3].sum()*1.e-8
        return response(q,p@rot,b,None,w*(mass/np.prod(LENGTHS)))
    p,w,coat = surfaces(n,rot)
    if mode in ("bare","point"):
        return response(q,p,b,w,point=mode=="point")
    if mode not in ("full","level","uniform"):
        raise ValueError(mode)
    if mode=="uniform":
        # A coating of the same total mass spread through the glass.
        return response(q,p,b,w*(1+LAYER/GLASS))
    chips = CHIPS[:,:3]*.001@rot
    return response(q,np.vstack((p,chips)),b,np.r_[w,np.zeros(3)],
                    np.r_[coat,CHIPS[:,3]*1.e-8])
