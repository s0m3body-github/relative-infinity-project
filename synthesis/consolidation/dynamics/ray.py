"""Direct tick pairs, one-way and returned, on a normal-mode solution of the same chain."""
from itertools import product
from math import sqrt,ceil
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import pulse as p
from . import shell as s

LEVELS = ("200","400","800","1600")


def trace(gas,index,law,direction,shape,n):
    star = s.anchors(gas,"0")[index]
    grid = s.operators(s.background(gas,star),n,"uniform")
    w = np.sqrt(grid["mass"][law])
    q,f,dr,cs,g,r = [grid[k] for k in ("q","f","dr","s","g","mid")]
    flight = dr/(f*np.sqrt(q))
    A,B = n//2,4*n//5 if direction=="out" else n//5
    scale = sum((flight/np.sqrt(cs))[n//5:4*n//5])
    z = (grid["u"][1:]-(.25 if direction=="out" else .75))/.1
    v = np.maximum(1.-z*z,0.)**5
    if shape=="opposed":
        v *= 5*z
    v *= w/(scale*max(abs(v)))
    ev,vec = eigh_tridiagonal(*s.normalized(grid["force"],grid["mass"][law]),lapack_driver="stemr")
    expected = s.modes(grid["force"],grid["mass"][law])
    frequency_error = float(np.max(abs(ev[:4]/expected-1)))
    if frequency_error>1e-6:
        raise ArithmeticError("modal basis and kinetic norm disagree")
    amps = v@vec
    keep = (abs(amps)>=1.e-8*np.linalg.norm(v)/sqrt(n)) | (ev<=0)
    lost = float((amps[~keep]@amps[~keep])/(v@v))
    # Tabulate the independent continuous-time solution on the signal path.
    # psi=0 before the launch. Cubic interpolation also gives a derivative.
    start,end = min(A,B)-1,max(A,B)+1
    trip = sum(flight[start:end])
    dt = scale/max(1200,3*n)
    count = ceil((2.02*scale+2.01*trip)/dt)+6
    t = np.arange(count)*dt
    fr = np.sqrt(abs(ev[keep]))
    waves = np.sinc(t[:,None]*fr/np.pi)*t[:,None]
    unstable = ev[keep]<0
    if unstable.any():
        waves[:,unstable] = np.sinh(t[:,None]*fr[unstable])/fr[unstable]
    samples = (waves*amps[keep])@(vec[start-1:end,keep].T/w[start-1:end])
    def at(j,time):
        a = np.maximum(time,0.)/dt
        k = a.astype(int)
        b = a-k
        # The odd continuation provides the centered launch derivative.
        col = j-start
        table = samples[:,col:col+2]
        low = table[np.maximum(0,k-1)]
        u,y,top = table[k],table[k+1],table[k+2]
        low[k==0] = -table[1]
        l,r0 = .5*(y-low),.5*(top-u)
        d = y-u
        c,h = 3*d-2*l-r0,l+r0-2*d
        b = b[...,None]
        return u+b*(l+b*(c+b*h)),(l+b*(2*c+3*b*h))/dt
    def coeff(j,d):
        slope = (d[...,1]-d[...,0])/dr[j]
        mid = .5*(d[...,0]+d[...,1])
        lapse = cs[j]*(slope+(2/r[j]-g[j])*mid)
        return slope,g[j]*mid,lapse
    def proper(j,time):
        return .5*(coeff(j-1,at(j-1,time)[0])[2]+coeff(j,at(j,time)[0])[2])
    def path(i,k):
        return range(i,k) if i<k else range(i-1,k-1,-1)
    # Three combinations of emitter half-gap and amplitude, each in both signs.
    # Compare arrival periods from a common launch. Propagate the excess
    # travel time to preserve the tiny white dwarf contrast.
    trials = [(sign*eps,sep) for eps,sep in ((1e-4,.001),(5e-5,.001),(5e-5,.0005)) for sign in (1,-1)]
    a = np.array([eps for eps,sep in trials])[:,None,None]
    gap = np.array([sep*scale for eps,sep in trials])[:,None]
    emit = scale*p.SAMPLES
    ticks = emit[None,:,None]+gap[:,:,None]*np.array([-1.,0.,1.])
    extra = np.zeros_like(ticks)
    clock = 0.
    differential = 0.
    initial_lapse = proper(A,emit)
    def interval(x):
        return (np.exp(x[...,0])+4*np.exp(x[...,1])+np.exp(x[...,2]))/6
    emit_interval = interval(a*proper(A,ticks))
    def derivative(value):
        return (value[::2]-value[1::2])/(2*a[::2,:,0])
    def mismatch(x,y):
        return float(np.linalg.norm(x-y)/max(np.linalg.norm(y),1.e-15))
    def leg(first,last):
        nonlocal clock,extra,differential
        for j in path(first,last):
            mid = clock+.5*flight[j]
            vel = coeff(j,at(j,emit+mid)[1])
            differential = differential+flight[j]*(vel[0]-vel[1]-vel[2])
            def excess(arrive):
                u,d,l = coeff(j,at(j,arrive)[0])
                # R'/Gamma/lapse from first-order fields. Higher powers in
                # this interpolation are removed by the amplitude check.
                return flight[j]*np.expm1(np.log1p(a*u)-np.log1p(a*d)-a*l)
            guess = ticks+mid+extra
            extra += excess(guess+.5*excess(guess))
            clock += flight[j]
        local = proper(last,emit+clock)-initial_lapse
        rate = 1+(extra[...,2]-extra[...,0])/(2*gap)
        end_lapse = a*proper(last,ticks+clock+extra)
        diff = derivative(rate*interval(end_lapse)/emit_interval)
        errors = [mismatch(diff[2],local+differential),mismatch(diff[0],diff[1]),mismatch(diff[1],diff[2])]
        return diff[2],local,errors
    one,endpoint,forward = leg(A,B)
    echo,_,back = leg(B,A)
    return dict(index=index,n=n,retained=int(np.count_nonzero(keep)),lost=lost,scale=float(scale),
                frequency_error=frequency_error,
                one=one.tolist(),echo=echo.tolist(),endpoint=endpoint.tolist(),
                one_error=forward[0],return_error=back[0],amplitude_error=max(forward[1],back[1]),
                duration_error=max(forward[2],back[2]))


def worker(gas,law,direction,shape,level):
    return dict(inputs=s.hashes(),parameters=dict(gas=gas,law=law,direction=direction,shape=shape,level=level),
                rows=[trace(gas,r["index"],law,direction,shape,int(level)) for r in s.anchors(gas,"0")])


def reduce():
    packets,hashes = parents("shell-rays")
    entries = {}
    for par,files in packets:
        r = files["reading.json"]
        if r["parameters"]!=par or r["inputs"]!=s.hashes():
            raise ValueError("unmatched ray record")
        key = tuple(par[k] for k in ("gas","law","direction","shape","level"))
        if key in entries or [row["index"] for row in r["rows"]]!=[v["index"] for v in s.anchors(key[0],"0")]:
            raise ValueError("lost branch")
        entries[key] = r["rows"]
    if set(entries)!=set(product(s.GAS,s.LAWS,p.DIRECTIONS,p.SHAPES,LEVELS)):
        raise ValueError("incomplete ray grid")
    flags,examples,rows = [],{},{}
    for gas,direction,shape in product(s.GAS,p.DIRECTIONS,p.SHAPES):
        for star in s.anchors(gas,"0"):
            idx = star["index"]
            label = "/".join([gas,str(idx),direction,shape])
            def row(law,level):
                return entries[gas,law,direction,shape,level][idx]
            def series(law,channel):
                return np.array([row(law,n)[channel] for n in LEVELS])
            tests = {k:max(row(l,n)[k] for l,n in product(s.LAWS,LEVELS[-2:]))
                     for k in ("lost","one_error","return_error","amplitude_error","duration_error")}
            if tests["lost"]>1e-12 or max(tests.values())>.025:
                flags.append([label,tests])
            values = {}
            for channel in ("one","echo"):
                base = series("boost",channel)
                i = int(np.argmax(abs(base[-1])))
                item = dict(index=i,reference=float(base[-1,i]),time=float(p.SAMPLES[i]))
                for law in s.LAWS[1:]:
                    contrast = series(law,channel)-base
                    delta = contrast[:,i]
                    err = abs(delta[-1]-delta[-2])
                    item[law] = dict(series=delta.tolist(),spread=float(err),
                        contrast_resolved=bool(max(tests.values())<.025 and abs(delta[-1])>3*err and
                                              err<abs(delta[-2]-delta[-3])),
                        endpoints=float((series(law,"endpoint")-series("boost","endpoint"))[-1,i])
                                   if channel=="one" else None)
                values[channel] = item
            rows[label] = dict(checks=tests,**values)
            if label=="rep1/0/out/single":
                examples = {law:row(law,"1600") for law in s.LAWS}
    counts = {c:{l:sum(r[c][l]["contrast_resolved"] for r in rows.values()) for l in s.LAWS[1:]}
              for c in ("one","echo")}
    return dict(inputs=hashes,archive=s.hashes(),flags=flags,counts=counts,rows=rows,example=examples)


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",worker(*sys.argv[1:]))
    else:
        evidence("summary",reduce())
    verdict("diagnostic")
