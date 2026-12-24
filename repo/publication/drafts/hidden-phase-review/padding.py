"""Post hoc test of enlargement in the independent two-field solver."""
import numpy as np
import compact_field as m

PAIR = (14.8125,14.875)
TIMES = (400,800,1600)
MODES = ("left","right","split","drop","fixed")
CASES = [(j,n,mode) for n in (4,8) for mode in MODES for j in PAIR]


def regression():
    # The original even grid has a reflection fixed point at its left end.
    u = np.array([3+4j,1,7j,2-3j,2,4j])
    v = m.mirror(u)
    for k in (1,4,7):
        left = np.pad(u,k)
        assert np.max(abs(left-m.mirror(np.pad(v,k))))==5
        assert np.array_equal(embed(u,k,"left"),left)
        assert np.array_equal(embed(u,k,"right"),m.mirror(np.pad(v,k)))
        for mode in ("drop","split"):
            a,b = embed(u,k,mode),embed(v,k,mode)
            assert np.array_equal(m.mirror(a),b)
            loss = 25 if mode=="drop" else 0
            assert abs(np.vdot(a,a)-np.vdot(u,u)+loss)<1e-12
    if not __debug__:
        raise RuntimeError("Enable assertions")


def embed(u,k,mode):
    if k<=0 or mode not in MODES[:4]:
        raise ValueError("embedding")
    out = np.pad(u,k)
    if mode!="left":
        a,b = {"right":(0,1),"drop":(0,0),"split":(2**-.5,2**-.5)}[mode]
        out[k],out[-k] = a*u[0],b*u[0]
    return out


def read(x,n,u,v,t):
    den = abs(u)**2+abs(v)**2
    k = 2*np.pi*np.fft.fftfreq(len(x),1/n)
    centre = m.ROWS[14.]["b"]*t
    def spectral(c):
        weight = 24*np.sinc(12*k/np.pi)*np.exp(1j*k*(c-x[0]))
        return float(np.sum(np.fft.fft(den)*weight).real/(len(x)*2.4))
    curve = m.CubicSpline(x,m.cumulative_simpson(den,dx=1/n,initial=0))
    return dict(time=t,spectral=spectral(centre),other=spectral(-centre),
                spline=float((curve(centre+12)-curve(centre-12))/2.4),
                reflection=float(abs(u-m.mirror(v)).max()),charge=float(den.sum()/n-2.4),
                edge=float(den[abs(x)>t+32].sum()/n))


def run(case):
    regression()
    j,n,mode = CASES[case]
    now,records,events = 0,[],[]
    for t in TIMES:
        x = m.grid(TIMES[-1] if mode=="fixed" else t,n)
        if not now:
            u = m.initial(x,n,j)
            v = u.copy()
        elif mode!="fixed":
            k = (len(x)-len(u))//2
            on_axis = float(max(abs(u[0]),abs(v[0])))
            err = abs(u-m.mirror(v))
            before = float(err.max())
            interior = float(err[1:].max())
            expected = max(interior,{"left":on_axis,"right":on_axis,
                           "drop":0.,"split":float(err[0])/np.sqrt(2)}[mode])
            q = abs(u[0])**2+abs(v[0])**2
            u,v = embed(u,k,mode),embed(v,k,mode)
            after = float(abs(u-m.mirror(v)).max())
            assert abs(after-expected)<1e-14
            events.append(dict(time=now,endpoint=on_axis,before=before,after=after,
                               expected=float(expected),removed=float(q/n if mode=="drop" else 0)))
        u,v = m.full(u,v,n,1/(2*n),(t-now)*2*n)
        records.append(read(x,n,u,v,t))
        now = t
    return dict(j=j,n=n,mode=mode,records=records,events=events)


def score(rows):
    assert [(r["j"],r["n"],r["mode"]) for r in rows]==CASES
    lookup = {(r["j"],r["n"],r["mode"]):r for r in rows}
    flags,changes = [],[]
    for n in (4,8):
        for mode in MODES:
            group = [lookup[j,n,mode] for j in PAIR]
            base = [lookup[j,n,"fixed"] for j in PAIR]
            for h,t in enumerate(TIMES):
                a,b = values = [g["records"][h] for g in group]
                for j,r in zip(PAIR,values):
                    assert r["time"]==t
                    if (abs(r["charge"])>1e-7 or r["edge"]>1e-6 or
                        r["reflection"]>1e-8 or abs(r["spectral"]-r["other"])>1e-8):
                        flags.append([j,n,mode,t])
                changes.append(dict(n=n,mode=mode,time=t,
                    defect=max(r["reflection"] for r in values),
                    signed=[r["spectral"]-r["other"] for r in values],
                    to_fixed=[r["spectral"]-g["records"][h]["spectral"] for r,g in zip(values,base)],
                    gap=a["spectral"]-b["spectral"]))
    return dict(flags=flags,changes=changes,rows=rows,
                compatible=all(abs(r["gap"])<=.02 for r in changes))
