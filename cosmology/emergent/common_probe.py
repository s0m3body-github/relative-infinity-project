"""Independently solve the old and common-scale stationary probes and signed boosts."""
from . import scheduled,log_dressing as d
from rip_queue.data import sha
import numpy as np

TYPES = dict(**d.TYPES,XC=(.40,d.ANG[-1]),X=(.40,))
LOADS = dict(strong=.15,medium=.05,weak=.001)


def fixed(typ,load,L,n,power,b,kernel=d.green):
    s = np.exp(-power*b/2)
    return d.solve(TYPES[typ],s,load*d.MU,b,n,L/s,kernel)


def uniform(typ,load,L,n,power,kernel=d.green):
    def read(b,length=L):
        return fixed(typ,load,length,n,power,b,kernel)
    base = read(0.)
    E = base["energy"]
    S = base["source"]+power*base["potential"]/2
    def derivative(h):
        return (read(h)["energy"]-read(-h)["energy"])/(2*h)
    a,b = derivative(.002),derivative(.001)
    t = .1
    shifted = read(t)
    def changes(v):
        return np.log(np.array(v["frequencies"])/base["frequencies"])-t
    values = changes(shifted)
    z = dict(S=S,E=E,S_over_E=S/E,boundary=base["boundary"],
        derivative=[a,b,(4*b-a)/3],derivative_error=(4*b-a)/3-S,
        pressure_closure=S-E+base["boundary"]+(1-power/2)*base["potential"],
        change=values.tolist(),ratio=float(values[-1]-values[0]),absolute=base["local"],
        fixed_energy=float(np.log(shifted["energy"]/E)-t),
        max_charge=max(base["charge"],shifted["charge"]),center=base["center"])
    if power==2:
        moved = read(t,L*np.exp(-t))
        err = changes(moved)
        z.update(scale_error=float(max(abs(err))),scaled_energy=float(np.log(moved["energy"]/E)-t),
                 scaled_h=float(moved["center"]-base["center"]),scaled_charge=moved["charge"])
    return z


def moving(typ,load,L,n,c2,v,kernel=d.green):
    # The static Green solver uses 1/s for mu and rescaled alpha for the source.
    gamma = 1/np.sqrt(1-v*v)
    dilation = gamma*np.sqrt(1-v*v/c2)
    alpha = load*d.MU
    j,y,h,*_ = d.profile(TYPES[typ],dilation,alpha/dilation**2,0.,n,L*gamma/dilation,kernel)
    t = -np.cos(np.arange(n+1)*np.pi/n)
    def derivative(u):
        coef = np.fft.rfft(np.r_[u[::-1],u[1:-1]]).real/n
        coef[[0,-1]] *= .5
        return np.polynomial.chebyshev.chebval(t,np.polynomial.chebyshev.chebder(coef))*(
            2/np.log1p(j.H/4))/(4+j.x)
    hprime = derivative(h)
    A,B,w = j.split(y)
    even = np.zeros_like(h)
    for a,b,omega in zip(A,B,w):
        # Rest-frame carrier contributes a linear phase in xi at lab t=0.
        u = a+1j*b
        du = derivative(a)+1j*derivative(b)
        for side in (1,-1):
            spin = u if side==1 else u.conj()
            dx = du if side==1 else du.conj()
            even += gamma*(1+side*v)*(spin.conj()*(dx+1j*v*omega*spin)).imag
    return float(2*j.W@(even+gamma*v*hprime*hprime/(c2*alpha)))


def motion(typ,load,L,n,kernel=d.green):
    r = fixed(typ,load,L,n,0,0.,kernel)
    E,U,G,S,B = [r[k] for k in ("energy","potential","gradient","source","boundary")]
    out = dict(E=E,U=U,G=G,S=S,B=B)
    for tag,c2 in (("one",1.),("half",.5)):
        points = []
        for v in (.04,.02,.01):
            pos = moving(typ,load,L,n,c2,v,kernel)
            neg = moving(typ,load,L,n,c2,-v,kernel)
            points.append([v,pos,neg,(pos-neg)/(2*v)])
        a,b,c = (row[3] for row in points)
        u,t = (4*b-a)/3,(4*c-b)/3
        M = (16*t-u)/15
        out[tag] = dict(raw=points,M=M,unit=(S+U)/M,old=S/M,normalized=M/E,
                       change=M-t,closure=M-E-B-(1/c2-1)*G)
    return out


def spatial(typ,load,L,n):
    angles = np.array(TYPES[typ])
    alpha = load*d.MU
    j,y0,h0,*_ = d.profile(angles,1,alpha,0.,n,L)
    k = 2*np.pi*round(.2*L/(2*np.pi))/L
    charge = []
    def ratio(amp):
        b = amp*np.cos(k*j.x)
        V = j.mu*j.mu*np.expm1(2*b)
        y,h = y0.copy(),h0.copy()
        for _ in range(10):
            f,J,_ = d.system(j,angles,y,h,b,alpha)
            f[len(y):] -= j.G@(V*h)
            J[len(y):,len(y):] -= j.G*V
            if max(abs(f))<2.e-13:
                a,t,w = j.split(y)
                charge.append(float(4*max(abs((a*a+t*t)@j.W-angles))))
                return float(np.log(w[-1]/w[0]))
            r = d.linear(J,f)
            y -= r[:len(y)]
            h -= r[len(y):]
        raise ArithmeticError("spatial Newton residual")
    def step(v):
        return (ratio(v)-ratio(-v))/(2*v)
    a,b = step(.001),step(.0005)
    return dict(k=float(k),contrast=(4*b-a)/3,change=(b-a)/3,charge=max(charge))


def old128(typ,L,n):
    angles = TYPES[typ]
    s = 128
    alpha = d.ALPHA/s
    a,b = [d.solve(angles,s,alpha,shift,n,L) for shift in (0.,.1)]
    delta = (np.array(b["local"])-a["local"])
    return dict(drift=float(delta[1]-delta[0]),charge=max(a["charge"],b["charge"]),
                residual=max(a["error"],b["error"]),mean=a["mean"])


def trial(key):
    mode,typ,source,length,order = key.split("_")
    f = {"new":uniform,"old":uniform,"boost":motion,"spatial":spatial}
    if mode=="forecast":
        return old128(typ,int(length),int(order))
    args = [typ,LOADS[source],int(length),int(order)]
    if mode in ("new","old"):
        args.append(2 if mode=="new" else 0)
    return f[mode](*args)


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        kind,typ,load,L,n = key.split("_")
        if kind=="forecast":
            want = 7.73e-12 if typ=="AB" else -1.33e-14
            q = dict(drift=v["drift"],target=want,error=v["drift"]-want)
        elif kind=="boost":
            q = {s+"_"+k:v[s][k] for s in ("one","half") for k in ("unit","old","normalized","closure")}
            if max(abs(v[s]["closure"]) for s in ("one","half"))>2.e-7:
                flags.append(key+" momentum")
        elif kind=="spatial":
            q = v
        else:
            q = {k:v[k] for k in ("S_over_E","ratio","fixed_energy","derivative_error","boundary","pressure_closure")}
            q.update(max_rate=max(abs(x) for x in v["change"]),bias=max(abs(x) for x in v["absolute"]))
            if kind=="new":
                q.update(scale_error=v["scale_error"],scaled_energy=v["scaled_energy"])
            if max(abs(v["derivative_error"]),abs(v["pressure_closure"]),v["max_charge"])>1.e-7:
                flags.append(key+" balance")
        out.setdefault(key.rsplit("_",1)[0],{})[n] = q
    for name,panel in out.items():
        orders = sorted(panel,key=int)
        if len(orders)<2:
            flags.append(name+" incomplete")
        else:
            a,b = (panel[k] for k in orders[-2:])
            panel["changes"] = {k:abs(a[k]-b[k]) for k in b}
    return dict(series=out)


if __name__=="__main__":
    scheduled.study("common-probe","common_probe",
        {k:sha(scheduled.AREA/k) for k in ("common_scale_forecast.md","log_dressing.py","cancellation.py")},
        trial,reduce)
