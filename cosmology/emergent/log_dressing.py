"""Fixed-charge exponential coupling, central calibration and momentum response."""
from . import scheduled, cancellation as p, moment_response as moments
from scipy.linalg import solve as linear
from rip_queue.data import sha
import numpy as np

MU = np.pi/96
ALPHA = .001*MU
ANG = (.6,.85,moments.MATCH)
TYPES = dict(A=ANG[:1],B=ANG[1:2],C=ANG[2:],AB=ANG[:2],AC=ANG[::2])


def H(a):
    return float(1-a*np.tan(a)/2-np.log(2*(1+np.cos(a))))


def integrals(a):
    grid = p.Grid(384,176)
    x,W,I = grid.x,grid.W,grid.I
    u,v = p.c.profile(x,a,1.,1.)
    r = 2*(u.conj()*v).real
    # Positive half, direct and reflected source. Split the absolute value at x.
    J = x*(I@r)-I@(x*r)
    other = (W-I)@(x*r)-x*((W-I)@r)
    conv = J+other+x*(W@r)+W@(x*r)
    return dict(single=float(2*W@(x*r)),double=float(W@(r*conv)/2),
                exact1=float(2*np.log(2*(1+np.cos(a)))),
                exact2=float(2*(np.sin(a)+a*np.cos(a))),H=H(a))


def green(s,order,length=384):
    with np.errstate(over="ignore",invalid="ignore"):
        j = p.Grid(length*s,order)
    j.green.fill(0.)
    mu = MU/s
    left,right = np.cosh(mu*j.x),np.cosh(mu*(j.H-j.x))
    fac = -1/(mu*np.sinh(mu*j.H))
    j.G = fac*(right[:,None]*j.I*left+left[:,None]*(j.W-j.I)*right)
    j.DG = fac*mu*(-np.sinh(mu*(j.H-j.x))[:,None]*j.I*left+
                    np.sinh(mu*j.x)[:,None]*(j.W-j.I)*right)
    j.mu = mu
    return j


def system(j,a,y,h,b,alpha):
    m = np.exp(h+b)
    n = j.n
    A,B,w = j.split(y)
    rho = 2*np.sum(A*A-B*B,axis=0)
    S = m*rho
    f,J,_,_ = j.residual(y,a,0.,np.ones_like(a),m-1)
    F = np.zeros((len(y),n))
    R = np.zeros((n,len(y)))
    for i in range(len(a)):
        z = 2*i*n
        u,v = slice(z,z+n),slice(z+n,z+2*n)
        F[u],F[v] = j.I*(m*B[i]),j.I*(m*A[i])
        F[z] = 0.
        R[:,u] = 4*j.G*(m*A[i])
        R[:,v] = -4*j.G*(m*B[i])
    return np.r_[f,h-alpha*(j.G@S)],np.block([[J,F],[-alpha*R,j.eye-alpha*j.G*S]]),S


def profile(a,s,alpha,b,order,length=384,kernel=green):
    j = kernel(s,order,length)
    a = np.asarray(a)
    M = np.exp(b)
    waves = []
    for angle in a:
        u = p.c.profile(np.minimum(j.x,300/M),angle,M,1.)[0]
        waves.extend((u.real,u.imag))
    y = np.r_[np.concatenate(waves),M*np.cos(a)]
    h = np.zeros(j.n)
    for it in range(14):
        f,J,S = system(j,a,y,h,b,alpha)
        err = float(abs(f).max())
        if err<3.e-13:
            return j,y,h,J,S,err
        d = linear(J,f)
        y -= d[:len(y)]
        h -= d[len(y):]
    raise ArithmeticError("log stationary Newton residual")


def weak(a,s,b,order):
    j,y,h,J,S,err = profile((a,),s,0.,b,order)
    z = linear(J,np.r_[np.zeros(len(y)),j.G@S])
    rate = z[len(y)-1]/y[-1]
    central = z[len(y)]
    prediction = -2*np.sin(a)*moments.K(a)*j.mu/np.tanh(j.mu*j.H)*np.exp(-b)
    return dict(local=float(rate-central),central=float(central),raw=float(rate),H=H(a),
                next=float(prediction),remainder=float(rate-central-H(a)-prediction),error=err)


def solve(angles,s,alpha,b,order,length=384,kernel=green):
    j,y,h,J,S,err = profile(angles,s,alpha,b,order,length,kernel)
    A,B,w = j.split(y)
    z = A*A+B*B
    m = np.exp(h+b)
    W = 2*j.W
    G = alpha*(W@((j.DG@S)**2))
    U = (W@(h*h))*j.mu**2/alpha if alpha else 0.
    pressure = 2*(w-m[-1])@(A[:,-1]**2)+np.sum(A[:,-1]**4)
    if alpha:
        pressure -= .5*(j.mu*h[-1])**2/alpha
    edge = 2*j.H*pressure
    charge = z@j.W
    E = (4*charge@w)+W@(z*z).sum(axis=0)+.5*(G+U)
    Q = W@S
    # dP/dV at zero. Differentiate the two boosted matter ports plus h_t=-V h_x.
    ax = -B*(m+w[:,None]+z)
    bx = -A*(m-w[:,None]-z)
    matter = 2*W@(w@z+(A*bx-B*ax).sum(axis=0))
    inertia = matter+2*G
    raw = np.log(w/np.cos(angles))
    return dict(energy=float(E),source=float(Q),potential=float(U),gradient=float(G),
        boundary=float(edge),inertia=float(inertia),passive=float(Q/inertia),
        speed_one=float(Q/(matter+G)),speed_half=float(Q/(matter+4*G)),
        virial=float(E-Q-U-edge),mechanical=float(inertia-E-edge-G),
        error=err,charge=float(4*max(abs(charge-angles))),center=float(h[0]),
        mean=float(j.W@h/j.H),balance=float((j.W@h+alpha*j.W@S/j.mu**2)/j.H),
        local=(raw-b-h[0]).tolist(),raw=raw.tolist(),frequencies=w.tolist())


def trial(key):
    if key=="moments":
        return {x:integrals(TYPES[x][0]) for x in "ABC"}
    mode,typ,num,order = key.split("_")
    s,n = int(num),int(order)
    if mode=="weak":
        return {tag:weak(TYPES[typ][0],s,b,n) for tag,b in (("unit",0.),("up",.1),("down",-.1))}
    alpha = ALPHA/s**dict(A=0,B=1,C=2,long=1)[mode]
    result = {tag:solve(TYPES[typ],s,alpha,b,n,768 if mode=="long" else 384)
              for tag,b in (("unit",0.),("up",.1),("down",-.1))}
    return dict(**result,alpha=float(alpha))


def reduce(rows,flags):
    out,compare = {},{}
    for key,v in rows.items():
        if key=="moments" or "lost" in v:
            continue
        mode,typ,num,order = key.split("_")
        s = int(num)
        y = v["unit"]
        if mode=="weak":
            z = y["local"]
            drift = v["up"]["local"]-z
            d = dict(local=z,bias=z-y["H"],remainder=y["remainder"],drift=drift,
                predicted=v["up"]["next"]-y["next"],scaled=s*drift)
        else:
            if max(abs(x[k]) for x in (v["unit"],v["up"],v["down"])
                   for k in ("charge","virial","mechanical","balance"))>1.e-7:
                flags.append(key+" consistency")
            def obs(tag):
                a = v[tag]["local"]
                return a[0] if len(a)==1 else a[-1]-a[0]
            z = obs("unit")
            drift = obs("up")-z
            d = dict(local=z,per_alpha=z/v["alpha"],drift=drift,down=obs("down")-z,
                  slope=(obs("up")-obs("down"))/.2,scaled=s*s*drift,mean=y["mean"],
                  central=y["center"],ratio=y["passive"],raw_drift=v["up"]["raw"][0]-y["raw"][0]-.1)
        out.setdefault(mode+"_"+typ,{}).setdefault(num,{})[order] = d
    for typ in TYPES:
        for mode in ("A","C"):
            if "1" in out.get("B_"+typ,{}):
                out.setdefault(mode+"_"+typ,{})["1"] = out["B_"+typ]["1"]
    for name,panel in out.items():
        for num,v in panel.items():
            a,b = v.get("144"),v.get("208")
            if a and b:
                v["change"] = {k:abs(b[k]-a[k]) for k in b}
                prev = panel.get(str(int(num)//2),{}).get("208")
                if prev:
                    v["factors"] = {k:prev[k]/b[k] for k in ("local","drift") if b[k]}
            elif not name.startswith("long"):
                flags.append(name+" "+num+" order")
    for mode in ("A","B","C","weak","long"):
        for num,v in out.get(mode+"_A",{}).items():
            a = v.get("208")
            if not a:
                continue
            row = compare.setdefault(mode,{}).setdefault(num,{})
            for other in ("B","C"):
                b = out.get(mode+"_"+other,{}).get(num,{}).get("208")
                if b:
                    row[other] = {k:b[k]-a[k] for k in b}
            if "B" in row and "C" in row and row["B"]["local"]:
                row["enhancement"] = row["C"]["local"]/row["B"]["local"]
    return dict(series=out,contrast=compare)


if __name__=="__main__":
    scheduled.study("log-dressing","log_dressing",
        {k:sha(scheduled.AREA/k) for k in ("scale_forecast.md","moment_response.py","cancellation.py",
            "carrier.py","scalar_speed.md")},trial,reduce)
