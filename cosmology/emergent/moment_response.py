"""Independent single-clock Taylor solves and incident massive scalar scattering."""
from . import scheduled,frequency as f,record_audit as audit
from . import cancellation as p, composition as m, scalar_speed as speed
from rip_queue.data import sha
import numpy as np
from scipy.integrate import quad
from scipy.linalg import lu_factor,lu_solve
from functools import lru_cache

MATCH = 1.29877495384
PAIRS = dict(base=p.BASE,matched=(.60,MATCH),near=(.60,1.30),other=(.50,1.))
ANG = (.4,.5,.6,.75,.85,1.,MATCH,1.30)
ORDERS = (96,144)
LEVELS = dict(passive=0.,inferred=m.INFERRED,old=.5)
FORECAST = .4734310494


def K(a):
    return float(-a/(4*np.sin(a)*np.cos(a))-(np.pi**2/3-a*a)/(8*np.sin(a)**2))


def stationary(a):
    def rho(x):
        u,v = p.c.profile(np.array([x]),a,1.,1.)[:,0]
        return 2*float((u.conjugate()*v).real)
    def integrate(fun):
        val,err = quad(fun,0.,128.,epsabs=1.e-12,epsrel=2.e-13)
        return 2*val,2*err
    total,_ = integrate(rho)
    second,error = integrate(lambda x:x*x*rho(x))
    derivative,_ = integrate(lambda x:x*x*audit.response(x,a,1.))
    return dict(angle=a,Q=4*a,omega=float(np.cos(a)),total=total,integrated=second,
        I2=float((np.pi**2/3-a*a)/np.sin(a)),quad_error=error,
        K=K(a),integrated_K=float(derivative/(2*np.cos(a))))


def form(a,k):
    if k==0:
        return 1.
    z = a+1.e-20j
    u = k/(2*np.sin(z))
    return float((2*np.pi*k*np.cosh(z*u)/np.sinh(np.pi*u)).imag/(4.e-20*np.cos(a)))


def on_shell(mult):
    s = speed.SPEEDS["root"]
    w,_ = speed.constants(s,1.)
    k = mult*w/np.sqrt(1-s*s)
    return float(np.hypot(w,s*k)),float(k)


def system(grid,stationary,j):
    # One real sector. F is the imposed mass profile, u is nu squared.
    n,I = grid.n,grid.I
    A,B,w = stationary.A[j],stationary.B[j],stationary.w[j]
    D = A*A+B*B
    mass = 1+stationary.h
    a,b,r,t = [slice(i*n,(i+1)*n) for i in range(4)]
    P = np.eye(4*n+1)
    H = np.zeros_like(P)
    rhs = np.zeros((4*n+1,n))
    P[a,0] -= 1.
    P[r,2*n] -= 1.
    P[a,a] += I*(2*A*B)
    P[a,b] += I*(mass+w+D+2*B*B)
    P[a,t] -= I
    P[b,a] -= I*(w-mass+D+2*A*A)
    P[b,b] -= I*(2*A*B)
    P[b,r] += I
    P[r,r] += I*(2*A*B)
    P[r,t] += I*(mass+w+D-2*A*A)
    P[t,r] += I*(mass-w-D+2*B*B)
    P[t,t] -= I*(2*A*B)
    P[t,-1] = -I@A
    H[r,b],H[t,a] = I,-I
    rhs[a],rhs[b] = -I*B,-I*A
    P[0,a],P[0,b] = grid.W*A,grid.W*B
    P[2*n,2*n-1] = 1.
    P[-1,-1],P[-1,4*n-1] = 0.,1.
    return P,H,rhs,-1./(w*A[0])


def bare(g,s,j,nu):
    P,H,R,kappa = system(g,s,j)
    lu = lu_factor(P)
    def solve(rhs):
        return lu_solve(lu,rhs)
    # P y = R cos(kx) + nu^2 H y. Coefficients are ordinary series coefficients.
    x = g.x
    y0,y2,y4 = solve(R@np.column_stack((np.ones_like(x),-.5*x**2,x**4/24))).T
    t2,tx = solve(H@np.column_stack((y0,y2))).T
    t4 = solve(H@t2)
    terms = np.stack((y0,t2,y2,t4,tx,y4))
    coeff = kappa*terms[:,2*g.n]
    profiles = np.cos(x[:,None]*nu*np.array([0.,1.,.5,2.,np.sqrt(2.)]))
    J = P-nu**2*H
    rhs = R@profiles
    y = lu_solve(lu_factor(J),rhs)
    v = np.r_[kappa*y[2*g.n],kappa*solve(rhs[:,1])[2*g.n]]
    return v,coeff,float(abs(y[-1]).max()),float(abs(J@y-rhs).max()),float(abs(terms[:,-1]).max())


def spectrum(pair,L,order,nu):
    angles = PAIRS[pair]
    g = p.Grid(L,order)
    s = g.solve(angles,0.)
    A,B = [bare(g,s,j,nu) for j in (0,1)]
    coeff = B[1]-A[1]
    result = dict(series=dict(zip(("zero","temporal2","spatial2","temporal4","mixed","spatial4"),
                                   coeff.tolist())),individual=[A[1].tolist(),B[1].tolist()],
                  direct=K(angles[1])-K(angles[0]),tail=s.edge,nu=nu)
    result["series"]["null4"] = float(sum(coeff[3:]))
    result["series"]["null2"] = float(sum(coeff[1:3]))
    for i,(tag,k) in enumerate(zip(("uniform","null","half","double","gapless","static"),
                                   (0.,nu,.5*nu,2*nu,np.sqrt(2.)*nu,nu))):
        freq = 0. if tag=="static" else nu
        delta = float(B[0][i]-A[0][i])
        pred = result["direct"]*(freq**2-k**2)
        result[tag] = dict(A=float(A[0][i]),B=float(B[0][i]),delta=delta,nu=freq,k=float(k),
            leading=float(pred),model_error=float(delta-pred),gauge=max(A[2],B[2]))
    exact = form(angles[1],nu)-form(angles[0],nu)
    result["static"]["form"] = exact
    result["static"]["form_error"] = abs(exact-result["static"]["delta"])
    if nu in (.01,.04):
        def difference(b):
            value = g.solve(angles,0.,offset=np.expm1(b*np.cos(nu*g.x)))
            return np.log(value.w[1]/value.w[0])
        coarse,fine = [(difference(h)-difference(-h))/(2*h) for h in (.001,.0005)]
        result["static"]["offset_error"] = float(abs((4*fine-coarse)/3-exact))
    result.update(residual=max(A[3],B[3]),series_gauge=max(A[4],B[4]))
    return result


def incident(pair,L,order,mult,level):
    nu,k = on_shell(mult)
    g = p.Grid(L,order)
    s = g.solve(PAIRS[pair],LEVELS[level])
    # Eliminate the matter amplitudes first, then solve for the outgoing perturbation.
    gamma = -1j*k
    left,right = np.cosh(gamma*g.x),np.exp(-gamma*(g.H-g.x))
    green = -LEVELS[level]*g.mu**2/(gamma*np.exp(gamma*g.H))*(
        right[:,None]*g.I*left+left[:,None]*(g.W-g.I)*right)
    slopes,response = [],np.zeros((g.n,g.n))
    for j in (0,1):
        P,H,R,gain = system(g,s,j)
        Y = lu_solve(lu_factor(P-nu*nu*H),R)
        response += 4*(s.A[j,:,None]*Y[:g.n]-s.B[j,:,None]*Y[g.n:2*g.n])
        slopes.append((gain*Y[2*g.n],Y[-1]))
    F = np.cos(k*g.x)
    J = np.eye(g.n)-green@response
    h = lu_solve(lu_factor(J),F)
    a,b = [z@h for z,_ in slopes]
    diff = b-a
    return dict(nu=nu,k=k,real=float(diff.real),imag=float(diff.imag),amplitude=float(abs(diff)),
        incident_only=float((slopes[1][0]-slopes[0][0])@F),
        leading=(K(PAIRS[pair][1])-K(PAIRS[pair][0]))*(nu**2-k**2),
        gauge=float(max(abs(x@h) for _,x in slopes)),residual=float(abs(J@h-F).max()),
        scattered=float(abs(h[-1]-F[-1])),seam=s.edge)


def trial(key):
    if key=="moments":
        root = p.brentq(lambda a:K(a)-K(.6),1.,1.4,xtol=5.e-15)
        return dict(stationary=[stationary(a) for a in ANG],root=float(root),given=MATCH,
                    tuning=K(MATCH)-K(.6),original=K(.85)-K(.6),forecast=FORECAST)
    kind,pair,L,arg = key.split("_")
    def get(n):
        if kind=="bare":
            return spectrum(pair,int(L),n,float(arg))
        return incident(pair,int(L),n,float(arg),kind)
    return dict(zip(("coarse","fine"),map(get,ORDERS)))


def reduce(rows,flags):
    tables,scattering = {},{}
    for key,v in rows.items():
        if key=="moments" or "lost" in v:
            continue
        kind,pair,L,arg = key.split("_")
        a,b = v["coarse"],v["fine"]
        if b["residual"]>1.e-8:
            flags.append(key+" residual")
        if kind!="bare":
            change = float(np.hypot(a["real"]-b["real"],a["imag"]-b["imag"]))
            scattering.setdefault("_".join((kind,pair,L)),{})[arg] = dict(**b,change=change)
            if b["gauge"]>1.e-8:
                flags.append(key+" gauge")
            continue
        if b["uniform"]["gauge"]>1.e-8 or b["series_gauge"]>1.e-7 or b["static"]["form_error"]>1.e-8:
            flags.append(key+" boundary or form")
        series = tables.setdefault(pair+"_"+L,{})
        row = dict(nu=b["nu"],coeff=b["series"],deltaK=b["direct"],
            coeff_change={k:abs(x-a["series"][k]) for k,x in b["series"].items()})
        for tag in ("uniform","null","static","half","double","gapless"):
            z = b[tag]
            change = abs(z["delta"]-a[tag]["delta"])
            row[tag] = dict(delta=z["delta"],leading=z["leading"],change=change,
                resolved=bool(abs(z["delta"])>4*max(change,1.e-13)))
        series[arg] = row
    for series in tables.values():
        for row in series.values():
            for prev in series.values():
                if prev["nu"]*2==row["nu"] and row["nu"]>0:
                    row["doubling"] = {k:row[k]["delta"]/prev[k]["delta"]
                        for k in ("uniform","static") if row[k]["resolved"] and prev[k]["resolved"]}
    return dict(spectra=tables,incident=scattering)


if __name__=="__main__":
    scheduled.study("moments","moment_response",{**f.SOURCES,"audit":sha(scheduled.AREA/"record_audit.py"),
        "speed":sha(scheduled.AREA/"scalar_speed.py"),"forecast":sha(scheduled.AREA/"moment_forecast.md")},trial,reduce)
