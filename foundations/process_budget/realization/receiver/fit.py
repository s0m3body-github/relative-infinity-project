"""Integer effects and price matrices. All lower bounds apply to the untruncated source."""
from functools import lru_cache
from itertools import combinations
from math import comb,pi
import json
from pathlib import Path
import numpy as np
from flint import arb, acb
from .. import certificate as c
from ..counting import PATTERNS as F

HERE = Path(__file__).parent
UNIT = 10**13


def centres(old=False):
    return np.arange(104,121,4 if old else 1)*pi/128


@lru_cache(None)
def tables(old=False):
    y = json.loads((HERE/"design.json").read_text())
    issued = json.loads((HERE.parent/"propagation.json").read_text())["trials"]
    def read(m,k):
        if k%4==0:
            return issued[f"fourth-{m}-{k//4}"]["snapshots"][-1]["right"]
        return y[f"{m}-{k}"]
    return [[arb(str(a)) for k in range(104,121,4 if old else 1) for a in read(m,k)] for m in (60,90)]


@lru_cache(None)
def spin(n,dim,old=False):
    if not 1<=dim<=n+1:
        raise ValueError("Invalid source truncation")
    z = [acb(0,arb.pi()*(t-112)/128).exp() for t in range(104,121,4 if old else 1)]
    return [[arb(comb(n,k)).sqrt()*((2+w)/3)**(n-k)*(arb(2).sqrt()*(w-1)/3)**k
             for w in z] for k in range(dim)]


def unpack(v,d,scale=UNIT):
    if len(v)!=d*d or any(type(a) is not int for a in v):
        raise ValueError("Hermitian shape")
    a = [[acb(v[i] if i==j else 0)/scale for j in range(d)] for i in range(d)]
    for k,(i,j) in enumerate(combinations(range(d),2)):
        a[i][j] = acb(v[d+2*k],v[d+2*k+1])/scale
        a[j][i] = a[i][j].conjugate()
    return a


def pack(a):
    d = len(a)
    return [int(round(float(t)*UNIT)) for t in [a[j,j].real for j in range(d)]+
            [x for i,j in combinations(range(d),2) for x in (a[i,j].real,a[i,j].imag)]]


def error(read,old=False):
    diffs = [abs(a-b) for y in tables(old) for a,b in zip(read,y,strict=True)]
    if not all(d<arb(".01") for d in diffs):
        raise ArithmeticError("Missed bound")
    return max(map(float,diffs))


def support(d,price,old=False):
    y = tables(old)
    if len(d)!=len(y[0]) or not all(type(v) is int for v in d):
        raise ValueError("Weights")
    goal = sum(max((w*t).lower() for t in col) for w,col in zip(d,zip(*y),strict=True))/UNIT
    norm = arb(sum(map(abs,d)))/UNIT
    if not norm>0 or not goal-price>arb(".01")*norm:
        raise ArithmeticError("Insufficient separation")
    return float((goal-price)/norm)


def upper(n,r,m,raw,old=False):
    x = spin(n,m,old)
    idx = range(m)
    if len(raw)!=5:
        raise ValueError("Positions")
    effects = [unpack(v,m) for v in raw]
    other = [[acb(int(i==j))-sum(a[i][j] for a in effects) for j in idx] for i in idx]
    for e in effects+[other]:
        c.pivots(e)
    probs = [[sum(z[i].conjugate()*e[i][j]*z[j] for i in idx for j in idx).real
              for e in effects] for z in zip(*x)]
    return error([sum(p*f[j] for p,f in zip(row,F))/r for row in probs for j in range(4)],old)


def lower(n,r,m,d,h,old=False):
    x = spin(n,m,old)
    idx = range(m)
    a = unpack(h,m)
    c.pivots(a)
    for f in F:
        t = [arb(sum(u*v for u,v in zip(f,d[i:i+4])))/(UNIT*r) for i in range(0,len(d),4)]
        c.pivots([[a[i][j]-sum(u*v*w.conjugate() for u,v,w in zip(t,x[i],x[j],strict=True))
                   for j in idx] for i in idx])
    # Each window is a contraction. Removing the tail changes a mean by at most
    # twice the discarded vector norm. Use each phase's own loss.
    price = sum(a[i][i].real for i in idx)
    for k,z in enumerate(zip(*x)):
        tail = max(arb(0),(1-sum((v*v.conjugate()).real for v in z)).upper())
        price += 2*tail.sqrt()*sum(map(abs,d[4*k:4*k+4]))/UNIT
    return support(d,price,old)


@lru_cache(None)
def port(n,angle):
    ps = [(1+2*arb(2).sqrt()/3*((k-angle)*arb.pi()/128).sin())/2 for k in range(104,121)]
    return [[comb(n,j)*p**j*(1-p)**(n-j) for j in range(n+1)] for p in ps]


def count_upper(n,r,a,kernel):
    if len(kernel)!=n+1 or any(len(row)!=5 or sum(row)>UNIT or
            any(type(v) is not int or v<0 for v in row) for row in kernel):
        raise ValueError("Bad kernel")
    out = []
    for row in port(n,a):
        weights = [sum(w*p for w,p in zip(col,row))/(UNIT*r) for col in zip(*kernel)]
        out.extend(sum(w*f[j] for w,f in zip(weights,F)) for j in range(4))
    return error(out)


def count_lower(n,r,a,d):
    price = arb(0)
    for probs in zip(*port(n,a)):
        w = [sum(p*t for p,t in zip(probs,d[j::4],strict=True)) for j in range(4)]
        price += max([arb(0)]+[(sum(q*b for q,b in zip(w,f))/(UNIT*r)).upper() for f in F])
    return support(d,price)


def collective(n,r,m,old=False):
    from cvxopt import solvers,matrix
    solvers.options.update(show_progress=False,maxiters=120,abstol=1e-9,reltol=1e-9,
                           feastol=1e-9,refinement=2)
    y = np.array(tables(old),float)
    x = np.array(spin(n,m,old),complex)
    b = m*m
    basis = np.array([unpack(v,m,1) for v in np.eye(b,dtype=int).tolist()],complex)
    reads = np.array([(x.conj().T@z@x).diagonal().real for z in basis]).T
    out = np.hstack([np.kron(reads,np.array([a]).T/r) for a in F])
    gl = np.c_[np.vstack([out,-out]),-np.ones(2*out.shape[0])]
    hl = np.r_[y.min(axis=0),-y.max(axis=0)]
    cols = np.array([np.block([[v.real,-v.imag],[v.imag,v.real]]).flatten("F") for v in basis]).T
    blocks = []
    for j in range(5):
        z = np.zeros((4*b,5*b+1))
        z[:,b*j:b*(j+1)] = cols
        blocks.append(z)
    ans = solvers.sdp(matrix(np.r_[np.zeros(5*b),1.]),matrix(gl),matrix(hl),
                      [matrix(-v) for v in blocks]+[matrix(sum(blocks))],
                      [matrix(np.zeros((2*m,2*m))) for _ in F]+[matrix(np.eye(2*m))])
    data = dict(n=n,m=m,status=ans["status"],estimate=ans["primal objective"])
    if ans["x"] is None or ans["zs"] is None:
        return data
    effects = np.einsum("ij,jkl->ikl",np.array(ans["x"]).ravel()[:-1].reshape(5,b),basis)
    for w in (1e-6,1e-5,1e-7):
        raw = [pack((1-w)*a+np.eye(m)*w/6) for a in effects]
        try:
            data["upper"] = upper(n,r,m,raw,old)
            data["raw"] = raw
            return data
        except ArithmeticError:
            pass
    z = np.array(ans["zl"]).ravel().reshape(2,-1)
    d = [round(u*UNIT) for u in z[1]-z[0]]
    a = np.array(ans["zs"][-1])
    h = a[:m,:m]+a[m:,m:]+1j*(a[m:,:m]-a[:m,m:])
    for w in (1e-8,1e-7,1e-6):
        h0 = pack(h+w*np.eye(m))
        try:
            data["lower"] = lower(n,r,m,d,h0,old)
            data.update(d=d,h=h0)
            break
        except ArithmeticError:
            pass
    return data


def counting(n,r,a):
    from scipy.optimize import linprog
    from scipy.sparse import eye, kron, vstack, hstack
    y = np.array(tables(),float)
    u = kron(np.array(port(n,a),float),np.array(F,float).T/r)
    v = kron(eye(n+1),np.ones((1,5)))
    box = hstack([vstack([u,-u,v]),np.r_[-np.ones(136),np.zeros(n+1)][:,None]])
    rhs = np.r_[y.min(axis=0),-y.max(axis=0),np.ones(n+1)]
    opt = linprog(np.r_[np.zeros(5*(n+1)),1.],A_ub=box,b_ub=rhs,method="highs",
                  options={"primal_feasibility_tolerance":1e-10,"dual_feasibility_tolerance":1e-10})
    if not opt.success:
        return dict(n=n,status=opt.message)
    data = dict(n=n,status=opt.message,estimate=float(opt.fun))
    kernel = []
    for row in opt.x[:-1].reshape(n+1,5):
        z = [max(0,int(u*UNIT)) for u in row]
        if sum(z)>UNIT:
            z[int(np.argmax(z))] -= sum(z)-UNIT
        kernel.append(z)
    dual = opt.ineqlin.marginals[:136].reshape(2,-1)
    d = [round(u*UNIT) for u in dual[0]-dual[1]]
    try:
        data.update(upper=count_upper(n,r,a,kernel),kernel=kernel)
    except ArithmeticError:
        try:
            data.update(lower=count_lower(n,r,a,d),d=d)
        except ArithmeticError:
            pass
    return data


def verify(row):
    lo,hi = row["lo"],row["hi"]
    n,r,a = row["n"],row["sides"],row["angle"]
    if r not in (1,2) or lo["n"]!=n-1 or hi["n"]!=n:
        raise ValueError("Boundary")
    if row["kind"]=="collective":
        return [n,upper(n,r,hi["m"],hi["raw"],row["old"]),
                lower(n-1,r,lo["m"],lo["d"],lo["h"],row["old"])]
    if row["kind"]!="count" or a not in (0,-16) or row["old"]:
        raise ValueError("Invalid fit")
    return [n,count_upper(n,r,a,hi["kernel"]),count_lower(n-1,r,a,lo["d"])]


def search(r,kind,angle,old=False):
    history = []
    def attempt(n):
        for m in ((6,8,10) if kind=="collective" else (0,)):
            row = collective(n,r,m,old) if m else counting(n,r,angle)
            history.append({k:v for k,v in row.items() if k not in ("raw","kernel","h","d")})
            if "upper" in row or "lower" in row:
                break
        return row
    if kind=="collective":
        start,end = (17 if r==1 else 34),128
    else:
        start,end = (33 if r==1 else (47 if angle else 48)),256
    lo = hi = None
    for n in (start-1,start,start+1,start+4,end):
        z = attempt(n)
        if "upper" in z:
            hi=z
            break
        if "lower" in z:
            lo=z
    if hi and lo:
        while hi["n"]-lo["n"]>1:
            v = attempt((hi["n"]+lo["n"])//2)
            if "upper" in v:
                hi = v
            elif "lower" in v:
                lo = v
            else:
                break
    row = dict(kind=kind,sides=r,angle=angle,old=old,history=history,lo=lo,hi=hi)
    if lo and hi and lo["n"]+1==hi["n"]:
        row.update(n=hi["n"],flags=[])
        row["verified"] = verify(row)
    else:
        row["flags"] = ["unresolved"]
    return row


if __name__=="__main__":
    data = json.loads((HERE/"fits.json").read_text())["results"]
    for k in ("joint-1","joint-2","count-1-0","count-1-16","count-2-0","count-2-16"):
        print(k,verify(data[k]))
