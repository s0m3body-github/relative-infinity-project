"""Special-relativistic point delivery, conditional on lab emissions.

This module supplies a point rule. It never boosts the old finite-range force.
"""
from math import sqrt,sin,cos,pi,cosh,atanh,dist
from itertools import product
from . import courier as c
from ..reflector.batch import run, tests

HERE = c.HERE
FILES = c.FILES+[HERE/f for f in ("courier.py","test_delivery.py",
    "custody-protocol.md","custody-push.json","observer-courier.json")]
PARTS = ["tests","geometry"]+[f"flight-{i}" for i in range(40)]
C = 2.
FRAMES = (-1.6,-.8,0.,.8,1.6)
OBSERVER = .5
TAG = 1.+(1.+9/4)/C**2
M = 1/(6*C**2*(cosh(atanh(OBSERVER/C)/2)-1))


def gamma(v):
    return 1/sqrt(1-(v/C)**2)


def boost(t,x,b):
    f = gamma(b)
    return f*(t-b*x/C**2),f*(x-b*t)


def speed(v,b):
    return (v-b)/(1-v*b/C**2)


def four(m,v):
    a = m*gamma(v)
    return (a*C*C,a*v)


def meet(event,u,start,v,b):
    t,x = boost(*event,b)
    t0,x0 = boost(*start,b)
    U,V = speed(u,b),speed(v,b)
    when = (x0-x+U*t-V*t0)/(U-V)
    where = x+U*(when-t)
    if when<t or when<t0 or max(abs(U),abs(V))>=C:
        raise ArithmeticError("causal order")
    return when,where,(when-t0)/gamma(V)


def gate(b,pop):
    v,s = speed(OBSERVER,b),speed(0.,b)
    A,B = four(M,v),four(M,s)
    e,p = A[0]+B[0],A[1]+B[1]
    kinetic = sqrt(e*e-(C*p)**2)-2*M*C**2
    a,t = (s,v) if kinetic<2*pop/3 else (v,s)
    D,E = four(M,a),four(M,t)
    residual = max(abs(D[0]+E[0]-e),abs(D[1]+E[1]-p))
    return speed(t,-b),kinetic,residual


def trial(mode,r,err):
    start = (0.,16.)
    s = c.sample(r,err)
    # This boundary supplies timelike packet origins. Only the local event
    # updates the collector. No future time coordinate enters its rotation.
    signals = []
    for j,k,sign,x in c.layout(mode):
        g = c.G[j-1]
        m = c.ratio(s,g)
        if m>1:
            d = c.delay(s,g)
            signals.append(((10+d,x+d/2),k,sign))
    expected = c.bits(r,mode)
    residual = 0.
    latest = 0.
    flags = []
    for b in FRAMES:
        body = [0.]*len(expected)
        earlier = 0.
        for event,k,sign in signals:
            t,x,clock = meet(event,1.,start,OBSERVER,b)
            lt,lx = boost(t,x,-b)
            predicted = (16.-event[1]+event[0])/(1-OBSERVER)
            if clock<=earlier or lt-event[0]<=0:
                flags.append("receiver order")
            earlier = clock
            latest = max(latest,lt)
            # The input pair is pure, the received pair is real. J=0.
            # The same action and mass leave the crossing on both lines.
            body[k] += (2*pi/9)*sign*(9/4)
            residual = max(residual,abs(lt-predicted),abs(lx-(16+OBSERVER*lt)),
                           abs(clock-lt/gamma(OBSERVER)),abs((lt-event[0])-(lx-event[1])))
        if [int(sin(a)**2>.5) for a in body]!=expected:
            flags.append("record")
        if mode=="short":
            event = (0.,16+OBSERVER*c.terminal(mode))
            t,x,clock = meet(event,0.,start,OBSERVER,b)
            if clock<=earlier:
                flags.append("actuation order")
            v,kinetic,defect = gate(b,sin(body[0])**2)
            residual = max(residual,defect,abs(v-.5*expected[0]),abs(kinetic-1/3),
                           abs(clock-c.terminal(mode)/gamma(OBSERVER)))
    if residual>=1.e-7:
        flags.append("frame")
    return dict(contacts=len(signals),latest=latest,residual=residual,flags=flags)


def geometry():
    out = {}
    for q in c.deadline.SIZES:
        n = len(c.deadline.config(q)[1])
        out[q] = {}
        for d in (1,2,3):
            # Nearest n sites in a positive orthant at pitch 16. Include
            # enough shells for a compact packing example, no routing model.
            side = 1
            while side**d<=n:
                side += 1
            radii = sorted(dist(a,(0,)*d)*16 for a in product(range(2*side),repeat=d) if any(a))
            out[q][d] = dict(n=n,endpoint=radii[n-1],centre_bound=8*(n**(1/d)-1))
    first = boost(10.,0.,1.6)[0]-boost(10.,16.,1.6)[0]
    second = boost(10.,0.,-1.6)[0]-boost(10.,16.,-1.6)[0]
    return dict(axes=out,mass=M,tag=TAG,order=[first,second],
                flags=[] if first>0>second and out[1024][1]["endpoint"]==16*352 else ["space"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_delivery")
    if part=="geometry":
        return geometry()
    summary = {}
    flags = []
    for mode in c.MODES:
        rows = [trial(mode,r,s) for r in range(int(part.split("-")[1]),c.N,40) for s in (-1,0,1)]
        summary[mode] = dict(histories=len(rows),meetings=sum(z["contacts"] for z in rows),
                             last=max(z["latest"] for z in rows),defect=max(z["residual"] for z in rows))
        flags.extend([mode,v["flags"]] for v in rows if v["flags"])
    return dict(result=summary,flags=flags)


def review(rows):
    a = [v["result"] for v in rows.values() if "result" in v]
    modes = {k:dict(histories=sum(z[k]["histories"] for z in a),
                    meetings=sum(z[k]["meetings"] for z in a),last=max(z[k]["last"] for z in a),
                    defect=max(z[k]["defect"] for z in a)) for k in c.MODES}
    return dict(frames=FRAMES,tracks=modes,flags=[] if all(
        z["histories"]==3*c.N for z in modes.values()) else ["incomplete"])


if __name__=="__main__":
    run("observer-delivery",PARTS,FILES,evaluate,review)
