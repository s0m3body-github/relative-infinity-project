"""One-time physical selection, precision failures, and interrupted aliases."""
from math import sin,cos,pi,sqrt,asin
import numpy as np
from . import residue, renew, cut, courier as c, program as p, tandem
from ..reflector.batch import run, tests

HERE = p.HERE
FILES = renew.FILES+residue.FILES+[HERE/f for f in ("renew.py","residue.py","test_selection.py",
    "selection-protocol.md","selection-push.json","observer-residue.json","observer-renew.json")]
PSEL = cos(p.ALPHA/4)**2
ALPHA = pi/9
CUT = cos(ALPHA*(.25-.1*cos(pi*p.MID/180)))**2
M = 8*CUT/3
CASES = [(127,2130,x) for x in (0,-1,-4)]+[(310,2840,x) for x in (0,1,4)]
PARTS = ["tests","adverse","reuse"]+[f"rows-{i}" for i in range(48)]+[
    f"depth-{t}-{n}" for t,d in zip(renew.DELAYS,renew.DEPTH) for n in range(d+1)]+[
    f"shift-{i}" for i in range(len(CASES))]+[f"world-{i}-{n}" for i in (0,127,310,352) for n in (0,1,18)]


def phase(stored):
    return pi/2-p.ALPHA*(9-p.ORIENT@stored)


def match(r,x):
    bits = p.ORIENT[r].astype(float)
    bits[5] *= x
    return np.flatnonzero(np.sin(phase(bits))**2>PSEL)


def tag(w):
    return -9*asin(2*asin(2*w/9)/pi)/(2*pi)


def signal(w):
    gain = cos(2*(pi/4+pi*tag(w)/9))
    return cos(2*(-pi/4+pi*gain/4))


def adverse():
    a,b = np.argwhere((9-p.ORIENT@p.ORIENT.T)==14)[0]
    patterns = []
    for err in (.24,.26):
        z = p.ORIENT[a].astype(float)
        z[z!=p.ORIENT[b]] *= 1-err/7
        patterns.append(np.flatnonzero(np.sin(phase(z))**2>PSEL).tolist())
    return dict(pair=[int(a),int(b)],patterns=patterns,tie="no separated bit at .25",
                flags=[] if patterns[0]==[a] and b in patterns[1] else ["seven"])


def predictor(r):
    # Supply all tags. Only freely arriving partners can contribute downstream.
    contacts = np.sin(phase(p.ORIENT[r]))**2>PSEL
    theta = pi/4
    for hit,w in zip(contacts,c.GS):
        if hit:
            theta += pi*tag(float(w))/9
    x = cos(2*theta)
    w_pair = cos(2*(-pi/4+pi*x/4))
    a,b = sqrt(.1)*cos(pi/90),-sqrt(.1)*sin(pi/90)
    q,v = cos(pi*w_pair/4),sin(pi*w_pair/4)
    prob = []
    for _ in range(p.H+1):
        prob.append(cos(ALPHA*(.25-a*a+b*b))**2)
        a,b = a*q-b*v,b*q+a*v
    y = np.array(prob)
    goal = p.reference(r)
    margin = (y-CUT)*(2*goal-1)
    n = int(np.argmin(margin))
    i = np.flatnonzero(contacts)
    return dict(r=r,selected=i.tolist(),min=float(margin[n]),n=n,
                drift=abs(w_pair-2*float(c.GS[r])/9),wrong=int(((y>CUT)!=goal).sum()),
                flags=[] if i.tolist()==[r] and margin[n]>0 else ["prediction"])


def bodies():
    # Build initial data at t=1 after computation of the rotations at t=0.
    x,v,m,z,e = [],[],[],[],[]
    def add(pos,speed,mass,first=(0.,0.),second=(0.,0.)):
        x.append(pos)
        v.append(speed)
        m.append(mass)
        z.append([*first,*second])
        return len(x)-1
    def solve(times):
        mass = np.array(m,dtype=float)
        a = (np.array(x,dtype=float),np.array(v)*mass,mass,np.array(z,complex),np.array(e,dtype=np.int64))
        f = tandem.direct(a,np.array(times)-1.)
        initial = tandem.budget(np.column_stack((a[0],a[1],a[3])),mass,a[4])
        diff = np.max(abs(np.array([tandem.budget(t,mass,a[4])-initial for t in f])),axis=0)
        return f,mass,diff.tolist()
    return add,e,solve


def terminal(add,e,centre,t,mass):
    receiver = add(centre-10,0,mass,second=(sqrt(4.5),0))
    target = add(centre-64,0,4/3,second=(1.,0.))
    driver = add(centre+35+t,-1,4/3)
    e.extend([(0,receiver,target,2),(3,target,driver,2)])
    return receiver,target


def world(r,n,repeat=False):
    # A separated branch from the selected input. No instructions during flight.
    add,e,solve = bodies()
    w = float(c.GS[r])
    held = p.ORIENT[r].astype(float)
    if r==352:
        held[5] *= renew.given(100)
    rotations = phase(held)
    surviving = np.flatnonzero(np.sin(rotations)**2>PSEL)
    mem = add(-64,0,1,(sqrt(.5),sqrt(.5)))
    counter = add(-76,0,1,(sqrt(.1)*cos(pi/90),-sqrt(.1)*sin(pi/90)))
    for j in surviving:
        a = rotations[j]
        launch = add(-1,-1,8*PSEL/3,(cos(a),sin(a)))
        transfer = add(-10,0,8*PSEL/3,(0.,sqrt(-tag(float(c.GS[j])))))
        e.extend([(3,launch,transfer,0),(0,transfer,mem,0)])
    for i in range(n):
        carrier = add(-64+(96+36*i-1)*4/9,-4/9,1,(sqrt(.5),-sqrt(.5)))
        e.extend([(0,mem,carrier,0),(0,carrier,counter,0)])
    queries = [0,1,18,35] if repeat else [n]
    output = []
    for count in queries:
        t = 96+36*count
        base = pi/2-ALPHA/4
        scan = add(-76+t-1,-1,M,(cos(base),sin(base)))
        relay,target = terminal(add,e,-76,t,M)
        e.extend([(0,counter,scan,0),(3,scan,relay,0)])
        output.append((target,t))
    f,mass,budget = solve(sorted(t+k for _,t in output for k in (115,130)))
    want = p.reference(r)[queries]
    got = [(f[-1,j,1].real/mass[j]) for j,t in output]
    actual = [abs(y[mem,2])**2-abs(y[mem,3])**2 for y in f]
    ok = max(abs(np.array(got)+want))<1.e-5 and budget[0]<2.e-5 and max(budget[1:])<1.e-8
    return dict(r=r,n=n,counts=queries,velocities=got,expected=want.tolist(),budget=budget,
                gain_drift=float(max(abs(x-2*asin(2*w/9)/pi) for x in actual)),
                flags=[] if ok and surviving.tolist()==[r] else ["integrated"])


def shift(r,n,delta):
    w = float(c.GS[r])+delta/1.e8
    q = signal(w)
    phi = -pi/90
    for _ in range(n):
        phi += q*pi/4
    x = pi/2-ALPHA*(.25-.1*cos(2*phi))
    add,e,solve = bodies()
    probe = add(-1,-1,M,(cos(x),sin(x)))
    tag_id,target = terminal(add,e,0,0,M)
    e.append((3,probe,tag_id,0))
    y,m,budget = solve([115,130])
    v = (y[:,target,1].real/m[target]).tolist()
    a = (20*n*w+176)%360-180
    margin = sin(x)**2-CUT
    expected = int(abs(a)<p.MID)
    ok = (expected==int(margin>0) and max(abs(z+expected) for z in v)<1.e-5 and
          (r!=127 or expected==int(delta!=-4)) and budget[0]<2.e-5 and max(budget[1:])<1.e-8)
    return dict(r=r,n=n,delta=delta,angle=a,margin=margin,speed=v,budget=budget,
                flags=[] if ok else ["analog"])


def depth(t,n):
    l,h = renew.certify(t)["errors"][n]
    a,b = l*cut.Z//renew.U,renew.up(h*cut.Z,renew.U)
    threshold = cut.offset(1041074,100000)
    stored = p.ORIENT[-1].astype(float)
    stored[5] *= 1-(a+b)/(2*cut.Z)
    states = p.advance(p.H)
    angles = p.read(stored,states)
    goal = p.reference(352)
    wrong = np.flatnonzero(p.target(np.sin(angles)**2)!=goal)
    active,guard = [],cut.Z
    for i,orbit in enumerate(p.ORIENT):
        base = int(9-orbit@p.ORIENT[-1])*cut.Z+cut.position(i,2478)
        f = int(orbit[5]*p.ORIENT[-1,5])
        x = abs((base+f*a+cut.PERIOD//2)%cut.PERIOD-cut.PERIOD//2)
        guard = min(guard,abs(x-threshold)-4-b+a)
        if x<threshold:
            active.append(i)
    ok = guard>cut.GUARD
    coupled = None
    if len(active)>1:
        add,e,solve = bodies()
        target = add(-64,0,4/3,second=(1.,0.))
        incoming = add(35,-1,4/3)
        e.append((3,target,incoming,2))
        for i in active:
            theta = angles[i,2478]
            probe = add(-1,-1,p.MASS,(cos(theta),sin(theta)))
            partner = add(-10,0,p.MASS,second=(sqrt(4.5),0))
            e.extend([(3,probe,partner,0),(0,partner,target,2)])
        y,m,budget = solve([92,115,130])
        speed = (y[1:,target,1].real/m[target]).tolist()
        ok = ok and budget[0]<2.e-5 and max(budget[1:])<1.e-8 and max(abs(v+len(active)%2) for v in speed)<1.e-5
        coupled = dict(velocity=speed,budget=budget)
    return dict(t=t,n=n,active=active,margin=guard,wrong=len(wrong),
                coupled=coupled,flags=[] if ok else ["ambiguous"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_selection")
    if part=="adverse":
        return adverse()
    if part=="reuse":
        return world(352,35,True)
    if part.startswith("rows-"):
        a = [predictor(r) for r in range(int(part.split("-")[1]),p.N,48)]
        return dict(data=a,flags=[v["r"] for v in a if v["flags"]])
    if part.startswith("shift-"):
        return shift(*CASES[int(part.split("-")[1])])
    if part.startswith("world-"):
        return world(*map(int,part.split("-")[1:]))
    return depth(*map(int,part.split("-")[1:]))


def review(rows):
    a = [z for r in rows.values() for z in r.get("data",[])]
    x = [r for k,r in rows.items() if k.startswith("depth-")]
    return dict(trials=len(a)*(p.H+1),errors=sum(z["wrong"] for z in a),
                tight=min(a,key=lambda z:z["min"]),depths=[dict(t=t,
                challenge=min(z["n"] for z in x if z["t"]==t and len(z["active"])%2),
                all_stops=min(z["n"] for z in x if z["t"]==t and not z["wrong"]))
                for t in renew.DELAYS],flags=[] if len(a)==p.N else ["coverage"])


if __name__=="__main__":
    run("observer-selection",PARTS,FILES,evaluate,review)
