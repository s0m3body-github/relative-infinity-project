"""Compile fixed contact layouts and propagate logical or real physical signals."""
from functools import lru_cache
from math import pi,cos,sin,sqrt
import numpy as np
from numba import njit
from . import selection, residue, tandem, program as p
from ..reflector.batch import run, tests

HERE = p.HERE
FILES = selection.FILES+[HERE/f for f in ("selection.py","selection-test-issued.txt",
    "test_logic.py","logic-protocol.md","logic-push.json","observer-selection.json")]
CHAINS = ((0,36),(127,2130),(310,2840),(352,3072))
PARTS = ["tests","layout"]+[f"gate-{n}" for n in range(8)]+[
    f"{kind}-{i}" for kind in ("advance","decide") for i in range(24)]+[
    f"train-{r}-{k}" for r,_ in CHAINS for k in range(4)]
# Positive wire means C, negative means exchange the two supplying ports.
ZERO,ONE = 1,-1
WIDTH = 27


class Circuit:
    def __init__(self):
        self.depth = [0]*(WIDTH+1)
        self.wires = {}

    def majority(self,a,b,c):
        for v in (a,b,c):
            if (a,b,c).count(v)>1:
                return v
        if -a in (b,c):
            return c if b==-a else b
        if b==-c:
            return a
        z = len(self.depth)
        self.wires[z] = (a,b,c)
        self.depth.append(1+max(self.depth[abs(k)] for k in (a,b,c)))
        return z

    def add(self,a,b,carry=ZERO):
        m = self.majority
        out = []
        for x,y in zip(a,b,strict=True):
            out.append(m(m(-x,y,carry),m(x,-y,carry),m(x,y,-carry)))
            carry = m(x,y,carry)
        return out,carry

    def scale(self,a,k):
        result = [ZERO]*19
        for bit in range(k.bit_length()):
            if (k>>bit)&1:
                result,_ = self.add(result,([ZERO]*bit+a+[ZERO]*19)[:19])
        return result

    def leq(self,a,b):
        return self.add(b,[-k for k in a],ONE)[1]

    def rows(self,out):
        # Trace only required nodes, inserting physical identity gates across gaps.
        prev = sorted(set(map(abs,out))|{1})
        stacks = []
        n = max(self.depth[v] for v in prev)
        for t in range(n,0,-1):
            gs = [self.wires[k] if self.depth[k]==t else (k,ZERO,ONE) for k in prev]
            inputs = sorted({abs(k) for g in gs for k in g}|{1})
            lookup = {v:i+1 for i,v in enumerate(inputs)}
            stacks.append([[lookup[abs(k)]*(1 if k>0 else -1) for k in g] for g in gs])
            prev = inputs
        # The constant wire also uses a fresh prepared receiver.
        first = [abs(k) for k in prev]
        end = sorted(set(map(abs,out))|{1})
        return list(reversed(stacks)),first,[(end.index(abs(k)),k>0) for k in out]


@lru_cache(None)
def network(stop):
    f = Circuit()
    a,b,s = list(range(2,8)),list(range(8,18)),list(range(18,28))
    if stop:
        q,_ = f.add(b+[ZERO],[ZERO]*11,ONE)
        left = f.leq(f.scale(s,25),q+[ZERO]*8)
        right = f.leq(f.scale(q,331),f.scale(s,337))
        out = [f.majority(left,right,ONE)]
    else:
        t,_ = f.add(s+[ZERO],a+[ZERO]*5)
        diff,ge = f.add(t,[-x for x in b]+[ONE])
        m = f.majority
        out = [m(m(ge,u,ZERO),m(-ge,v,ZERO),ONE) for u,v in zip(diff[:10],t)]
    return f.rows(out)


def bits(x,n):
    return [(x>>i)&1 for i in range(n)]


def exhaust(rank,stop):
    # All q independent experiments travel in parallel as q binary columns.
    frac = residue.R[rank]
    a,b = frac.numerator,frac.denominator
    mask = (1<<b)-1
    inp = [0]+[v*mask for v in bits(a,6)+bits(b-1,10)]
    inp += [sum(((s>>k)&1)<<s for s in range(b)) for k in range(10)]
    rows,idx,ports = network(stop)
    values = [inp[k-1] for k in idx]
    def get(x):
        return values[abs(x)-1]^(mask if x<0 else 0)
    for row in rows:
        layer = []
        for x,y,z in row:
            u,v,w = get(x),get(y),get(z)
            layer.append((u&v)|(v&w)|(w&u))
        values = layer
    out = [values[i]^(0 if pos else mask) for i,pos in ports]
    wrong = []
    for s in range(b):
        got = sum(((v>>s)&1)<<i for i,v in enumerate(out))
        goal = residue.hit(s,b) if stop else (s+a)%b
        if got!=goal:
            wrong.append(s)
    return dict(rank=rank,q=b,flags=wrong)


def layout(stop):
    rows,idx,ports = network(stop)
    return dict(layers=len(rows),pairs=2*sum(map(len,rows)),width=max(map(len,rows)),
                return_time=None if stop else 13*len(rows),
                first=idx,port=ports,layer_widths=list(map(len,rows)))


@lru_cache(None)
def flat(stop):
    rows,idx,ports = network(stop)
    return (np.array(idx)-1,np.array([g for row in rows for g in row],dtype=np.int64),
            np.array(list(map(len,rows))),np.array([i for i,pos in ports]),
            np.array([1. if pos else -1. for i,pos in ports]))


@njit
def contacts(inp,idx,gates,widths,ports,senses,noise):
    v = inp[idx]
    count = 0
    worst = 0.
    for width in widths:
        out = np.empty(width)
        for j in range(width):
            angle = -pi/4
            for k in gates[count]:
                angle += pi/8*(v[k-1] if k>0 else -v[-k-1])
            e = .001*(noise if abs(noise)<=1 else 1-2*(count%2))
            mid = 2*sqrt(2.)*cos(2*(angle+e))
            out[j] = cos(2*(-pi/4+pi*mid/8+e))
            worst = max(worst,1-abs(out[j]))
            count += 1
        v = out
    return senses*v[ports],worst


def repeat(rank,n,noise):
    f = residue.R[rank]
    # The first contact is a launched partner with fixed tag actions.
    a,b = f.numerator,f.denominator
    regs = np.ones(WIDTH)
    regs[1:17] = np.cos(2*pi/9*4.5*np.array(bits(a,6)+bits(b-1,10)))
    errors,archive = [],[]
    goal = p.reference(rank)
    worst = 0.
    for i in range(n+1):
        # STOP is a separate possible experiment. Intermediate real readings
        # never control the next contact. The audit alone checks their signs.
        y,err = contacts(regs,*flat(True),noise)
        worst = max(worst,err)
        if int(y[0]<0)!=goal[i]:
            errors.append(i)
        if i==n:
            break
        next_c,err = contacts(regs,*flat(False),noise)
        worst = max(worst,err)
        # Exact complete swaps through an empty return pair per bit.
        if i<4:
            archive.append(regs[17:].tolist())
        regs[17:] = next_c
    return dict(r=rank,n=n,mode=noise,worst=worst,old=archive,wrong=errors,
                flags=errors if worst<=.001 else ["drift"])


def contraction():
    y = 2*sqrt(2)*(3*pi*.001/4+.002)
    return dict(temporary=y,new=.5*(pi*y/4+.002)**2)


def crossing(n):
    # Truth-table input at rest. The moving intermediate delivers to a
    # fresh stationary mode, whose population acts on a moving mass.
    v = 8/9
    q = np.array(bits(n,3))
    x = np.array([0.,0.,0.,-4.,4.,22.])
    mass = np.array([1.,1.,1.,1.,4/3,4/3])
    mom = np.array([0.,0.,0.,v,0.,-4/3])
    z = np.zeros((6,4),complex)
    z[np.arange(3),q] = 1.
    z[3,:2] = sqrt(sqrt(2)), -sqrt(sqrt(2))
    z[4,:2] = sqrt(.5),-sqrt(.5)
    e = np.array([(0,i,3,0) for i in range(3)]+[(0,3,4,0),(3,4,5,0)],dtype=np.int64)
    state = (x,mom,mass,z,e)
    times = np.array([6,12,23,26])
    y = tandem.direct(state,times)
    before = tandem.budget(np.column_stack((x,mom,z)),mass,e)
    costs = np.max(abs(np.array([tandem.budget(t,mass,e)-before for t in y])),axis=0)
    high = int(sum(q)>=2)
    mid = float(abs(y[0,3,2])**2-abs(y[0,3,3])**2)
    prob = float(abs(y[1,4,3])**2)
    speed = float(y[-1,4,1].real/mass[4])
    good = (abs(mid-2+4*high)<1.e-6 and abs(prob-high)<1.e-6 and
            abs(speed+high)<1.e-5 and costs[0]<2.e-5 and max(costs[1:])<1.e-8)
    return dict(input=n,mid=mid,output=prob,speed=speed,errors=costs.tolist(),flags=[] if good else ["gate"])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_logic",__package__+".test_selection")
    if part=="layout":
        return dict(advance=layout(False),stop=layout(True),error=contraction(),flags=[])
    if part.startswith("gate"):
        return crossing(int(part.split("-")[1]))
    if part.startswith("train"):
        _,r,k = part.split("-")
        return repeat(int(r),dict(CHAINS)[int(r)],(0,1,-1,2)[int(k)])
    mode,i = part.split("-")
    data = [exhaust(r,mode=="decide") for r in range(int(i),p.N,24)]
    return dict(q=sum(d["q"] for d in data),flags=[d for d in data if d["flags"]])


def review(rows):
    a = [z for r,z in rows.items() if r.startswith("train")]
    totals = [sum(z["q"] for r,z in rows.items() if r.startswith(k)) for k in ("decide","advance")]
    return dict(states=totals,experiments=len(a),maximum=max(x["worst"] for x in a),
                flags=[] if totals==[241169,241169] else ["coverage"])


if __name__=="__main__":
    run("observer-logic",PARTS,FILES,evaluate,review)
