"""An autonomous local recorder, a two-lane moving reader and two mechanical decisions."""
from math import cos, sin, sqrt, pi
from fractions import Fraction as F
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp
from . import snapshot as s, deadline, tandem
from ..reflector.batch import run, tests

HERE = s.HERE
FILES = deadline.FILES+tandem.FILES+[HERE/f for f in ("tandem.py","deadline.py",
    "snapshot.py","calibration/check.py","calibration/witnesses.json","test_capture.py",
    "capture-protocol.md","capture-push.json","observer-snapshot.json")]
CUTS = (.545,.260)
SAMPLES = s.SAMPLES
STATIONS = (173,174)
WIDTH = 1./16
TIMES = np.array([-10.,-6.,0.,8.,9.935,9.97,10.,10.03,10.065,10.5,12.,14.,16.,17.,
                  26.,32.,34.,36.,41.,42.,50.,56.,60.,62.,64.])
MODES = ("full","plain","off","late","lead","lag","phaseplus","phaseminus")
PARTS = ["tests","guard"]+[f"{mode}-{i}" for mode in MODES for i in range(3)]+[
    f"corner-{i}-{r}-{k}" for i in range(3) for r in (-1,1) for k in range(16)]


def guard():
    # Bound readings on both sides from the actual endpoints, independent of flight integration.
    rows = []
    for k,bias in zip(STATIONS,(F(545,1000),F(26,100))):
        g = s.actual(k)
        low = s.read(g,s.W[k-1]+s.E,10)[1]
        high = s.read(g,s.W[k]-s.E,10)[0]
        safety = min(bias-F(low,s.Z),F(high,s.Z)-bias)-F(1,10)-F(28,100)*(F(1,16)+F(2,1000))
        rows.append(dict(station=k,low=low,high=high,margin=str(safety)))
    ok = all(F(z["margin"])>0 for z in rows)
    return dict(rows=rows,scale=s.Z,safe=ok,flags=[] if ok else ["alignment"])


def prepare(sample,bias,shift,phase,full):
    # Rows 0,1 are the courier and its spare. Rows 2,3 and 4,5 are target/driver.
    # Rows 6,7 store internal clocks and spare pairs. Row 8 is the sole writer.
    stations = list(range(1,353)) if full else list(STATIONS)
    n = 9+2*len(stations)
    m = np.ones(n)
    y = np.zeros((n,6),complex)
    e = []
    probes = []
    y[0,:2],y[1,:2] = [-54,2],[16,1]
    y[8,:3] = [-14,1,sqrt(float(sample))]
    for j,k in enumerate(stations):
        i = 9+2*j
        probes.append(i)
        speed = deadline.speed(s.actual(k))
        y[i,2] = 1.
        y[i+1,:2] = [-1-10*speed,speed]
        e.extend([(1,i,8,0),(3,i,i+1,0)])
    for lane,k in enumerate(STATIONS):
        i = probes[stations.index(k)]
        target,timer = 2+2*lane,6+lane
        x,t = 40+4*lane,44+2*lane
        m[target:target+2] = 4./3
        y[target,0] = x
        y[target+1,:2] = [x+t+10,-4./3]
        y[timer,:2] = [-10+shift[lane],1.]
        a = pi/4+1.5*(CUTS[lane]+bias[lane])
        y[i,4:] = cos(a),sin(a)*np.exp(1j*phase)
        y[timer,4:] = -cos(a),-sin(a)
        col = 2+2*lane
        y[0,col:col+2] = sqrt(.5),-sqrt(.5)
        y[1,col:col+2] = -y[0,col:col+2]
        y[target,col:col+2] = sqrt(.5)
        e.extend([(0,0,target,col-2),(3,target,target+1,col-2),(4,1,0,col-2)])
    return y,m,np.array(e,dtype=np.int64),np.array([6,7]),np.array(probes)


@njit
def pulse(x,h):
    if abs(x)>=h:
        return 0.,0.
    return (.5+.5*cos(pi*x/h))/h,-pi*sin(pi*x/h)/(2*h*h)


@njit
def derivative(t,state,m,common,loading,clocks,when,strength):
    y = state.reshape((len(m),6))
    f = tandem.equations(t,state,m,common,loading).reshape((len(m),6))
    for lane in range(2):
        j = clocks[lane]
        i = (353 if len(m)>13 else 9)+2*lane
        a,b = y[i,4],y[i,5]
        spin = 2*(np.conj(a)*b).imag
        clock = y[j,0].real
        w,dw = pulse(clock-when,WIDTH)
        speed = y[i,1].real-strength*w*spin
        f[i,0] = speed
        f[j,1] += strength*dw*spin*speed
        f[i,4] += strength*w*speed*b
        f[i,5] -= strength*w*speed*a
        # The courier reads the difference. Its receiving spin gives all reciprocal terms.
        u = 2+2*lane
        w,dw = pulse((y[i,0]-y[0,0]).real,1.)
        st = 2*(np.conj(y[0,u])*y[0,u+1]).imag
        diff = abs(a)**2-abs(b)**2
        k = pi*w/9
        f[i,4] -= 1j*k*st*a
        f[i,5] += 1j*k*st*b
        f[0,u] -= k*diff*y[0,u+1]
        f[0,u+1] += k*diff*y[0,u]
        f[i,1] -= pi/9*dw*st*diff
        f[0,1] += pi/9*dw*st*diff
        # H = pi W Im(conj(blank) . record). Blank starts at negative ready state.
        w,dw = pulse(clock-34.,1.)
        for u in range(4,6):
            f[j,1] -= pi*dw*(np.conj(y[j,u])*y[i,u]).imag
            f[j,u] += pi*w*y[i,u]/2
            f[i,u] -= pi*w*y[j,u]/2
    return f.ravel()


def budget(y,m,e,clocks,when,strength):
    # Clock coordinates are internal. Their momenta are not translation charges.
    value = tandem.budget(y,m,e)
    value[1] -= np.sum(y[clocks,1].real)
    for lane,j in enumerate(clocks):
        i = (353 if len(m)>13 else 9)+2*lane
        clock = y[j,0].real
        w = pulse(clock-when,WIDTH)[0]
        spin = 2*(np.conj(y[i,4])*y[i,5]).imag
        p = y[i,1].real
        value[0] += .5*((p-strength*w*spin)**2-p*p)
        k = 2+2*lane
        st = 2*(np.conj(y[0,k])*y[0,k+1]).imag
        value[0] += pi/9*pulse((y[i,0]-y[0,0]).real,1.)[0]*st*(abs(y[i,4])**2-abs(y[i,5])**2)
        value[0] += pi*pulse(clock-34.,1.)[0]*np.vdot(y[j,4:],y[i,4:]).imag
    return value


def trial(i,mode,side,k,h):
    full = mode=="full"
    phase = dict(phaseplus=.001,phaseminus=-.001).get(mode,0.)
    when = dict(late=16.,lead=9.,lag=11.).get(mode,10.)
    strength = 0. if mode=="off" else 1.5
    noise = [1-2*((k>>j)&1) for j in range(4)] if mode=="corner" else [0]*4
    shift = np.array(noise[2:])*.002
    sample = s.W[172+i]+side*s.E if mode=="corner" else SAMPLES[i]
    start,m,e,c,pr = prepare(sample,np.array(noise[:2])*.1,shift,phase,full)
    data = (m,e[e[:,0]!=1],e[e[:,0]==1],c,when,strength)
    sol = solve_ivp(derivative,(-10.,64.),start.ravel(),args=data,t_eval=TIMES,
                    method="DOP853",max_step=h,atol=2.e-15,rtol=3.e-13)
    if not sol.success:
        return dict(ok=False,failure=sol.message,step=h)
    y = sol.y.T.reshape((len(TIMES),len(m),6))
    def at(t):
        return y[np.searchsorted(TIMES,t)]
    watch = pr[172:174] if full else pr
    values = np.array([budget(f,m,e,c,when,strength) for f in y])
    residual = np.max(abs(values-values[0]),axis=0)
    goal = np.array(s.words(i+172))
    record = at(17)[watch,4:]
    signs = abs(record[:,0])**2-abs(record[:,1])**2
    cargo = at(32)[0,2:].reshape((2,2))
    tpop = np.array([abs(at(41)[2,3])**2,abs(at(41)[4,5])**2])
    target = np.array([at(t)[[2,4],1].real*3/4 for t in (56,64)])
    word = (abs(target[-1])>.5).astype(int).tolist()
    dready = float(np.max(abs(at(64)[watch,4:]+start[c,4:])))
    dexport = float(np.max(abs(at(64)[c,4:]-record)))
    dblank = float(np.max(abs(at(64)[0,2:]-start[0,2:])))
    dcarry = float(np.max(abs(at(64)[1,2:]-cargo.ravel())))
    reset = max(dready,dexport,dblank,dcarry)
    tick = float(np.max(abs(at(64)[c,0].real-64-shift)))
    v14 = at(14)[pr,1].real
    ids = list(range(1,353)) if full else list(STATIONS)
    final = np.array([start[r+1,1].real*int(sample>s.actual(j)) for j,r in zip(ids,pr)])
    # Only the three fixed witnesses are guaranteed separated at time 14.
    moment = np.max(abs(at(64)[pr,1].real-final))
    late = np.max(abs(v14-final))
    unsigned = float(min(abs(tpop-.5)))
    sign = float(min((tpop-.5)*(2*goal-1)))
    audit = {t:[float(x) for x in at(t)[watch,1].real] for t in (10,12,14,16,32)}
    correct = bool(np.max(abs(target+goal))<1.e-5 and sign>0)
    conserved = bool(residual[0]<2.e-5 and np.max(residual[1:])<1.e-8)
    good = bool(conserved and unsigned>1.e-7 and max(abs(target[-1]+word))<1.e-5)
    if mode in ("full","plain","corner"):
        good &= bool(correct and reset<1.e-7 and tick<1.e-7 and moment<1.e-5
                     and (mode=="corner" or late<1.e-5))
    return dict(ok=good,step=h,n=len(m),evaluations=sol.nfev,budget=values[0].tolist(),
                residual=residual.tolist(),sample=str(sample),correct=correct,word=word,
                speed=target.tolist(),record=signs.tolist(),courier=(abs(cargo[:,1])**2).tolist(),
                load=tpop.tolist(),margin=sign,reset=[dready,dexport,dblank,dcarry],
                clock=tick,at14=float(late),final=float(moment),snapshots=audit,
                positions=at(14)[watch,0].real.tolist(),at64=at(64)[watch,1].real.tolist(),
                bank14=v14.tolist() if full else [])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_capture")
    if part=="guard":
        return guard()
    mode,i,*args = part.replace("--","-m").split("-")
    side,k = [int(x.replace("m","-")) for x in args] if args else (0,0)
    levels = []
    for step in (.06,.025,.01):
        levels.append(trial(int(i),mode,side,k,step))
        if len(levels)>1 and levels[-1]["ok"]:
            break
    return dict(levels=levels,flags=[] if levels[-1]["ok"] else [part])


def review(rows):
    a = {k:v["levels"][-1] for k,v in rows.items() if "levels" in v}
    if any("failure" in v for v in a.values()):
        return dict(flags=["integration"])
    groups = {g:[a[f"{g}-{i}"]["word"] for i in range(3)] for g in MODES}
    safe = [v for k,v in a.items() if k.startswith(("corner-","plain-","full-"))]
    coarse = [k for k,v in rows.items() if "levels" in v and not v["levels"][0]["ok"]]
    return dict(groups=groups,corner=sum(k.startswith("corner-") for k in a),
                rejected=coarse,margin=min(v["margin"] for v in safe),
                residual=np.max([v["residual"] for v in safe],axis=0).tolist(),
                reset=max(max(v["reset"]) for v in safe),
                fixed_gap=float(np.ptp([a[f"full-{i}"]["bank14"] for i in range(3)],axis=0).max()),
                flags=[g for g in ("off","late") if len(set(map(tuple,groups[g])))!=1])


if __name__=="__main__":
    run("observer-capture",PARTS,FILES,evaluate,review)
