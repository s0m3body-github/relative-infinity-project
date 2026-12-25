"""Loaded follow-up. Keep the original equations, controls and failed packet intact."""
import numpy as np
from scipy.integrate import solve_ivp

from . import capture as c, snapshot as s, deadline
from ..reflector.batch import run, tests

HERE = c.HERE
FILES = c.FILES+[HERE/f for f in ("capture.py","observer-capture.json","test_transfer.py",
    "transfer-protocol.md","transfer-push.json")]
PARTS = c.PARTS+[f"unflipped-{i}" for i in range(3)]
TIMES = np.unique(np.r_[c.TIMES,-5.,-4.,10.015,14.,33.,35.,38.,43.,45.,47.,52.,61.])


def build(sample,bias,shift,phase,full,flip):
    y,m,e,timer,pr = c.prepare(sample,bias,shift,phase,full)
    y[8,0] = -4.
    if flip:
        # The canonical port convention (-b,a) preserves J and reverses C.
        # Apply to both source and blank, so all couplings except read polarity agree.
        for j in [*timer,*(pr[172:174] if full else pr)]:
            y[j,4],y[j,5] = -y[j,5],y[j,4]
    return y,m,e,timer,pr


def flight(i,mode,side,k,h):
    full = mode=="full"
    phase = dict(phaseplus=.001,phaseminus=-.001).get(mode,0.)
    when = dict(late=16.,lead=9.,lag=11.).get(mode,10.)
    strength = 0. if mode=="off" else 1.5
    noise = [1-2*((k>>j)&1) for j in range(4)] if mode=="corner" else [0]*4
    shift = np.array(noise[2:])*.002
    sample = s.W[172+i]+side*s.E if mode=="corner" else c.SAMPLES[i]
    start,m,e,cl,pr = build(sample,np.array(noise[:2])*.1,shift,phase,full,mode!="unflipped")
    data = (m,e[e[:,0]!=1],e[e[:,0]==1],cl,when,strength)
    sol = solve_ivp(c.derivative,(-10.,64.),start.ravel(),args=data,t_eval=TIMES,
                    method="DOP853",max_step=h,atol=2.e-15,rtol=3.e-13)
    if not sol.success:
        return dict(ok=False,failure=sol.message,step=h)
    y = sol.y.T.reshape((len(TIMES),len(m),6))
    def at(t):
        return y[np.searchsorted(TIMES,t)]
    watch = pr[172:174] if full else pr
    values = np.array([c.budget(f,m,e,cl,when,strength) for f in y])
    residual = np.max(abs(values-values[0]),axis=0)
    goal = np.array(s.words(i+172))
    record = at(17)[watch,4:]
    signs = abs(record[:,0])**2-abs(record[:,1])**2
    cargo = at(32)[0,2:].reshape((2,2))
    tpop = np.array([abs(at(41)[2,3])**2,abs(at(41)[4,5])**2])
    target = np.array([at(t)[[2,4],1].real*3/4 for t in (56,64)])
    word = (abs(target[-1])>.5).astype(int).tolist()
    reset = [float(np.max(abs(a-b))) for a,b in (
        (at(64)[watch,4:],-start[cl,4:]),(at(64)[cl,4:],record),
        (at(64)[0,2:],start[0,2:]),(at(64)[1,2:],cargo.ravel()))]
    tick = float(np.max(abs(at(64)[cl,0].real-64-shift)))
    v14 = at(14)[pr,1].real
    ids = list(range(1,353)) if full else list(c.STATIONS)
    final = np.array([start[r+1,1].real*int(sample>s.actual(j)) for j,r in zip(ids,pr)])
    moment = np.max(abs(at(64)[pr,1].real-final))
    late = np.max(abs(v14-final))
    load = float(max(np.max(abs(abs(at(t)[pr,3])**2-deadline.prob(sample))) for t in (-5.,-4.,0.)))
    half = float(np.max(abs(abs(at(-6)[pr,3])**2-deadline.prob(sample/2))))
    signed = float(np.min((tpop-.5)*(2*goal-1)))
    actual = [c.derivative(0.,f.ravel(),*data).reshape(f.shape)[watch,0].real for f in y]
    kin = float(np.max(abs(np.array(actual)-y[:,watch,1].real)))
    velocities = {t:at(t)[watch,1].real.tolist() for t in (10,12,14,16,32)}
    correct = bool(np.max(abs(target+goal))<1.e-5 and signed>0)
    checks = dict(energy=residual[0]<2.e-5,momentum=residual[1]<1.e-8,action=residual[2]<1.e-8,
                  loading=load<1.e-8 and half<1.e-8,side=min(abs(tpop-.5))>1.e-7,
                  delivery=np.max(abs(target+word))<1.e-5 and np.all((tpop>.5)==word))
    if mode in ("full","plain","corner","unflipped"):
        checks.update(answer=correct if mode!="unflipped" else word==(1-goal).tolist(),
            ready=max(reset)<1.e-7,clock=tick<1.e-7,branches=moment<1.e-5,
            separation=mode=="corner" or late<1.e-5)
    bad = [j for j,v in checks.items() if not v]
    return dict(ok=not bad,rejected=bad,step=h,n=len(m),evaluations=sol.nfev,budget=values[0].tolist(),
                residual=residual.tolist(),sample=str(sample),correct=correct,word=word,
                speed=target.tolist(),record=signs.tolist(),courier=(abs(cargo[:,1])**2).tolist(),
                load=tpop.tolist(),margin=signed,reset=reset,kinetic_shift=kin,half=half,loaded=load,
                clock=tick,at14=float(late),final=float(moment),snapshots=velocities,
                positions=at(14)[watch,0].real.tolist(),at64=at(64)[watch,1].real.tolist(),
                bank14=v14.tolist() if full else [])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_transfer")
    if part=="guard":
        return c.guard()
    mode,i,*args = part.replace("--","-m").split("-")
    side,k = [int(x.replace("m","-")) for x in args] if args else (0,0)
    levels = []
    for step in (.06,.025,.01):
        levels.append(flight(int(i),mode,side,k,step))
        if len(levels)>1 and levels[-1]["ok"]:
            break
    return dict(levels=levels,flags=[] if levels[-1]["ok"] else [part])


def review(rows):
    audit = c.review(rows)
    if "groups" not in audit:
        return audit
    a = {k:v["levels"][-1] for k,v in rows.items() if "levels" in v}
    observed = [a[f"full-{i}"] for i in range(3)]
    def error(mode,i,key):
        return float(np.max(abs(np.array(a[f"{mode}-{i}"][key])-a[f"off-{i}"][key])))
    diff = {mode:[[error(mode,i,k) for k in ("positions","at64")] for i in range(3)]
            for mode in ("plain","phaseplus","phaseminus")}
    audit.update(disturbance=diff,unflipped=[a[f"unflipped-{i}"]["word"] for i in range(3)],
                 loaded=max(x["loaded"] for x in observed),
                 witness_error=max(abs(observed[i]["snapshots"][str(t)][j]-
                    s.read(s.actual(173+j),c.SAMPLES[i],t)[0]/s.Z)
                    for i in range(3) for t in (10,12,14) for j in range(2)))
    if audit["witness_error"]>1.e-5:
        audit["flags"].append("trajectory")
    return audit


if __name__=="__main__":
    run("observer-transfer",PARTS,FILES,evaluate,review)
