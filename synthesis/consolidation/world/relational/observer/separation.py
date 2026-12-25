"""Move the export before collection. No change to the recording or probe contacts."""
from math import sqrt
import numpy as np
from scipy.integrate import solve_ivp
from ..reflector.batch import run, tests
from . import transfer as t, capture as c, snapshot as s, deadline

HERE = c.HERE
FILES = t.FILES+[HERE/f for f in ("transfer.py","transfer_review.py","observer-transfer.json",
    "test_separation.py","separation-protocol.md","separation-push.json")]
CASES = [(i,f,u,k) for k in (0,1) for i in range(3) for f in (0,1) for u in (0,1)]
PARTS = ["tests"]+["-".join(map(str,row)) for row in CASES]
EDGES = [-10,-7,-6,-5,0,9,10-c.WIDTH,10,10+c.WIDTH,12,14,15,16,24,32,
         33,34,35,36.5,37.5,38.5,39.5,41,43,45,46,48,56,59,60,61,64]


def origin(early):
    # y'=y+19 for both clock terms, hold the recording centre fixed in physical time.
    return 19*early


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_separation")
    i,full,early,k = map(int,part.split("-"))
    z = origin(early)
    a = c.SAMPLES[i]
    start,m,e,cl,pr = t.build(a,np.zeros(2),np.full(2,z),0.,full,True)
    watch = pr[172:174] if full else pr
    parameters = m,e[e[:,0]!=1],e[e[:,0]==1],cl,10.+z,1.5
    initial = c.budget(start,m,e,cl,10.+z,1.5)
    y = {-10:start}
    err = np.zeros(3)
    steps = 0
    for l,r in zip(EDGES,EDGES[1:]):
        dt = (.08,.03)[k] if l>=16 else (.032,.012)[k]
        # Clock steps are bounded separately on the narrow trigger.
        if l>=10-c.WIDTH and r<=10+c.WIDTH:
            dt = c.WIDTH/(8+24*k)
        out = solve_ivp(c.derivative,(l,r),y[l].ravel(),args=parameters,method="DOP853",
                        t_eval=[(l+r)/2,r],rtol=(2.e-13,3.e-14)[k],atol=(1.e-15,2.e-16)[k],max_step=dt)
        if not out.success:
            raise ArithmeticError(out.message)
        steps += out.nfev
        for b in out.y.T.reshape((-1,len(m),6)):
            err = np.maximum(err,abs(c.budget(b,m,e,cl,10.+z,1.5)-initial))
        y[r] = b.copy()
    record = y[14][watch,4:]
    archive = float(np.max(abs(y[64][cl,4:]-record)))
    ready = float(np.max(abs(y[64][watch,4:]+start[cl,4:])))
    targets = np.array([y[r][[2,4],1].real*.75 for r in (56,64)])
    word = np.array([1,1] if early else s.words(i+172))
    signed = float(min((abs(np.array([y[41][2,3],y[41][4,5]]))**2-.5)*(2*word-1)))
    snapshots = {r:y[r][watch,1].real.tolist() for r in (10,12,14)}
    spread = max(abs(snapshots[r][j]-s.read(s.actual(173+j),a,r)[0]/s.Z)
                 for r in snapshots for j in range(2))
    load = float(np.max(abs(abs(y[-5][pr,3])**2-deadline.prob(a))))
    vel = np.array([start[r+1,1].real*int(a>s.actual(j)) for j,r in
                    zip(range(1,353) if full else c.STATIONS,pr)])
    escaped = float(np.max(abs(y[14][pr,1].real-vel)))
    criteria = dict(energy=err[0]<2.e-5,momentum=err[1]<1.e-8,action=err[2]<1.e-8,
                    velocity=spread<1.e-5 and escaped<1.e-5,loading=load<1.e-8,archive=archive<1.e-7,
                    reset=ready<1.e-7,side=signed>0,speed=np.max(abs(targets+word))<1.e-5)
    return dict(word=word.tolist(),actual=targets.tolist(),signed=signed,defects=err.tolist(),
                loaded=load,escaped=escaped,spread=spread,steps=steps,archive=archive,ready=ready,
                snapshots=snapshots,positions=[y[r][watch,0].real.tolist() for r in (14,32)],
                exported=(abs(y[64][cl,4])**2-abs(y[64][cl,5])**2).tolist(),
                flags=[k for k,v in criteria.items() if not v])


def review(rows):
    a = {tuple(map(int,key.split("-"))):v for key,v in rows.items() if key!="tests"}
    levels = []
    for k in (0,1):
        layer = [v for key,v in a.items() if key[-1]==k]
        def delta(name):
            return float(max(np.max(abs(np.array(a[i,f,0,k][name])-a[i,f,1,k][name]))
                             for i in range(3) for f in (0,1)))
        levels.append(dict(position=delta("positions"),exported=delta("exported"),
                     max_error=max(v["spread"] for v in layer),max_archive=max(v["archive"] for v in layer),
                     minimum=min(v["signed"] for v in layer),defects=np.max([v["defects"] for v in layer],axis=0).tolist(),
                     rejected=[key for key,v in a.items() if key[-1]==k and v["flags"]]))
    return dict(levels=levels,flags=[] if len(a)==24 and levels[1]["position"]<.0002 else ["comparison"])


if __name__=="__main__":
    run("observer-separation",PARTS,FILES,evaluate,review)
