"""One nine-pair body on a long track. Reduce only where reciprocity is silent."""
from math import sqrt,sin,cos,pi
import numpy as np
from . import courier as c, tandem
from ..reflector.batch import run, tests

HERE = c.HERE
FILES = c.FILES+[HERE/f for f in ("courier.py","test_lanes.py","lanes-protocol.md",
    "lanes-push.json","observer-courier.json","observer-passage.json","passage.py")]
CONTROLS = (0,1,2,3,7,8,15,16,31,32,63,64,127,128,173,174,255,256,317,318,351,352)
PARTS = (["tests"]+[f"nominal-{i}" for i in range(48)]+[f"edges-{i}" for i in range(8)]
         +[f"{u}-{r}" for r in CONTROLS for u in ("minus","plus")])
LAYOUT = c.layout("gray")
B = c.terminal("gray")
N = len(LAYOUT)


def inputs(s):
    # Independent station origins. The physical track offsets are restored at flight.
    x = np.tile([-4.,0.,-11.],N)
    p = np.tile([1.,0.,1.],N)
    z = np.zeros((3*N,4),complex)
    e = []
    for i,(j,_,sign,_) in enumerate(LAYOUT):
        a = 3*i
        w = s[i] if isinstance(s,list) else s
        z[a,0] = sqrt(float(w))
        phi = c.ALPHA-pi*float(c.G[j-1])/6
        z[a+1,:2] = cos(phi),sin(phi)
        z[a+1,2+int(sign<0)] = 1.5
        e.extend([(1,a+1,a,0),(3,a+1,a+2,0)])
    return x,p,np.ones(len(x)),z,np.array(e,dtype=np.int64)


def deliver(probes):
    # Geometry alone decides which interactions have support. The collector has
    # one position and momentum. For real mode pairs all reciprocal forces vanish.
    contacts = []
    min_gap = 1.e9
    for (_,k,_,origin),body in zip(LAYOUT,probes,strict=True):
        initial = origin+body[0].real-(16+13)
        speed = float(body[1].real-.5)
        end = initial+speed*(B-4-26)
        if initial>=-1 or abs(end)<=1:
            raise ArithmeticError("unclear edge")
        min_gap = min(min_gap,abs(end))
        if end>1:
            action = abs(body[4])**2-abs(body[5])**2
            contacts.append((26-initial/speed,1/speed,k,action))
    contacts.sort()
    pairs = np.zeros((9,2))
    pairs[:,0] = 1.
    prev = 26.
    for centre,width,k,action in contacts:
        if centre-width<=prev:
            raise ArithmeticError("overlapping supports")
        prev = centre+width
        angle = pi*action*width/9
        a,b = pairs[k]
        pairs[k] = cos(angle)*a-sin(angle)*b,sin(angle)*a+cos(angle)*b
    return dict(pairs=pairs,hits=len(contacts),clearance=float(min_gap),last=float(prev))


def evolution(state,times,size):
    x,p,m,z,e = state
    initial = tandem.budget(np.column_stack((x,p,z)),m,e)
    if size:
        y,_,peak,_ = tandem.world.integrate(*(r.copy() for r in state),times,size)
    else:
        y = tandem.direct(state,times)
        peak = np.zeros(3)
    error = np.maximum(peak,np.max(np.abs([tandem.budget(f,m,e)-initial for f in y]),axis=0))
    return y,error.tolist()


def targets(pairs,size):
    # Local time B-4 and position 16+B/2. Nine occurrences of the same
    # force-free centre solve independent mode equations with one common flight.
    x = np.tile([-2.,2.,-10.],9)
    p = c.M*np.tile([.5,-.5,0.],9)
    z = np.zeros((27,4),complex)
    z[::3,2:] = pairs
    e = [(k,a+i,a+j,2) for a in range(0,27,3) for k,i,j in ((4,1,0),(3,1,2))]
    state = x,p,np.full(27,c.M),z,np.array(e,dtype=np.int64)
    y,err = evolution(state,np.array([6,68,84]),size)
    speed = y[-1,2::3,1].real/c.M
    return dict(speeds=speed.tolist(),output=(abs(y[0,1::3,5])**2).tolist(),budget=err,
                drift=float(np.max(abs(y[-2,2::3,1].real/c.M-speed))),
                trajectory=float(np.max(abs(y[-1,::3,0]-40))),
                clearance=float(np.min(abs(y[1:,1::3,0]-y[1:,2::3,0]))))


def load(s,size):
    state = inputs(s)
    y,err = evolution(state,np.array([6,10,12,14,16,18,20,22,26]),size)
    f = y[-1]
    near = min(float(np.min(abs(f[1::3,0]-f[a::3,0]))) for a in (0,2))
    if near<=1:
        raise ArithmeticError("station still coupled")
    # Explicit per-station final balances once free.
    blocks = f.reshape((N,3,6))
    v = blocks[:,:,1].real
    actions = (abs(blocks[:,:,2:])**2).sum(axis=(1,2))
    delta = actions-(abs(state[3].reshape(N,3,4))**2).sum(axis=(1,2))
    residual = [float(np.max(abs(x))) for x in (delta+(v*v).sum(axis=1)/2-1,
                                                      v.sum(axis=1)-2,delta)]
    return f[1::3],err,residual


def trial(r,sign,size):
    s = c.sample(r,sign)
    probes,budget,local = load(s,size)
    flight = deliver(probes)
    out = targets(flight["pairs"],size)
    expected = np.array(c.bits(r,"gray"))
    speed = np.array(out["speeds"])
    pop = np.array(out["output"])
    flags = []
    velocity = float(np.max(abs(probes[:,1].real-(np.arange(N)<r))))
    for label,check in [
            ("station",velocity<1.e-5),("count",flight["hits"]==r),
            ("population",np.max(abs(pop-expected))<1.e-4),
            ("target",np.max(abs(speed+.5*expected))<1.e-5),
            ("flight",out["trajectory"]<1.e-6 and out["drift"]<1.e-5 and out["clearance"]>1),
            ("conservation",all(a<2.e-5 and b<1.e-8 and d<1.e-8
                                for a,b,d in (local,out["budget"]))),
            ("aggregate",budget[1]<1.e-8 and budget[2]<1.e-8)]:
        if not check:
            flags.append(label)
    return dict(rank=r,offset=sign,size=size,last=flight["last"],count=flight["hits"],
                velocity=velocity,budget=budget,station_final=local,out=out,flags=flags)


def compare(a,b):
    return float(max(np.max(np.abs(np.array(a["out"][k])-b["out"][k])) for k in ("output","speeds")))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_lanes")
    op,index = part.split("-")
    i = int(index)
    if op=="nominal":
        runs = [trial(r,0,0) for r in range(i,N+1,48)]
        return dict(runs=runs,flags=[r["rank"] for r in runs if r["flags"]])
    if op=="edges":
        sign = 1 if i%2 else -1
        samples = [c.sample(j-int(sign>0),sign) for j in range(1,N+1)]
        modes = (0,128,512,2048)
        f,b,local = load(samples,modes[i//2])
        err = float(np.max(abs(f[:,1].real-int(sign<0))))
        return dict(defect=err,size=modes[i//2],budget=b,local=local,
                    flags=[] if i//2 in (1,2) or (err<1.e-5 and local[0]<2.e-5
                            and max(local[1:])<1.e-8) else ["station"])
    offset = 1 if op=="plus" else -1
    ref = trial(i,offset,0)
    levels = []
    for size in (128,512,1024,2048,4096,8192):
        t = trial(i,offset,size)
        t["difference"] = compare(t,ref)
        if t["difference"]>=1.e-5:
            t["flags"].append("ode")
        if levels:
            t["change"] = compare(t,levels[-1])
            if t["change"]>=1.e-5:
                t["flags"].append("refinement")
        levels.append(t)
        if len(levels)>1 and not t["flags"]:
            break
    return dict(reference=ref,levels=levels,flags=ref["flags"]+levels[-1]["flags"])


def review(rows):
    a = [z for r in rows.values() for z in r.get("runs",[])]
    selected = [z["levels"][-1] for z in rows.values() if "levels" in z]
    ids = {tuple(int(v<-.375) for v in z["out"]["speeds"]) for z in a}
    flags = []
    if len(ids)!=N+1 or sorted(r["rank"] for r in a)!=list(range(N+1)):
        flags.append("coverage")
    return dict(records=len(ids),latest=max(r["last"] for r in a),
                replays=len(selected),difference=max(r["difference"] for r in selected),
                max_station=np.max([r["station_final"] for r in a+selected],axis=0).tolist(),
                max_aggregate=np.max([r["budget"] for r in a+selected],axis=0).tolist(),
                max_output=np.max([r["out"]["budget"] for r in a+selected],axis=0).tolist(),
                rejected=sum(bool(r["flags"]) for z in rows.values() for r in z.get("levels",[])[:-1]),
                flags=flags)


if __name__=="__main__":
    run("observer-lanes",PARTS,FILES,evaluate,review)
