"""Recoil-resolved launch, steering and same-height repeats in the surveyed sector."""
from itertools import product
import numpy as np
from scipy.interpolate import CubicSpline
from foundations.five_dimensional_model.clock_and_fall.ring.timing import bragg_paths as bp
from . import cloud, common as c

p = c.p
STEER = ("mid","early","half","late","quick","slow")
MESH = {"low":(32,4,10,.002),"fine":(80,7,18,.00075)}
CLOCK = ("nominal","fixed","coast","brake","trace")
STEP = (0,100,250,500,1000,2500,5000)
PARTS = ["tests",*(f"{q}_{d}_{s}_{mesh}" for d,q,s,mesh in product(STEP,CLOCK,STEER,MESH)
                    if d or s=="mid")]
POINTS = [np.zeros(3),*(r*np.asarray(x)/np.linalg.norm(x)
          for r in (.0025,.005) for x in product((-1,0,1),(0,1),(-1,0,1)) if any(x))]
TIMES = [0,.025,.05,.1,.25,.5,1,2,5]
SPEED = [0,.25,.5,1,1.5,2,3,4]
GRID = np.array(list(product(TIMES+[-t for t in TIMES[1:]],SPEED+[-u for u in SPEED[1:]])))
FILES = ("steer.py","steer.md","test_steer.py","cloud.py")


def offsets(mode,s):
    if mode=="mid":
        return np.empty(0)
    d = {"early":0.,"half":.5,"late":1.,"quick":0.,"slow":13.}[mode]
    return s*(d+np.arange(13)*(1 if mode in ("quick","slow") else 2))


def coordinates(mode,s,t):
    _,_,wide = bp.recoil_paths(52,s)
    _,_,narrow = bp.recoil_paths(4,s)
    a,b = wide(t).T
    u,v = narrow(t).T
    width = (u-v)/2
    hi,lo = a,b
    if mode!="mid":
        tau = np.minimum(t,2*p.T-t)
        d = offsets(mode,s)[:,None]
        steer = 2*p.RECOIL*np.sum(np.maximum(0.,tau-d)-np.maximum(0.,tau-p.T+d),axis=0)
        centre = 24*p.RECOIL*t+(u+v)/2
        hi,lo = centre+steer,centre-steer
    return a,b,np.array([[a,b],[hi+width,hi-width],[lo+width,lo-width]])


def baseline(clock,s):
    if clock=="trace":
        return .26737
    if clock=="coast":
        return .38*110*p.RECOIL
    return bp.separation("pre-brake" if clock=="brake" else "at-splitter",s*1000)


def flight(clock,s,mode,panels):
    times,momentum,wide = bp.recoil_paths(52,s)
    out = offsets(mode,s)
    edges = np.unique(np.r_[times,out,p.T-out,p.T+out,2*p.T-out])
    t,w = np.concatenate([p.gauss4(l,r,max(1,int(np.ceil((r-l)*panels/p.T))))
                          for l,r in zip(edges,edges[1:])]).T
    _,_,arms = coordinates(mode,s,t)
    paths,epochs = [],[]
    for h in c.H:
        tv = p.T+(.138784 if clock=="trace" else
                  c.d.settings("fixed" if clock=="fixed" else "corrected",h)[0])
        mom = momentum[np.searchsorted(times,edges[:-1],side="right"),0]
        apex = np.clip(tv+p.RECOIL*(mom-26)/p.GRAVITY,edges[:-1],edges[1:])
        def free(x):
            return -p.GRAVITY*(x-tv)**2/2-26*p.RECOIL*x
        maximum = np.max(free(apex)+wide(apex)[:,0])
        paths.append(arms+free(t)+h-maximum)
        epochs.append(t-tv)
    return t,w*(-p.RECOIL_MASS*p.G*p.MASS/p.HBAR),np.array(paths),np.array(epochs),baseline(clock,s)


def table(x,y,mesh):
    _,r,a,delta = MESH[mesh]
    z = np.arange(-6.8,1.,delta)
    src = cloud.source(r,a)
    values = np.concatenate([cloud.field(np.full(len(u),x),np.full(len(u),y),u,src)
                             for u in np.array_split(z,4)])
    return CubicSpline(z,values,extrapolate=False)


def measure(g,f,z,grid):
    t,w,paths,epochs,sep = g
    def load(arms):
        return ((f(arms[...,0,:])-f(arms[...,1,:]))-
                (f(arms[...,0,:]-sep)-f(arms[...,1,:]-sep)))@w
    wide = load(paths[:,0]+z)
    out = np.empty((len(grid),6,3))
    out[:,:,0] = wide
    for j in range(0,len(grid),16):
        sl = slice(j,j+16)
        dt,v = (grid[sl].T*.001)[:,:,None,None]
        shift = -p.GRAVITY*dt*(epochs+dt/2)+v*t
        out[sl,:,1:] = 13*load(paths[:,1:]+z+shift[:,:,None,None,:])
    assert np.isfinite(out).all()
    return out


def sweep(key):
    clock,us,model,mesh = key.split("_")
    flight_data = flight(clock,float(us)*1.e-6,model,MESH[mesh][0])
    tables,blocks = {},[]
    for x,y,z in POINTS:
        if (x,y) not in tables:
            tables[x,y] = table(x,y,mesh)
        blocks.append(measure(flight_data,tables[x,y],z,GRID))
    data = np.array(blocks)
    frozen = data[:,[0,5,45,95,120,-1],:,:]
    controls = data[0,0]
    no_shift = np.broadcast_to(data[:,0:1,c.R,:],(len(POINTS),len(GRID),9,3))
    variants = {"shared":data}
    for k,j in (("second",slice(1,3)),("onlyupper",slice(1,2))):
        run = no_shift.copy()
        run[:,:,8,j] = data[:,:,5,j]
        variants[k] = run
    out = {}
    angle,speed = GRID.T
    sub = {"none":(angle==0)&(speed==0),"timing":speed==0,"speed":angle==0,
           "small":(abs(angle)<=.5)&(abs(speed)<=2),"extended":np.ones(len(GRID),bool)}
    for kind,a in variants.items():
        raw = a[:,:,c.R] if kind=="shared" else a
        z = c.pulls(a)
        u = (c.combined(a)-c.Y)/c.SE
        w = c.switched(a)
        targets = {"primary":abs(z[...,c.PRIORITY]).max(-1),"stat":abs(u[...,c.PRIORITY]).max(-1),
                   "all":abs(z).max(-1),"repeat":abs((raw-c.YRAW)/c.ERAW).max(axis=(-2,-1)),
                   "conditional":abs(w).max(-1)}
        for family,which in sub.items():
            for objective,loss in targets.items():
                valid = np.where(which[None,:],loss,np.inf)
                i,j = np.unravel_index(valid.argmin(),valid.shape)
                out["/".join((kind,family,objective))] = dict(
                    best=float(loss[i,j]),point=int(i),variation=int(j),
                    axis=float(valid[0].min()),main=float(z[i,j,21]),upper=float(w[i,j,8]),
                    passes=int(np.sum(valid<=2)),choice=raw[i,j].tolist())
    return dict(control=c.score(controls),screen=out,check=frozen.tolist(),
                base=flight_data[-1],time_nodes=len(flight_data[0]))


def trial(k):
    return c.tests("steer") if k=="tests" else sweep(k)


def reduce(rows):
    tests = rows.pop("tests")
    settings = [k for k in rows if k.endswith("_fine")]
    checks,flags,selected = {},[],{}
    for k in settings:
        a,b = rows[k],rows[k[:-4]+"low"]
        change = float(np.max(abs(np.array(a["check"])-np.array(b["check"]))))
        checks[k] = dict(change=change,base=a["base"],control=a["control"]["pull"])
        if change>2.e-5:
            flags.append(k)
    for key in rows[settings[0]]["screen"]:
        def sample(k):
            return rows[k]["screen"][key]
        best = min(settings,key=lambda k:sample(k)["best"])
        s = sample(best)
        selected[key] = dict(job=best,minimum=s["best"],offset_m=POINTS[s["point"]].tolist(),
                             time_ms_velocity_mm_s=GRID[s["variation"]].tolist(),
                             fixed_axis=min(sample(k)["axis"] for k in settings),
                             count=sum(sample(k)["passes"] for k in settings),
                             replay=c.score(np.array(s["choice"])))
    return dict(tests=tests,flags=flags,checks=checks,selected=selected,
                positions=[v.tolist() for v in POINTS],shifts=GRID.tolist())


if __name__=="__main__":
    c.dispatch("world-steer",PARTS,FILES,trial,reduce)
