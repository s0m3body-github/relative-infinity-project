"""Post hoc check of the fifth changed edge. Keep its schedule separate."""
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts/hidden-phase-review")
sys.path.insert(0,str(base.resolve()))
import transient as t
from transient import m,launch,embed,check
from returns import load

sources = {name:sha(base/name) for name in ("padding.py","compact_field.py","offset_field.py",
    "chromatic.py","transient.py","returns.py","data/outgoing.json","data/launch-forecast.json",
    "data/launch-readings.json.gz","data/all-pairs.json","sided.md")}
sources["driver"] = sha(Path(__file__))
grid = dict(part=list(map(str,range(12))))
offsets = np.linspace(-2.,-1.,5)
times = np.arange(3200,6401)/2.
indices = (6,15)
settings = t.SETTINGS[:6]


def sample(x,n,u,j,now):
    sites = launch.REF["b"]*now+launch.REF["shift"]-offsets
    check(max(abs(sites))+now+12<=1.11*now+12,"deadline")
    a = int(np.searchsorted(x,sites.min()-30))//2*2
    b = int(np.searchsorted(x,sites.max()+30))//2*2+1
    xx = x[a:b]
    f = np.array([u[a:b],u[len(u)-b+1:len(u)-a+1][::-1]])
    r = m.ROWS[j]
    s = m.wave(xx,now,r)
    e = f-s
    # Polarisation identity uses the intensity of the sum in the same window.
    def integral(z):
        return launch.read(xx,*z,n,sites)
    field,sol,square = map(integral,(f,s,e))
    cross = (integral(s+e)-integral(s-e))/2
    check(abs(field-sol-square-cross).max()<2e-12,"polarisation identity")
    y = r["b"]*now+r["shift"]-sites
    def g(d):
        return np.arctan(np.tan(r["a"]/2)*np.tanh(r["kappa"]*d))
    return np.array([field,sol,cross,square,(5/3)*(g(y+12)-g(y-12))])


def run(p):
    t.regression()
    n,mult,mode = settings[p//2]
    i = indices[p%2]
    j = t.PHASES[i]
    readings,guards = [],[]
    now = 0
    for end in (400,800,1600,3200):
        x = m.grid(end,n)
        if not now:
            u = m.initial(x,n,j)
        else:
            u = embed(u,(len(x)-len(u))//2,mode)
        stops = [end*mult] if end<3200 else range(now+mult//2,end*mult+1,mult//2)
        for tick in stops:
            u = m.propagate(u,n,1/mult,tick-now)
            now = tick
            if tick>=1600*mult:
                readings.append(sample(x,n,u,j,now/mult))
        den = abs(u)**2+abs(m.mirror(u))**2
        guards.append(dict(t=end,charge=float(den.sum()/n-2.4),edge=float(den[abs(x)>end+32].sum()/n)))
    return dict(index=i,phase=j,level=p//2,guards=guards,values=np.array(readings).tolist())


def compare(rows):
    original = load("launch")
    old_t = np.flatnonzero((launch.TIMES>=times[0])&(launch.TIMES<=times[-1]))
    check(np.array_equal(launch.TIMES[old_t],times[::32]),"sampling")
    data,flags,changes = [],[],[]
    for p,r in enumerate(rows):
        i,k = indices[p%2],p//2
        check((i,t.PHASES[i],k)==(r["index"],r["phase"],r["level"]),"pair")
        for q in r["guards"]:
            if abs(q["charge"])>1e-7 or q["edge"]>1e-6:
                flags.append([p,q])
        y = np.array(r["values"])
        check(y.shape==(len(times),5,len(offsets)) and np.isfinite(y).all(),"values")
        data.append(y)
        if k in (0,2,5):
            ref = np.array(original[f"{i}-{1 if k==0 else 2}"]["records"]["thirring"])[old_t]
            changes.append(dict(p=p,old=float(abs(y[::32,0][:,[0,-1]]-ref[:,[11,10]]).max())))
    findings = []
    for k in range(len(settings)):
        for w,z in enumerate(offsets):
            d = (data[2*k]-data[2*k+1])[:,:,w]
            y,s,c,e,a = d.T
            h = int(abs(y).argmax())
            peaks = [float(abs(y[l::32]).max()) for l in range(32)]
            if min(abs(v-.02) for v in peaks)<1e-12:
                flags.append([k,w,"threshold"])
            findings.append(dict(level=k,z=float(z),peak_time=float(times[h]),signed=d[h].tolist(),
                maximum=float(abs(y).max()),coarse=peaks[0],phase_peaks=peaks,
                phase_hits=sum(v>.02 for v in peaks),model=float(abs(a).max()),
                no_cross=float(abs(s+e).max()),no_square=float(abs(s+c).max()),
                quadrature=float(abs(s-a).max()),closure=float(abs(y-s-c-e).max())))
    return dict(findings=findings,changes=changes,flags=flags,settings=settings)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=sources,row=run(int(part))))
        verdict("diagnostic")
    else:
        packets,ids = collect("recurring-sided-run",grid,lambda r:r["sources"]==sources)
        result = compare([packets[(i,)]["row"] for i in grid["part"]])
        evidence("summary",dict(sources=sources,inputs=ids,**result))
        verdict("gap" if result["flags"] else "diagnostic")
