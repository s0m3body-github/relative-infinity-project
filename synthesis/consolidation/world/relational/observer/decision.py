"""Run a closed, prepared storage and decision assembly with no update triggers."""
from math import asin, atan2, ceil, cos, floor, hypot, pi, sin, sqrt
from pathlib import Path
import numpy as np
from simulator import observer_register as law
from ..reflector.batch import run, tests

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("register-protocol.md","readout-protocol.md","protocol-push.json","readout-push.json")]
FILES += ["simulator/observer_register.py","simulator/test_physical_memory.py"]
SERIES = ("matched","mixed","high","low","long","adverse")
TRIALS = {f"{kind}-{n}":(kind,n) for kind in SERIES for n in range(9)}
TRIALS.update(empty=("empty",0),extra=("matched",9),missing=("missing",7),
              unblanked=("unblanked",4),phase=("phase",4),conjugate=("conjugate",4),
              unread=("unread",4),scrambled=("mixed",9))
CUTS = ("written","quiet","read","rearmed","second","final")


def prepare(kind,n):
    """Only initial data. No prescribed collisions or reinjection."""
    rng = np.random.default_rng(94217+n if kind=="mixed" else 44217)
    spin = .035 if kind=="conjugate" else 0.
    positions,momenta,masses = [0.],[0.],[10.]
    waves,links = [[sqrt(1-spin**2),1j*spin,0.,0.]],[]

    def add(x,v,m,pair):
        positions.append(float(x))
        momenta.append(float(m*v))
        masses.append(float(m))
        waves.append(list(pair)+[0.]*(4-len(pair)))
        return len(waves)-1

    writes = []
    def train(start,count):
        size = max(8,count)
        times = start+np.cumsum(rng.uniform(4.,7.,size))
        chosen = set(rng.permutation(size)[:count])
        for i,t in enumerate(times):
            # One equal gain for all slots, or independent action errors.
            gain = rng.uniform(-.01,.01) if kind=="mixed" else {
                "high":.01,"low":-.01,"adverse":.12}.get(kind,0.)
            if kind=="empty":
                continue
            if kind=="missing" and i not in chosen:
                if count==7:
                    continue
            a = sqrt(1+gain)
            pair = (a,0.) if i in chosen else (a/sqrt(2),a/sqrt(2))
            j = add(-t,1.,1.,pair)
            links.append((0,j,0))
            writes.append(dict(index=j,arrival=float(t),C=1+gain if i in chosen else 0.))
        return ceil(times[-1])+5

    def reader(t):
        amplitude = 0. if kind=="unread" else 1/sqrt(2)
        r = add(-t,1.,2.,[amplitude]*4)
        target = add(10.,0.,1.,[])
        links.extend(((1,r,0),(2,r,0),(3,r,target)))
        return r,target

    first = train(0.,n)
    hold = first+(1024 if kind=="long" else 1)
    probe = reader(hold+6)
    blank = None
    if kind!="unblanked":
        alpha = .3 if kind=="phase" else 0.
        blank = add(-hold-46,1.,1.,[-complex(cos(alpha),sin(alpha)),0.])
        links.append((4,blank,0))
    second = train(hold+52,3)
    another = reader(second+6)
    cuts = np.array([first,hold,hold+39,hold+50,second,second+41],dtype=np.int64)
    state = (np.array(positions),np.array(momenta),np.array(masses),np.array(waves,complex),
             np.array(links,dtype=np.int64))
    return state,cuts,dict(readers=[probe,another],blank=blank,writes=writes)


@law.njit
def evolve(x,p,m,z,links,cuts,resolution,fourth):
    """The monitor copies data to snapshots. Nothing in advance reads those copies."""
    records = np.empty((len(cuts),len(x),6),dtype=np.complex128)
    drive = 1./resolution
    a = 1./(2.-2.**(1./3))
    energy = law.energy(x,p,m,z,links)
    momentum = np.sum(p)
    de = dp = 0.
    cut = 0
    for j in range(1,cuts[-1]*resolution+1):
        if fourth:
            law.advance(x,p,m,z,links,a*drive)
            law.advance(x,p,m,z,links,(1-2*a)*drive)
            law.advance(x,p,m,z,links,a*drive)
        else:
            law.advance(x,p,m,z,links,drive)
        e = law.energy(x,p,m,z,links)
        if not np.isfinite(e):
            raise ArithmeticError("nonfinite energy")
        de = max(de,abs(e-energy))
        dp = max(dp,abs(np.sum(p)-momentum))
        if j==cuts[cut]*resolution:
            records[cut,:,0] = x
            records[cut,:,1] = p
            records[cut,:,2:] = z
            cut += 1
    return records,energy,momentum,de/energy,dp


def decode(outputs,eps=.01):
    """All allowed component errors are included, even on bin boundaries."""
    def inverse(v):
        return 3*asin(max(-1.,min(1.,v)))/pi
    point = [inverse(v) for v in outputs]
    number = int(floor(9*atan2(point[1],point[0])/(2*pi)+.5))%9
    # Intersect the interval rectangle with two half-planes for the selected bin.
    corners = [(inverse(outputs[0]+a),inverse(outputs[1]+b))
               for a in (-eps,eps) for b in (-eps,eps)]
    center = 2*pi*number/9
    lower,upper = center-pi/9,center+pi/9
    margin = min(min(y*cos(lower)-x*sin(lower),x*sin(upper)-y*cos(upper)) for x,y in corners)
    return dict(number=number,margin=margin,certified=margin>0.,inferred=point)


def amplitudes(z):
    return [[float(v.real),float(v.imag)] for v in z]


def ledger(row,m):
    return [dict(x=float(a.real),p=float(b.real),kinetic=float(b.real**2/(2*mass)),
                 internal=float(sum(abs(c)**2 for c in z)),modes=amplitudes(z))
            for (a,b,*z),mass in zip(row,m,strict=True)]


def solve(kind,n,resolution,fourth=False):
    state,cuts,settings = prepare(kind,n)
    x,p,m,z,links = state
    initial = ledger(np.column_stack((x,p,z)),m)
    snapshots,initial_e,initial_p,de,dp = evolve(*state,cuts,resolution,fourth)
    body = {}
    for key,cut,row in zip(CUTS,cuts,snapshots,strict=True):
        a,b = row[0,2:4]
        body[key] = dict(time=int(cut),x=float(row[0,0].real),p=float(row[0,1].real),
                         energy=float(abs(a)**2+abs(b)**2),modes=amplitudes((a,b)),
                         polarization=list(law.stokes(a,b)),
                         nearest=float(np.min(abs(row[1:,0]-row[0,0]))))
    results = []
    for (r,t),snap in zip(settings["readers"],(snapshots[2],snapshots[-1]),strict=True):
        data = snap[r,2:]
        channels = [float(abs(data[i+1])**2-abs(data[i])**2) for i in (0,2)]
        results.append(dict(channels=channels,decoded=decode(channels),
                            target_v=float(snap[t,1].real),reader_v=float(snap[r,1].real/2),
                            target_kinetic=float(snap[t,1].real**2/2)))
    blank = settings["blank"]
    return dict(resolution=resolution,fourth=fourth,body=body,rounds=results,
                blank_out=amplitudes(snapshots[-1,blank,2:4]) if blank is not None else None,
                assembly_energy=initial_e,momentum=initial_p,energy_error=de,momentum_error=dp,
                setup=settings,initial=initial,final=ledger(snapshots[-1],m))


def pair_error(x,y):
    return max(abs(complex(*a)-complex(*b)) for a,b in zip(x,y,strict=True))


def evaluate(part):
    if part=="tests":
        return tests("simulator.test_physical_memory")
    kind,n = TRIALS[part]
    a,b = [solve(kind,n,resolution) for resolution in (128,256)]
    flags = []
    numerical = dict(energy=max(a["energy_error"],b["energy_error"]),
                     momentum=max(a["momentum_error"],b["momentum_error"]),
                     channels=max(abs(x-y) for ra,rb in zip(a["rounds"],b["rounds"])
                                  for x,y in zip(ra["channels"],rb["channels"])),
                     target=max(abs(ra["target_v"]-rb["target_v"])
                                for ra,rb in zip(a["rounds"],b["rounds"])))
    for k,tol in (("energy",1.e-5),("momentum",1.e-8),("channels",1.e-4),("target",1.e-4)):
        if not numerical[k]<tol:
            flags.append(k)
    normal = kind not in ("unread","adverse","phase","conjugate")
    second = 0 if kind=="empty" else (n+3)%9 if kind=="unblanked" else 3
    labels = [n%9,second]
    for j,(result,label) in enumerate(zip(b["rounds"],labels,strict=True)):
        if normal:
            r = result["decoded"]
            if r["number"]!=label or not r["certified"]:
                flags.append(f"decoding {j}")
            expected = 4/3 if label in (0,1,2,7,8) else 0.
            if abs(result["target_v"]-expected)>=1.e-4:
                flags.append(f"decision {j}")
    reset = pair_error(b["body"]["rearmed"]["modes"],[[1.,0.],[0.,0.]])
    carried = None if b["blank_out"] is None else pair_error(b["body"]["read"]["modes"],b["blank_out"])
    if normal and kind!="unblanked" and max(carried,reset)>1.e-8:
        flags.append("reset")
    drift = pair_error(b["body"]["written"]["modes"],b["body"]["quiet"]["modes"])
    if normal and drift>1.e-8:
        flags.append("drift")
    return dict(fine=b,coarse={k:a[k] for k in ("rounds","energy_error","momentum_error")},
                controls=dict(kind=kind,labels=labels,standard=normal),numerical=numerical,
                drift=drift,reset_error=reset,export_error=carried,flags=flags)


def review(rows):
    a,b = (rows[f"matched-{i}"]["fine"] for i in (0,4))
    diffs = {k:abs(a["body"]["quiet"][k]-b["body"]["quiet"][k]) for k in ("x","p","energy")}
    diffs.update({k:abs(a[k]-b[k]) for k in ("assembly_energy","momentum")})
    first = {}
    for key in TRIALS:
        z = rows[key]["fine"]["rounds"][0]
        first[key] = [z["decoded"]["number"],z["decoded"]["margin"],z["target_v"]]
    standard = [rows[key] for key in TRIALS if rows[key]["controls"]["standard"]]
    maxima = {k:max(rows[key]["numerical"][k] for key in TRIALS) for k in rows["empty"]["numerical"]}
    return dict(matched_differences=diffs,first=first,order=["decoded","margin","target speed"],
                robust_pairs=len(standard),maxima=maxima,
                smallest_margin=min(r["decoded"]["margin"] for d in standard for r in d["fine"]["rounds"]),
                worst_reset=max(d["reset_error"] for d in standard if d["export_error"] is not None),
                worst_export=max(d["export_error"] or 0. for d in standard),
                flags=[] if max(diffs.values())<1.e-8 else ["external match"])


if __name__=="__main__":
    run("observer-decision",(*TRIALS,"tests"),FILES,evaluate,review)
