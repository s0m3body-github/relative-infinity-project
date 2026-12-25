"""Retrospective controls. No change to release states, field steps or archived diagnostics."""
from pathlib import Path
import json
import sys
import unittest
import numpy as np
from scipy.integrate import cumulative_trapezoid
from .. import turn_flux as flux, turn_reverse as r, reference_array
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

AREA = Path(__file__).parent
ROOT = AREA.parent
TAGS = ("A","C","D","CD","mean","fluct")
EQUAL = ("A","mean","balanced","both")
ALL = TAGS+("B","balanced","both")


def archive(kind):
    return json.loads((ROOT/("turn_"+kind+"_results.json")).read_bytes())["rows"]


def work(a,n,t):
    h,b = a.h
    weight = 2*np.real(a.z[:,0].conj()*a.z[:,1]).sum(axis=0)
    v = a.v[1]
    d = r.e.q.MU**2/r.e.q.ALPHA*h*h
    w = np.cosh(t/384)
    return np.array([np.sum(v*np.exp(h+b)*weight), np.sum(v*d*np.exp(2*b)),
                     np.tanh(t/384)/384*np.sum(w*np.exp(h)*weight+w*w*d)])/n


def spectral(a,n):
    # Parseval form of spatial energy and the high-frequency norm of the same snapshot.
    h,b = a.h
    u,w = a.z[:,0],a.z[:,1]
    N = len(b)
    k = 2*np.pi*np.fft.fftfreq(N,1/n)
    ports = (abs(np.fft.fft(a.z))**2).sum(axis=0)/N
    p = np.sum(k*(ports[0]-ports[1]))
    high = np.sum(ports[:,abs(k)>.75*np.pi*n])/ports.sum()
    grad = np.sum(k*k*abs(np.fft.fft(h))**2)/N
    m = np.exp(h+b)
    rest = np.sum(2*m*np.real(u.conj()*w)-abs(u*w)**2)
    scalar = (np.sum(a.v[0]**2+r.e.q.MU**2*np.exp(2*b)*h**2)+grad)/(2*r.e.q.ALPHA)
    return float((p+rest+scalar)/n), float(high)


def check_probe(a,n):
    plain,passive = r.copy(a),r.copy(a)
    x = r.e.grid(192,n)
    probe = r.e.f.c.profile((x-10)%192-96,.60,1.,1.)
    passive.z = np.concatenate((passive.z,np.asarray(probe)[None,:,:]),axis=0)
    reference_array.evolve(passive,n,n//4,np.array([1.,1.,0.]))
    r.step(plain,n,n//4)
    passive.z = passive.z[:2]
    return r.error(plain,passive)


def first(values):
    ix = np.flatnonzero(np.abs(values)>.01)
    return int(ix[0]) if len(ix) else None


def audit(speed,n,extend=False):
    a = r.p.launch("AB","off",192,n,speed/10000)
    probe = check_probe(a,n)
    phase = r.geometry(192,n)
    pos = np.array([0.,20.])
    series,mid,cuts,edges,positions,errors = [],[],[],[],[],[]
    initial = np.sum(abs(a.z)**2,axis=(1,2))/n
    status,returned = "horizon",None
    endpoint = 1536
    for i in range(4*endpoint+1):
        t = i*.25
        if i:
            r.step(a,n,n//8)
            middle = work(a,n,t-.125)
            r.step(a,n,n//8)
        try:
            q = r.centres(a,phase,192,pos)
        except ArithmeticError:
            status = "dispersion"
            break
        if max(abs(q-pos))>=.25:
            status = "speed"
            break
        pos = q
        gap = pos[1]-pos[0]
        if gap>=96:
            status = "antipode"
            break
        if gap<19.80:
            if returned is None:
                returned=t
            if not extend:
                status="return"
                break
        if i:
            mid.append(middle)
        f = flux.fields(a,n)
        slice1,slice2 = zip(*(flux.slice_fields(f,p,n) for p in pos))
        cuts.append(slice1)
        edges.append(slice2)
        positions.append(pos)
        wf = work(a,n,t)
        ref = f.sum(axis=1)/n
        spectral_e, high = spectral(a,n)
        chis = np.max(abs(np.sum(abs(a.z)**2,axis=(1,2))/n-initial))
        err = [np.max(abs(a.h[1]-np.log(np.cosh(t/384)))),np.max(abs(a.v[1]-np.tanh(t/384)/384)),
               abs(wf[0]+wf[1]-ref[7]),chis]
        errors.append(err)
        series.append([t,ref[0],ref[7],*wf,spectral_e,high,gap,np.max(np.exp(a.h.sum(axis=0)))/n,
                       ref[1],ref[8]])
    z = np.asarray(series)
    t,E,W,matter,pot,exact,Es,high,gap,scale,P,force = z.T
    source = cumulative_trapezoid(W,t,initial=0.)
    sim = np.vstack((np.zeros(3),np.cumsum((z[1:,3:6]+4*np.array(mid)+z[:-1,3:6])/24,axis=0)))
    total = sim[:,0]+sim[:,1]
    fine = .25*source+.75*total
    # T(h/2)=(T(h)+3 Simpson)/4 for each pair of half intervals.
    data = np.column_stack((E-E[0]-source,E-E[0]-fine,E-E[0]-total,Es-Es[0]-total,
                            E-E[0]-sim[:,2],E-E[0]-sim[:,0],source-total,Es-E,high,scale,
                            gap,sim[:,0],sim[:,1],E, P-P[0]-cumulative_trapezoid(force,t,initial=0.)))
    names = ("old","twice","simpson","spectral","analytic_b","omit_potential","quadrature",
             "energy_estimator_gap","high_frequency","peak_m_over_n","gap","matter_work",
             "potential_work","energy","momentum_error")
    test = data[:,:7]/E[0]
    def row(j):
        return dict(t=float(t[j]),**dict(zip(names,data[j].tolist())))
    def issue(k):
        j=first(test[:,k])
        return None if j is None else [row(max(0,j-1)),row(j)]
    pos,cuts,edges = map(np.asarray,(positions,cuts,edges))
    local = np.stack([flux.transport(t,pos[:,j],cuts[:,j],edges[:,j]) for j in (0,1)],axis=1)
    residual = cuts[:,:,:,:2]-cuts[:1,:,:,:2]-local
    return dict(n=n,speed=speed,status=status,first_stop=returned,initial=initial.tolist(),
        last=float(t[-1]),probe_error=probe,errors=dict(zip(("b","bt","source","Q"),
        np.max(errors,axis=0).tolist())),thresholds={names[k]:issue(k) for k in range(7)},
        peak_fraction=dict(zip(names,np.max(abs(test),axis=0).tolist())),
        peak_local_EP={str(cut):np.max(abs(residual[:,:,i,:]),axis=0).tolist()
                       for i,cut in enumerate(flux.RADII)},
        terminal=row(-1),history=[row(i) for i in range(0,len(t),256)])


def change(a,tag,n):
    if tag not in ("balanced","both"):
        r.intervene(a,tag,n)
        return
    v = a.v[1]
    grad = r.motion.derivative(a.h[1],1/n)
    grad -= grad.mean()
    w = v-v.mean()
    norm = np.dot(grad,grad)
    if norm:
        w -= np.dot(w,grad)/norm*grad
    v -= 2*w
    if tag=="both":
        r.intervene(a,"mean",n)


def span(d):
    lo,hi = min(d,key=d.get),max(d,key=d.get)
    return dict(low=lo,high=hi,mid=(d[lo]+d[hi])/2,radius=(d[hi]-d[lo])/2)


def checkpoint(n):
    phase = r.geometry(192,n)
    pos = np.array([0.,20.])
    if n in (8,16,32):
        saved = json.loads((ROOT/f"turn_checkpoint_{n}.json").read_bytes())
        assert saved["key"]==f"AB_light_192_500_{n}" and saved["n"]==n
        state = r.decode(saved["state"])
        return state,float(saved["t"]),dict(origin="archive")
    a = r.p.launch("AB","light",192,n,.05)
    start = r.account(a,n)
    best = (-np.inf,None,None)
    drift = 0.
    for i in range(4*800+1):
        if i:
            r.step(a,n,n//4)
        q = r.centres(a,phase,192,pos)
        if max(abs(q-pos))>=.25:
            raise ArithmeticError("outbound speed")
        pos=q
        if i%64==0:
            drift=max(drift,abs(r.account(a,n)["E"]/start["E"]-1))
        gap = float(pos[1]-pos[0])
        if gap>=96:
            raise ArithmeticError("outbound antipode")
        if gap>best[0]:
            best=(gap,i/4.,r.copy(a))
        if gap<best[0]-.05:
            break
    if best[1] is None or gap>=best[0]-.05:
        raise ArithmeticError("no resolved sampled maximum")
    return best[2],best[1],dict(origin="launch",start=start,drift=float(drift),peak=best[0])


def branch(state,peak,tag,n):
    s = r.copy(state)
    before = r.account(s,n)
    phase = r.geometry(192,n)
    change(s,tag,n)
    start = r.account(s,n)
    same = np.array_equal(state.z,s.z) and np.array_equal(r.rates(state,phase),r.rates(s,phase))
    pos = r.centres(s,phase,192,np.array([0.,20.]))
    history = [float(pos[1]-pos[0])]
    drift,loss,dP = 0.,0.,0.
    stop = "horizon"
    for i in range(1,8*1024+1):
        r.step(s,n,n//8)
        here = r.centres(s,phase,192,pos)
        if max(abs(here-pos))>=.125:
            stop="speed"
            break
        pos=here
        gap = float(pos[1]-pos[0])
        history.append(gap)
        if gap>=96:
            stop="antipode"
        if gap<19.95:
            stop="return"
        if i%16==0 or stop!="horizon":
            u=r.account(s,n)
            drift=max(drift,abs(u["E"]/start["E"]-1))
            dP=max(dP,abs(u["P"]-start["P"]))
            loss=max(loss,float(max(abs(np.array(u["Q"])-start["Q"]))))
        if stop!="horizon":
            break
    g = np.array(history)
    t = peak+np.arange(len(g))/8
    return dict(E=start["E"]-before["E"],P=start["P"]-before["P"],same=same,
                current=r.rates(s,phase).tolist(),start=start,drift=drift,momentum_drift=dP,loss=loss,
                stop=stop,last=float(t[-1]),arrival=r.cross(t,g,20.),old_cadence=r.cross(t[::2],g[::2],20.),
                fixed=r.cross(t,g,33.97147))


def trial(part):
    which,arg,num = part.split("_")
    n = int(num)
    if which in ("off","extend"):
        return audit(int(arg),n,which=="extend")
    state,peak,meta = checkpoint(n)
    tags = ALL if arg=="all" else (arg,)
    return dict(peak=peak,source=meta,branches={tag:branch(state,peak,tag,n) for tag in tags})


def summarize(rows,flags):
    old = archive("flux")
    replay = archive("reverse")
    controls,streams,legs = {},{},{}
    for k,v in rows.items():
        if "lost" in v:
            continue
        kind,arg,num = k.split("_")
        if kind in ("off","extend"):
            oldkey = f"AB_off_192_{arg}_{num}_4"
            ref = old.get(oldkey) if kind=="off" else None
            p = v["peak_fraction"]
            if v["errors"]["Q"]>1e-7 or v["probe_error"]>1e-10 or v["errors"]["source"]>1e-9:
                flags.append(k+" charge, passive probe or work")
            if p["old"]>.01 or v["status"] in ("dispersion","speed"):
                flags.append(k+" energy or stop")
            at = v["thresholds"]["old"]
            controls[k] = dict(t=v["last"],stop=v["status"],fraction=p["old"],
                simpson=p["simpson"],spectral=p["spectral"],quadrature=p["quadrature"],
                first=at[1] if at else None,changed=None)
            if ref:
                change0 = p["old"]-ref["fractional"]
                controls[k].update(changed=change0,original=ref["fractional"])
                if abs(change0)>1e-8 or v["last"]!=ref["last"] or v["status"]!=ref["status"]:
                    flags.append(k+" original mismatch")
        else:
            if v["source"].get("drift",0.)>.01:
                flags.append(k+" outbound energy")
            streams.setdefault(num,{}).update(v["branches"])
    for num,branches in streams.items():
        valid = True
        key = "AB_light_192_500_"+num
        original = replay[key]["branches"] if key in replay else {}
        datum = {}
        for tag in ALL:
            v = branches.get(tag)
            if (not v or v["arrival"] is None or v["old_cadence"] is None or v["stop"]!="return"
                    or v["drift"]>.01 or v["loss"]>1e-7 or (tag!="B" and not v["same"])
                    or abs(v["E"])>1e-10 or (tag in EQUAL and abs(v["P"])>1e-10)):
                flags.append(num+" "+tag+" gate")
                valid=False
                continue
            t=v["arrival"][0]
            coarse=v["old_cadence"][0]
            err = coarse-original[tag]["arrival"] if tag in original else None
            if err is not None and abs(err)>1e-7:
                flags.append(num+" "+tag+" cadence replay")
                valid=False
            datum[tag] = dict(t=t,cadence=coarse-t,old_error=err,delta_E=v["E"],
                              delta_P=v["P"],drift=v["drift"],loss=v["loss"])
        rec = dict(branches=datum,valid=valid)
        if all(j in datum for j in TAGS):
            rec["timing"] = span({j:datum[j]["t"] for j in TAGS})
            rec["original_cadence"] = span({j:branches[j]["old_cadence"][0] for j in TAGS})
        if all(j in datum for j in EQUAL):
            rec["fixed_EP"] = span({j:datum[j]["t"] for j in EQUAL})
            rec["mean_only"] = span({j:datum[j]["t"] for j in ("A","mean")})
        legs[num] = rec
    return dict(controls=controls,arrival=legs)


def main(name="energy"):
    recipe = "observability-"+name+"-run"
    path = AREA.parents[2]/"rip_queue"/"recipes"/(recipe+".json")
    grid = dict(part=json.loads(path.read_bytes())["parameters"]["part"]["choices"])
    sources = {"recipe":sha(path),**{k:sha(ROOT/k) for k in (
        "turn_flux.py","turn_reverse.py","turn_pairs.py","turn_interventions.json","field_fall.py",
        "ring_escape.py","passage.py","reference_array.py","turn_flux_results.json","scale_release.py",
        "turn_checkpoint_8.json","turn_checkpoint_16.json","turn_checkpoint_32.json","turn_reverse_results.json",
        "observability/energy.py","observability/energy.md","observability/test_energy.py")}}
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
            json.dumps(row,allow_nan=False)
        except (FloatingPointError,ValueError,ArithmeticError) as exc:
            row = dict(lost=str(exc))
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        verdict("gap" if "lost" in row else "diagnostic")
        return
    jobs,inputs = collect(recipe,grid,lambda v:v["sources"]==sources)
    rows = {k:jobs[k,]["row"] for k in grid["part"]}
    flags = [k for k,v in rows.items() if "lost" in v]
    report = summarize(rows,flags)
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromNames(
            ["cosmology.emergent.test_"+k for k in ("turn_reverse","turn_flux","clock_forecast")]
            +[__package__+".test_energy"]))
    if not tests.wasSuccessful():
        flags.append("tests")
    evidence("summary",dict(sources=sources,inputs=inputs,tests=tests.testsRun,flags=flags,
        failures=[str(v[0]) for v in tests.failures+tests.errors],rows=rows,**report))
    verdict("gap" if flags else "diagnostic")


if __name__=="__main__":
    main()
