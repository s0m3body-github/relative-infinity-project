"""Independent spectral predictions on the same recorded clock windows."""
import json
from functools import lru_cache
import numpy as np
from rip_queue.data import sha
from . import scheduled,spatial_history as sp, moment_response as m,carrier as c

OLD = scheduled.AREA/"spatial_history_results.json"
KSTAR = .570295894584
SCALES = (1,2,4,8,16,32,64)


@lru_cache(None)
def archive():
    return json.loads(OLD.read_bytes())["rows"]


def chi(a,k):
    z = k/(2*np.sin(a))
    y = np.where(z==0,1.,z)
    cot = 1/np.tan(a)
    ratio = np.exp(-(np.pi-a)*y)*(1+np.exp(-2*a*y))/(-np.expm1(-2*np.pi*y))
    v = y*((1-a*cot)*np.tanh(a*y)+np.pi*cot/np.tanh(np.pi*y))
    return np.where(z==0,1.,np.pi*k*ratio*v/(2*np.cos(a)))


def cosines(field):
    a = np.fft.rfft(field).real/len(field)
    a[1:-1] *= 2.
    return a


def read(coeff,k,M,ell,scale=True):
    q = k[1:]/(ell*(M if scale else 1.))
    a,b = [chi(x,q) for x in m.p.BASE]
    d = coeff[1:]*(b-a)
    low = d[q<=KSTAR].sum()
    return np.array([M+coeff[1:]@(a-1),M+coeff[1:]@(b-1),low,d.sum()-low])


def split(phase,t,windows):
    jumps = np.stack([np.diff(np.interp(windows,t,row)) for row in phase])
    b = jumps[2:]/jumps[0]
    return 1.e6*(b-b[:,:1])/(1+b[:,0].sum())


def windows(n):
    t = np.arange(961)/4
    return sp.edges(sp.phase(archive()[f"1_{n}_144"]["omega"],t),t,64)


def histories(ell,n,order,cadence):
    src = c.initial(n,"base","low",0.,.5)
    times = np.arange(240*cadence+1)/cadence
    grid = m.p.Grid(48*ell,order) if ell==64 else None
    rates,signal,linear,unit,local = [],[],[],[],[]
    mid = len(src.x)//2
    k = 2*np.pi*np.arange(mid+1)/48
    delta = m.K(.85)-m.K(.6)
    seed = None
    seam = residual = 0.
    for i in range(len(times)):
        if i:
            c.advance(src,n//cadence)
        signal.append(src.z[:,:,mid].sum(axis=1))
        mass = 1+src.phi[mid]
        coeff = cosines(1+np.roll(src.phi,-mid))
        linear.append(read(coeff,k,mass,ell))
        unit.append(read(coeff,k,mass,ell,False)[:2])
        z = np.log1p(src.phi[mid-1:mid+2])
        curvature = (z[0]+z[2]-2*z[1])*n*n/ell**2
        local.append([mass,mass+delta*curvature/mass])
        if grid is not None:
            sol = grid.solve(m.p.BASE,0.,offset=sp.offset(src,grid.x,ell),seed=seed)
            seed = sol.y
            rates.append(sol.w)
            residual = max(residual,sol.error)
            seam = max(seam,sol.edge)
    if grid is not None:
        w = np.stack(rates).T
    else:
        w = np.asarray(archive()[f"{ell}_{n}_144"]["omega"])
    origin = sp.edges(sp.h.q.phase_trace(signal)[:,::cadence//4],np.arange(961)/4)
    reference = windows(n)
    out = {}
    for kind,r in (("solved",w),("full",np.stack(linear).T),("local",np.stack(local).T),
                   ("unit",np.stack(unit).T)):
        omega = r[:2] if kind=="solved" else r[:2]*np.cos(m.p.BASE)[:,None]
        phi = sp.phase(omega,times)
        own = sp.edges(phi,times,64)
        curve = sp.ratios(phi,times,own)
        fixed = sp.ratios(phi,times,reference)
        ppm,cycle = sp.peak(curve)
        item = out[kind] = dict(ppm=ppm,cycle=cycle,fixed=fixed,mapped=sp.ratios(phi,times,origin),
                                 peak_time=float(own[cycle]))
        if kind=="solved":
            item["target_error"] = float(ppm-.15908) if ell==64 else None
            item["coarse"] = sp.measure(sp.phase(omega[:,::2],times[::2]),times[::2],origin)["ppm"]
        if kind=="full":
            parts = sp.phase(r,times)
            band = split(parts,times,reference)
            item.update(bands=band.tolist(),closure=float(max(abs(band.sum(axis=0)-fixed))),
                       own_band=split(parts,times,own)[:,cycle].tolist())
    return dict(records=out,residual=residual,seam=seam)


def trial(key):
    return histories(*map(int,key.split("_")))


def reduce(rows,flags):
    panels = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        r = v["records"]
        if v["seam"]>1.e-4 or v["residual"]>1.e-10 or r["full"]["closure"]>2.e-5:
            flags.append(key+" boundary or closure")
        a = r["solved"]
        entry = panels[key] = dict(time_change=abs(a["ppm"]-a["coarse"]),
            forecast_gap=a["target_error"],own_band=r["full"]["own_band"],
            low_high={str(i):[part[i] for part in r["full"]["bands"]] for i in (38,136)})
        for tag,z in r.items():
            entry[tag] = dict(ppm=z["ppm"],cycle=z["cycle"],cycle38=z["fixed"][38],
                           cycle136=z["fixed"][136],clock14=z["mapped"][14],
                           fixed=sp.history_error(z["fixed"],a["fixed"]),
                           mapped=sp.history_error(z["mapped"],a["mapped"]))
    return dict(panels=panels)


if __name__=="__main__":
    scheduled.study("form-history","form_history",{**sp.h.q.SOURCES,"solved":sha(OLD),
        **{k:sha(scheduled.AREA/k) for k in ("extended_forecast.md","moment_response.py",
                   "spatial_history.py","slow_history.py")}},trial,reduce)
