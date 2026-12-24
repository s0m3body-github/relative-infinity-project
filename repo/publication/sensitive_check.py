"""Post hoc refinement of the one primary moving-history edge sensitive to mesh choice."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

base = Path("repo/publication/drafts/hidden-phase-review")
sys.path.insert(0,str(base.resolve()))
import compact_field as m
from strip import require

# Fixed after the 99 uniform records. Do not select another pair on a later grid.
pair = [14.8125,14.875]
meshes = [(8,16,"full"),(8,32,"reflection"),(16,16,"reflection"),(12,24,"reflection"),(16,32,"reflection")]
times = (400,800,1600)
grid = dict(part=list(map(str,range(10))))
sources = {name:sha(base/name) for name in ("compact_field.py","data/outgoing.json")}
sources["driver"] = sha(Path(__file__))
archive = Path("repo/publication/near-history.json")
sources["original"] = sha(archive)


def read(x,n,u,v,t):
    # Integral of the real periodic Fourier interpolant. The real part
    # supplies the cosine interpretation of the unpaired Nyquist term.
    den = abs(u)**2+abs(v)**2
    k = 2*np.pi*np.fft.fftfreq(len(x),1/n)
    centre = m.ROWS[14.]["b"]*t
    def spectral(c):
        weight = 24*np.sinc(12*k/np.pi)*np.exp(1j*k*(c-x[0]))
        return float(np.sum(np.fft.fft(den)*weight).real/(len(x)*2.4))
    csum = m.cumulative_simpson(den,dx=1/n,initial=0)
    curve = m.CubicSpline(x,csum)
    value = float((curve(centre+12)-curve(centre-12))/2.4)
    return dict(spectral=spectral(centre),spline=value,reflection=float(abs(u-m.mirror(v)).max()),
                other=spectral(-centre),charge=float(den.sum()/n-2.4),
                edge=float(den[abs(x)>t+32].sum()/n))


def run(index):
    phase = pair[index%2]
    n,mult,mode = meshes[index//2]
    now,u,v = 0,None,None
    records = []
    for t in times:
        x = m.grid(t,n)
        if u is None:
            u = m.initial(x,n,phase)
            v = u.copy()
        else:
            width = (len(x)-len(u))//2
            u,v = np.pad(u,width),np.pad(v,width)
        if mode=="full":
            u,v = m.full(u,v,n,1/mult,(t-now)*mult)
        else:
            u = m.propagate(u,n,1/mult,(t-now)*mult)
            v = m.mirror(u)
        obs = read(x,n,u,v,t)
        records.append(dict(time=t,**obs))
        now = t
    return dict(phase=phase,mesh=[n,mult,mode],records=records)


def score(packets):
    orig = json.loads(archive.read_text())
    require(orig["times"][:3]==list(times),"archived time order")
    idx = [orig["grid"].index(j) for j in pair]
    old = [[[r[i][h] for i in idx] for h in range(3)] for r in orig["meshes"]]
    result = []
    flags = []
    for number,mesh in enumerate(meshes):
        inputs = [packets[(str(2*number+j),)]["row"] for j in range(2)]
        require(all(p["mesh"]==list(mesh) and p["phase"]==phase and
                    [r["time"] for r in p["records"]]==list(times)
                    for phase,p in zip(pair,inputs,strict=True)),"roster")
        for p in inputs:
            for r in p["records"]:
                if (abs(r["charge"])>1e-7 or r["edge"]>1e-6 or r["reflection"]>1e-8 or
                    abs(r["spectral"]-r["other"])>1e-8):
                    flags.append([p["phase"],mesh,r])
        slopes = []
        for h,t in enumerate(times):
            left,right = [p["records"][h] for p in inputs]
            diffs = {k:left[k]-right[k] for k in ("spectral","spline","other")}
            slopes.append(dict(time=t,difference=diffs,slack=.02-abs(diffs["spectral"]),
                integration=max(abs(r["spectral"]-r["spline"]) for r in (left,right)),
                earlier_change=[p["records"][h]["spline"]-old[-1][h][i] for i,p in enumerate(inputs)]))
        result.append(dict(mesh=mesh,values=slopes))
    return dict(phases=pair,original=old,flags=flags,estimates=result,
                all_compatible=all(row["slack"]>0 for out in result for row in out["values"]))


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=sources,row=run(int(part))))
        verdict("diagnostic")
    else:
        packets,inputs = collect("recurring-sensitive-run",grid,lambda r:r["sources"]==sources)
        data = score(packets)
        evidence("summary",dict(sources=sources,inputs=inputs,**data))
        verdict("gap" if data["flags"] or not data["all_compatible"] else "diagnostic")
