"""One optical state, separate characterization and three-node observation."""
from functools import lru_cache
import csv
import json
import numpy as np
from scipy.optimize import brentq, curve_fit
from ... import receiver,records
from .. import sources,device,exposure
from .tasks import ROOT,COST

LINKS = ("AB","BC")
WINDOWS = (7.5,8.75,10.,11.25,12.5,13.75,15.)
GATES = {15.:"15 ns",12.5:"12.5 ns",10.:"10 ns",7.5:"7.5 ns"}
TABLE = COST/"data"/"2node_fidelities_TH_filtering_7pts.csv"
PRIMARY = "diffusion/count/redistribute/accepted"


@lru_cache(None)
def table():
    with TABLE.open() as f:
        return {r[""]:r for r in csv.DictReader(f)}


def target(k,w,filtered):
    key = f"{w:.2f} ns ("+("TH" if filtered else "no TH")+")"
    return tuple(float(table()[k+i][key]) for i in (""," u"," events"))


def visibilities(k,shape):
    if shape=="flat":
        return {w:.90 for w in WINDOWS}
    if shape=="archive":
        return {w:.90+.05*(15-w)/7.5 for w in WINDOWS}
    # Approximate the conditional photon arrival distribution with the count increments.
    counts = np.diff([0]+[target(k,w,True)[2] for w in WINDOWS])
    if counts.min()<0:
        raise ValueError("non-nested gate counts")
    t = (np.array(WINDOWS)+np.array((0.,*WINDOWS[:-1])))/30.
    power = {"linear":1,"diffusion":2}[shape]
    def overlap(q):
        return np.cumsum(counts*np.exp(-q*t**power))/np.cumsum(counts)
    q = brentq(lambda d:overlap(d)[-1]-np.sqrt(.9),0.,10.)
    return dict(zip(WINDOWS,overlap(q)**2))


def optical(k,w,filtered,ratio,visibility):
    # Same source as frames.source at 15 ns. Projection onto the filtered single-click state.
    a,b,p,q,angle,double,side = {
        "AB":(.07,.05,3.4e-4,5.1e-4,21.,.06,.10),
        "BC":(.05,.10,4.28e-4,2.4e-4,12.,.08,.12)}[k]
    p,q = p*ratio,q*ratio
    if not filtered:
        side = 0.
    dark = 10*w*1.e-9
    quiet = 1-dark
    one = 2*dark*quiet
    both = a*b*(quiet**2*(1-side)*(p*(1-q)+q*(1-p))+one*(1-side)**2*(1-p)*(1-q))
    zero = (1-a)*(1-b)*one
    left = a*(1-b)*(quiet**2*p+one*(1-p))
    right = b*(1-a)*(quiet**2*q+one*(1-q))
    flip = (1-side)*double/2/(1-side*double/2)
    v = np.sqrt(visibility*left*right)*(1-2*flip)**2*np.exp(-np.radians(angle)**2/2)
    rho = np.diag([zero,left,right,both])
    rho[1,2] = rho[2,1] = v
    return rho/rho.trace()


def phase(rho,q):
    if q<0 or q>1:
        raise ValueError("unphysical contrast")
    x = rho.copy()
    x[1,2] *= q
    x[2,1] *= q
    return x


def read(rho,q,z=1.):
    return (rho[1,1]+rho[2,2])/2 + q*rho[1,2] + (z-1)*(rho[1,1]+rho[2,2]-.5)/2


def factor(rho,value):
    return (value-read(rho,0.))/rho[1,2]


@lru_cache(None)
def gain(site,axis):
    # Fit the decay from each signed input at its recorded times, sharing a per-site envelope.
    x,y,u = [],[],[]
    for spin in axis:
        for sign in ("","m"):
            path = ROOT/"data"/f"decoupling_{site}_{sign}{spin}.csv"
            with path.open() as f:
                for r in csv.DictReader(f):
                    x.append(float(r["times"]))
                    y.append(float(r["ssro"]))
                    u.append(float(r["ssro_err"]))
    def model(t,a,tau,p):
        return .5+.5*a*np.exp(-(t/tau)**p)
    par,_ = curve_fit(model,x,y,p0=(.95,.35,1.),sigma=u,absolute_sigma=True,
                      bounds=([0.,.001,.1],[1.,10.,5.]))
    return float(par[0])


def history(memory):
    if memory=="published":
        return None
    data = json.loads((COST/"retention.json").read_text())["data"]
    _,scale,power = data["idle"]["wP/XY"]
    law = {"redistribute":"shuffle","iid":"attempt","idle":"clock"}[memory]
    return np.exp(-exposure.loss(law,np.arange(1,1000),scale,power,data["laws"][law]["f"]))


def responses(pair,s,bar):
    # The unnormalized circuit is bilinear in the two incoming density matrices.
    return np.array([[device.source_corners((phase(pair[0],i),phase(pair[1],j)),
                     "average",bar,s)[0].mean(axis=(0,1)) for j in (0.,1.)] for i in (0.,1.)])


def mix(points,a,b):
    weights = np.stack([(1-a)*(1-b),(1-a)*b,a*(1-b),a*b],axis=1)
    return (weights@points.reshape(4,-1)).reshape(-1,6,5,2)


def axis_controls(k,filtered):
    if not filtered:
        with (ROOT/"data"/"AB_correlations_CR_filtered_No_TH_filter.csv").open() as f:
            rows = list(csv.DictReader(f))
    else:
        rows = records.table(k+"_correlations")
    out = {}
    for axis in "XYZ":
        y,u = [],[]
        for h in ("0","1"):
            key = axis*2+"_psi"+h
            sign = -1 if axis=="Z" or h=="1" else 1
            y.append(sign*sum(s*float(r[key]) for s,r in zip((1,-1,-1,1),rows,strict=True)))
            u.append(sum(float(r[key+"_u"]) for r in rows))
        out[axis] = [np.mean(y),np.mean(u)]
    return out


def observation_labels(pair):
    # The two unobserved log-loss shares add to the same inferred attenuation.
    raw = [factor(rho,target(k,15.,True)[0]) for k,rho in zip(LINKS,pair)]
    if not all(0.<x<=1 for x in raw):
        raise ValueError("no physical 15 ns calibration")
    ones = [1.,1.]
    result = {"direct":(ones,ones,ones)}
    for f in (.5,1.):
        transfer = lambda axis:[(gain(a,axis)*gain(b,axis))**f
                                 for a,b in (("alice","bob"),("bob","charlie"))]
        result["gain-"+str(f)] = (ones,transfer("XY"),transfer("Z"))
    for source,q in (("both",raw),("AB",[raw[0]]*2),("BC",[raw[1]]*2)):
        for split in np.linspace(0.,1.,41):
            result[f"{source}/{split:.3f}"] = (np.power(q,split),np.power(q,1.-split),ones)
    return result


def error_summary(scores):
    return dict(worst=max(abs(v) for v in scores.values()),
                failed=[k for k,v in scores.items() if abs(v)>2])


def run(shape,acceptance,memory,bar):
    matrices = {}
    vis = {}
    for k in LINKS:
        vis[k] = visibilities(k,shape)
        for w in WINDOWS:
            for flag in (True,False):
                ratio = target(k,w,flag)[2]/target(k,15.,flag)[2] if acceptance=="count" else 1.
                matrices[k,w,flag] = optical(k,w,flag,ratio,vis[k][w])
    pair = [matrices[k,15.,True] for k in LINKS]
    labels = observation_labels(pair)
    obj,obs,z = np.asarray(list(labels.values())).transpose(1,0,2)
    measured = {}
    raw = {}
    diagnostic = {}
    for i,k in enumerate(LINKS):
        for w in WINDOWS:
            for flag in (True,False):
                rho = matrices[k,w,flag]
                key = f"{k}/{w:g}/"+("filtered" if flag else "all")
                y,u,count = target(k,w,flag)
                raw[key] = dict(fidelity=sources.fidelity(rho),observed=y,width=u,events=count)
                measured[key] = (read(rho,obj[:,i]*obs[:,i],z[:,i])-y)/u
                if w==15. and (flag or k=="AB"):
                    controls = axis_controls(k,flag)
                    for a,c in zip("XYZ",sources.aligned(rho)):
                        yy,uu = controls[a]
                        eta = z[:,i] if a=="Z" else obj[:,i]*obs[:,i]
                        diagnostic[key+"/"+a] = (c*eta-yy)/uu
    s = history(memory)
    gate = {}
    for w,tag in GATES.items():
        cell = responses([matrices[k,w,True] for k in LINKS],s,bar)
        values = device.observables(mix(cell,*obj.T))
        references = device.readings()
        references["pooled"] = receiver.gates()[tag]
        references["unconditional"] = receiver.gates()[tag+" (unconditional)"]
        for group,v in values.items():
            if w!=15. and group in ("outcomes","six"):
                continue
            for pred,(key,(y,u)) in zip(v.T,references[group].items(),strict=True):
                gate[f"{w:g}/{group}/{key}"] = (pred-y)/u
    out = {}
    for i,name in enumerate(labels):
        pick = lambda rows:{k:float(v[i]) for k,v in rows.items()}
        scores,link,axes = pick(gate),pick(measured),pick(diagnostic)
        filters = {"receiver":scores,"links":link,"axes":axes,
                   "narrow":{k:v for k,v in scores.items() if not k.startswith("15/")},
                   "full":{k:v for k,v in scores.items() if k.startswith("15/")}}
        rec = {k:error_summary(v) for k,v in filters.items()}
        if name in ("direct","gain-0.5","gain-1.0","both/0.000","both/0.500","both/1.000","AB/0.000","BC/0.000"):
            rec["widths"] = dict(links=link,receiver=scores,axes=axes)
        rec["X"] = scores["15/pooled/X"]
        rec["branch"] = scores["15/outcomes/01"]
        out[name] = rec
    return dict(raw=raw,vis=vis,models=out,
                gains={k:{a:gain(k,a) for a in ("XY","Z")} for k in ("alice","bob","charlie")})


def reduce(rows):
    result = {}
    for key,v in rows.items():
        models = v["models"]
        def ok(m,fields):
            return all(not m[k]["failed"] for k in fields)
        groups = {}
        for label,fields in (("links",["links"]),("full",["links","full"]),
                             ("transfer",["links","receiver"]),("axes",["links","receiver","axes"])):
            groups[label] = [k for k,m in models.items() if ok(m,fields)]
        direct = {k:v for k,v in models.items() if "/" not in k}
        result[key] = dict(survivors=groups,controls={k:{h:m[h]["worst"] for h in ("links","axes","full","narrow")}
                                                     for k,m in direct.items()},
                           fixed=[k for k in groups["transfer"] if k in direct])
    return dict(primary=rows[PRIMARY],cases=result)
