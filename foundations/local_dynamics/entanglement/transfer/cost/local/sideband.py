"""Carry measured rejected-click populations back into the unfiltered observations."""
import csv
import json
from itertools import product
import numpy as np
from .. import device
from . import angular,link,tasks

ROOT = tasks.ROOT/"sideband"
PRIMARY = "diffusion/count/fidelity/histogram/redistribute"
SITES = {"AB":("alice","bob_with_alice"),"BC":("bob_with_charlie","charlie")}


def parity(v,axis,h):
    return (-1 if axis=="ZZ" or h else 1)*(v[0]-v[1]-v[2]+v[3])


def combine(accepted,rejected,n,total):
    if not 0<n<=total:
        raise ValueError("non-nested counts")
    return (n*accepted+(total-n)*rejected)/total


def calibration(k,method):
    parts = {}
    weights = []
    for site in SITES[k]:
        with (ROOT/f"TH_filtered_PSB_photons_hist_{site}.csv").open() as f:
            hist = list(csv.DictReader(f))
        for when in ("during","after"):
            count = sum(float(r["counts_"+when]) for r in hist)
            name = site if site!="bob_with_alice" else "bob"
            with (ROOT/f"corrs_PSB_click_{when}_pulse_{name}.csv").open() as f:
                rows = {r["correlator"]:r for r in csv.DictReader(f)}
            axes = []
            error = 0.
            for axis in ("XX","YY","ZZ"):
                r = rows[axis]
                vals = []
                for h in (0,1):
                    keys = [f"p{i} psi{h}" for i in range(4)]
                    p = [float(r[key]) for key in keys]
                    if abs(sum(p)-1.)>1.e-6:
                        raise ValueError("component normalization")
                    vals.append(parity(p,axis,h))
                    error += sum(float(r["u_"+key]) for key in keys)/8
                axes.append(np.mean(vals))
            parts[site+"/"+when] = dict(events=count,axes=axes,error=error,fidelity=(1+sum(axes))/4)
            weights.append(1. if method=="equal" else count if method in ("histogram",when) else 0.)
    axes = np.average([r["axes"] for r in parts.values()],axis=0,weights=weights)
    u = np.average([r["error"] for r in parts.values()],weights=weights)
    return dict(parts=parts,axes=axes,fidelity=(1+sum(axes))/4,error=u,
                clicks=sum(r["events"] for r in parts.values()),
                fewer=link.target(k,15.,False)[2]-link.target(k,15.,True)[2])


def gain(k,anchor):
    rho = link.optical(k,15.,True,1.,.90)
    if anchor=="fidelity":
        return link.factor(rho,link.target(k,15.,True)[0])
    c = link.axis_controls(k,True)
    if anchor=="axes":
        return link.factor(rho,(1+sum(v[0] for v in c.values()))/4)
    if anchor=="transverse":
        return (c["X"][0]+c["Y"][0])/(4*rho[1,2])
    raise ValueError(anchor)


def gates(data,decay):
    result = {}
    weights = json.loads((ROOT/"directions.json").read_text())
    weights["equal"] = [[1/3]*3]*2
    for name,pair in weights.items():
        w = np.outer(*pair).reshape(1,-1)
        scores = []
        for cells,obs in data.values():
            vertices = np.einsum("i,kij->kj",w[0],cells.reshape(4,9,-1)).reshape(4,6,5,2)
            cell = link.mix(vertices,*decay)
            # Direction and source mixtures precede the conditional ratios.
            values = device.observables(cell)
            y,u = np.array([s for group in obs.values() for s in group.values()]).T
            scores.append((np.column_stack([values[k] for k in obs])-y)/u)
        result[name] = np.column_stack(scores)
    return result


def run(shape,acceptance,anchor,method,memory):
    # Same time-varying amplitude share and same loss allocation for both links.
    local,material = np.meshgrid(np.linspace(0,1,41),np.linspace(0,1,21),indexing="ij")
    local,material = local.ravel(),material.ravel()
    fixed = np.flatnonzero((local==1.)&(material==0.))[0]
    trial = np.flatnonzero((local==.5)&(material==0.))[0]
    clicks = {k:calibration(k,method) for k in link.LINKS}
    samples = {}
    matrix = {}
    contrasts = []
    sensitivity = {}
    for k in link.LINKS:
        q = gain(k,anchor)
        if not 0<q<=1:
            raise ValueError("inadmissible link")
        v = link.visibilities(k,shape)
        for w in link.WINDOWS:
            y,u,n = link.target(k,w,True)
            z,e,total = link.target(k,w,False)
            ratio = n/link.target(k,15.,True)[2] if acceptance=="count" else 1.
            rho = link.optical(k,w,True,ratio,1.)
            amp = np.sqrt(.90)+local*(np.sqrt(v[w])-np.sqrt(.90))
            pred = link.read(rho,q*amp)
            tag = f"{k}/{w:g}/"
            samples[tag+"filtered"] = (pred-y)/u
            samples[tag+"all"] = (combine(pred,clicks[k]["fidelity"],n,total)-z)/e
            # Transfer the measured retained central value instead of using the optical prediction.
            unconditional = combine(y,clicks[k]["fidelity"],n,total)
            sensitivity[tag+"restored"] = dict(observed=z,width=e,estimate=unconditional,
                offset=(unconditional-z)/e,propagated_triangle=combine(u,clicks[k]["error"],n,total),
                veto_fraction=1-n/total,inferred_rejected=(total*z-n*y)/(total-n))
            if w in link.GATES:
                matrix[k,w] = rho,amp*q**material
        contrasts.append(q)
    device_data = {}
    for w,(_,obs) in angular.experiment(shape,acceptance,memory,"accepted","detector").items():
        vertices = []
        for corner in product((0.,1.),repeat=2):
            pair = [link.phase(matrix[k,w][0],x) for k,x in zip(link.LINKS,corner,strict=True)]
            vertices.append(device.source_corners(pair,"average","accepted",link.history(memory))[0])
        device_data[w] = (np.array(vertices),obs)
    # The amplitudes vary by window. Each phase factor multiplies only one link.
    front = {}
    for w,row in device_data.items():
        scores = gates({w:row},[matrix[k,w][1] for k in link.LINKS])
        for label,s in scores.items():
            front.setdefault(label,[]).append(s)
    names = angular.labels(device_data)
    optical = np.column_stack(list(samples.values()))
    peak = np.max(abs(optical),axis=1)
    screen,signed = {},{}
    for label,blocks in front.items():
        receiver = np.column_stack(blocks)
        worst = np.max(abs(receiver),axis=1)
        full = np.maximum(peak,worst)
        good = full<=2
        def row(i):
            return dict(local=local[i],material=material[i],max_link=peak[i],max_receiver=worst[i],
                        links=dict(zip(samples,optical[i],strict=True)),
                        receiver=dict(zip(names,receiver[i],strict=True)))
        screen[label] = dict(tested=len(full),links=int(sum(peak<=2)),receiver=int(sum(worst<=2)),
                             joint=int(sum(good)),half=row(trial),best=row(np.argmin(full)),
                             allowed={str(value):local[good&(material==value)] for value in np.unique(material)})
        signed[label] = row(fixed)
    return dict(clicks=clicks,contrasts=contrasts,restored=sensitivity,screen=screen,signed=signed)


def reduce(rows):
    results = {}
    for key,v in rows.items():
        results[key] = {}
        for label,g in v["screen"].items():
            results[key][label] = {k:g[k] for k in ("tested","links","receiver","joint","allowed")}
            for kind in ("half","best"):
                results[key][label][kind] = {k:g[kind][k] for k in ("local","material","max_link","max_receiver")}
    return dict(primary=rows[PRIMARY],cases=results)
