"""Audit the archived comparisons and add a matched rounding control on one mesh group."""
from pathlib import Path
import json
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.parallel_reductions import verified_steps
from rip_queue.science import evidence, verdict
from . import carry as c, compare

ORDER = ("unrounded","direct-scaled","paired-scaled","paired-h4/3","paired-h3/4")


def matched(u,v,bits):
    # First mode, last offset. Use the same input word for the two rounding rules.
    du,dv = np.diff(u,axis=1),np.diff(v,axis=1)
    nu,nv = du.shape[1],dv.shape[1]
    h = np.array([1.,1.,1.,4/3,.75])[None,None,:,None]
    ur = np.broadcast_to(1/np.sqrt(dv[:,:,None,None]),(len(u),nv,len(ORDER),1))
    ul = 1/(8*np.sqrt(du[:,:,None,None])*h)
    scale = 2**bits
    def encode(val,unit):
        z = np.rint(scale*val*unit)
        z[:,:,0] = val[:,:,0]
        return z
    r = c.ramp(v,.5)
    a = encode(((r[:,:-1]+r[:,1:])*np.sqrt(dv)/2)[:,:,None,None]*[1.,0.,1.],ur)
    b = encode((2*np.diff(c.ramp(u,.5),axis=1)/np.sqrt(du))[:,:,None,None]*[0.,1.,-1.],ul)
    x,y = a.copy(),b.copy()
    def move(sign):
        for k in (range(nu+nv-1) if sign>0 else reversed(range(nu+nv-1))):
            i = np.arange(max(0,k-nv+1),min(nu,k+1))
            j = k-i
            t = sign*np.sqrt(du[:,i]*dv[:,j])[:,:,None,None]/4
            co,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
            p,q = x[:,j],y[:,i]
            ratio = ur[:,j]/ul[:,i]
            f,g = p[:,:,:2],q[:,:,:2]
            gain = np.ones_like(ratio[:,:,:2])
            gain[:,:,1] = ratio[:,:,1]
            f,g = co*f+(s*gain)*g,co*g-(s/gain)*f
            f[:,:,1],g[:,:,1] = np.rint(f[:,:,1]),np.rint(g[:,:,1])
            p[:,:,:2],q[:,:,:2] = f,g
            p1,q1 = p[:,:,2:],q[:,:,2:]
            tc,sc = t*ratio[:,:,2:],s/ratio[:,:,2:]
            def outer(z,last):
                d = np.rint(z)
                return np.rint(2*z)-d if last else d
            p1 += outer(tc*q1,sign<0)
            if np.any(abs(p1)>=8*scale):
                raise ValueError("outside range")
            q1 -= np.rint(sc*p1)
            p1 += outer(tc*q1,sign>0)
            if np.any(abs(p)>=8*scale) or np.any(abs(q)>=8*scale):
                raise ValueError("outside range")
            x[:,j],y[:,i] = p,q
    def decode(z,unit):
        a = z.copy()
        a[:,:,1:] /= scale*unit[:,:,1:]
        return a
    move(1)
    f,g = decode(x,ur),decode(y,ul)
    move(-1)
    if not np.array_equal(a[:,:,2:],x[:,:,2:]) or not np.array_equal(b[:,:,2:],y[:,:,2:]):
        raise ValueError("lost message")
    a,b = decode(a,ur),decode(b,ul)
    e = c.energy(a,b)
    def defect(z):
        return z[...,0]-z[...,1]-z[...,2]
    first = nv*15//16
    z = f[:,first:,:,2]
    signed = 16*(z*np.sqrt(dv[:,first:,None])).sum(axis=1)
    return dict(signal_error=(c.energy(f-f[:,:,:1],g-g[:,:,:1])/e[:,:1]).max(axis=-1),
                flux=(c.energy(f,g)/e-1)[...,2],
                rewind=(c.energy(decode(x,ur)-a,decode(y,ul)-b)/e).max(axis=-1),
                broken=c.energy(defect(f),defect(g))/e[...,2],
                signed=signed,coherent=signed**2,power=16*(z*z).sum(axis=1),
                change=abs(signed-signed[:,2:3]),wraps=np.zeros_like(signed))


def group():
    stats = []
    for shard in range(8):
        for start in range(0,20,10):
            seeds = [[12431,512,shard,j] for j in range(start,start+10)]
            stats.append(matched(*c.mesh(512,"wide",seeds),16))
    samples = {k:np.concatenate([s[k] for s in stats]) for k in stats[0]}
    means = {k:v.mean(axis=0).tolist() for k,v in samples.items()}
    z = samples["signal_error"]
    diff = z[:,2]-z[:,1]
    return dict(order=ORDER,n=len(z),means=means,rms=np.sqrt(z.mean(axis=0)).tolist(),
                paired_minus_direct=[float(diff.mean()),float(diff.std(ddof=1)/np.sqrt(len(z)))],
                worst_readout_change=samples["change"].max(axis=0).tolist())


def materials(data):
    table = data["summary"]
    if len(table)!=600:
        raise ValueError("material grid")
    def span(values):
        return [min(values),max(values)]
    out = {}
    for law in ("phase","inertia","compensated"):
        rows = [v for k,v in table.items() if k.endswith("/"+law)]
        out[law] = dict(total=len(rows), capped=sum(int(v["capped"]) for v in rows),
               flight_outside=sum(abs(v["flight_z"])>1.96 for v in rows),
               rb_outside=sum(abs(v["rb_z"])>1.96 for v in rows),
               flight_z=span([v["flight_z"] for v in rows]),rb_z=span([v["rb_z"] for v in rows]),
               joint=span([v["seconds"] for v in rows]),
               tightest=span([v["seconds"] for k,v in table.items()
                        if k.startswith("single-1/") and k.endswith("/"+law)]))
    return out


def walks(data):
    rows = []
    center = next(v for v in data["observations"] if v["panel"]=="4B" and int(v["site"])==0)
    for key,v in data["rows"].items():
        bits,parts,kind = key.split("/")
        panel = v["panels"]["4B"]
        for j,rule in enumerate(data["rules"][1:],1):
            rows.append(dict(setting=key,rule=rule,bits=int(bits),kind=kind,
                central=panel["predicted"][6][j],raw=panel["raw"][6][j],
                z=panel["residual"][6][j]/float(center["se"]),mc=panel["mc_se"][6][j],
                norm=v["norm"][j],wraps=v["wraps"][j],spread=panel["spread"][j],
                spin=v["spin_rms"][j],training=v["panels"]["1D"]["rms"][j],
                inverse=panel["rms"][j],minimum=min(m["minimum"][j] for m in v["panels"].values())))
    def report(group):
        return dict(total=len(group),hits=sum(abs(v["z"])<=2 for v in group),
                    nearest=min(group,key=lambda v:abs(v["z"])),
                    min_return=min(v["central"] for v in group),max_return=max(v["central"] for v in group),
                    best_training=min(group,key=lambda v:v["training"]))
    ref = data["rows"]["24/1/sign"]
    ideal = data["rows"]["24/1/ideal"]
    return dict(observed=center,reference=ref["panels"]["4B"]["predicted"][6][0],
        all=report(rows),stable=report([v for v in rows if v["norm"]<=.01 and not v["wraps"]]),
        high=report([v for v in rows if v["bits"]==24 and v["kind"]!="ideal"]),
        robens=[v["z"][0] for v in ideal["temporal"]],
        robens_paired=[v["z"][-1] for v in ideal["temporal"]])


def clocks(data):
    rows = data["rows"]
    report = {}
    for d in (6,12,18):
        keys = [k for k in rows if k.split("/")[1]==str(d) and k.split("/")[3]=="24"]
        z = [rows[k] for k in keys]
        report[str(d)] = dict(settings=len(keys),
            mean_wrong_sign=[sum(v["lift"]["mean"][j]<=0 for v in z) for j in range(len(data["rules"]))],
            worst={k:np.max([v[k]["error"] for v in z],axis=0).tolist()
                   for k in ("lift","fall","motion","first","norm")})
    return dict(rules=data["rules"],response=report,
           examples={k:{m:rows[k][m] for m in ("speed","slow","motion","lift","fall","long_wave_fall")}
                     for k in ("150/6/phase/24/1024","150/18/phase/24/1024","300/6/inertia/24/1024")})


def inspect():
    hashes = {}
    def load(name):
        key,rev = compare.PINS[name]
        path = Path("/parents")/(key+".json")
        d = json.loads(path.read_bytes())
        r = d["run"]
        if (r["id"]!=key or r["revision"]!=rev or r["recipe"]!="capacity-"+name+"-score"
                or r["status"]!="completed" or not verified_steps(r,d["receipts"])):
            raise ValueError("invalid study evaluation")
        hashes[key] = sha(path)
        return d["files"]["readings.json"]["data"]
    result = dict(materials=materials(load("constituents")),walk=walks(load("walk")),
                  clock=clocks(load("clockfall")))
    fields = {}
    for name in ("carry","halves","units","turn","stagger","frames"):
        data = load(name)
        scores = compare.field(data)
        fields[name] = {k:dict(pick=data["rules"][v["pick"]],better=v["improved_both"],
                         offset=[v["all_rules"][j]["offset"]["rms"] for j in (2,v["pick"])],
                         fine=[v["all_rules"][j]["fine"]["rms"] for j in (1,2,v["pick"])],
                         smaller=v["all_rules"][v["pick"]]["fine"]["smaller"])
                        for k,v in scores.items()}
        fields[name]["fine16"] = [dict(rule=r,**v["fine"])
                        for r,v in zip(data["rules"],scores["16"]["all_rules"])]
        if name=="halves":
            products = data["rows"]["512/wide/8"]
            matched_group = group()
            for k in ("signal_error","broken","power","coherent","flux","signed"):
                np.testing.assert_allclose(matched_group["means"][k][2],products[k]["mean"][8][2][0],
                                            rtol=1.e-10,atol=2.e-14)
            result["matched"] = matched_group
    return dict(result,fields=fields,inputs=hashes)


if __name__=="__main__":
    from . import test_readback
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_readback)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise ValueError("checks")
    evidence("audit",inspect())
    verdict("diagnostic")
